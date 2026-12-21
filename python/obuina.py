"""Low-level ctypes binding to libobuina; no third-party Python packages.

Set OBUINA_LIBRARY to the shared library's full path when installed outside
the project. Tree owns its C pointer; use a context manager or call close(). All
returned results are Python copies, so they survive destruction of the tree.
SPDX-License-Identifier: MIT
"""
from __future__ import annotations
import ctypes as C
import ctypes.util
import os
import math
import logging
from pathlib import Path
from threading import RLock

_size = C.c_size_t
_id = C.c_uint32
_doublep = C.POINTER(C.c_double)
_LogCallback = C.CFUNCTYPE(None, C.c_int, C.c_char_p, C.c_void_p)
_log_levels = {1: logging.ERROR, 2: logging.WARNING, 3: logging.INFO}


def _log_callback(logger):
  if logger is None:
    return _LogCallback()
  if not callable(logger):
    raise TypeError("logger must accept (level, message)")
  return _LogCallback(lambda level, message, _: logger(_log_levels[level], message.decode()))


class _Brownian(C.Structure):
  _fields_ = [("nodes", _size), ("tips", _size), ("root_mean", C.c_double),
              ("sigma2", C.c_double), ("log_likelihood", C.c_double),
              ("mean", _doublep), ("variance", _doublep)]


class _BrownianBatch(C.Structure):
  _fields_ = [("traits", _size), ("results", C.POINTER(C.POINTER(_Brownian)))]


class _Discrete(C.Structure):
  _fields_ = [("nodes", _size), ("states", _size), ("rate", C.c_double),
              ("log_likelihood", C.c_double), ("probabilities", _doublep)]


class _Parsimony(C.Structure):
  _fields_ = [("nodes", _size), ("states", _size), ("score", C.c_double),
              ("assignment", C.POINTER(_size)), ("optimal", C.POINTER(C.c_ubyte))]


class _PIC(C.Structure):
  _fields_ = [("count", _size), ("node", C.POINTER(_id)),
              ("contrast", _doublep), ("variance", _doublep)]


class _PGLS(C.Structure):
  _fields_ = [("tips", _size), ("parameters", _size), ("coefficients", _doublep),
              ("standard_errors", _doublep), ("sigma2", C.c_double), ("log_likelihood", C.c_double)]


_lib = None
_library_lock = RLock()


def _library():
  global _lib
  with _library_lock:
    if _lib is None:
      _lib = _load_library()
    return _lib


def _load_library():
  path = os.environ.get("OBUINA_LIBRARY")
  if not path:
    base = Path(__file__).resolve().parents[1]
    for candidate in (base / "build/libobuina.so", base / "build/libobuina.dylib"):
      if candidate.is_file():
        path = str(candidate)
        break
  path = path or ctypes.util.find_library("obuina")
  if not path:
    raise OSError("Build obuina or set OBUINA_LIBRARY to its shared library")
  lib = C.CDLL(path)
  signatures = {
    "bt_version": ([], C.c_char_p),
    "crpx_status_string": ([C.c_int], C.c_char_p),
    "bt_tree_read": ([C.c_char_p, _LogCallback, C.c_void_p, C.POINTER(C.c_void_p), C.POINTER(_size)], C.c_int),
    "crpx_tree_free": ([C.c_void_p], None),
    "crpx_tree_node_count": ([C.c_void_p], _size),
    "crpx_tree_parent": ([C.c_void_p, _id], _id),
    "crpx_tree_first_child": ([C.c_void_p, _id], _id),
    "crpx_tree_label": ([C.c_void_p, _id], C.c_char_p),
    "crpx_tree_to_newick": ([C.c_void_p, C.POINTER(C.c_void_p)], C.c_int),
    "crpx_tree_string_free": ([C.c_void_p], None),

  }
  for name, (args, result) in signatures.items():
    function = getattr(lib, name)
    function.argtypes, function.restype = args, result
  return lib


def _check(status):
  if status:
    message = _library().crpx_status_string(status).decode()
    raise ValueError(f"obuina: {message}; see docs/methods.md for restrictions")


class Tree:
  def __init__(self, newick: str, *, logger=None):
    if "\0" in newick:
      raise ValueError("Newick contains a NUL byte")
    self._init_owner(C.c_void_p(), logger)
    offset = _size()
    # Root before exposing node IDs or creating scorer/generator snapshots.
    # With no application logger, preparation warnings remain visible.
    import warnings
    callback = self._native_logger if logger is not None else _log_callback(
      lambda level, message: warnings.warn(message, RuntimeWarning, stacklevel=3))
    status = _library().bt_tree_read(newick.encode(), callback, None, C.byref(self._pointer), C.byref(offset))
    if status:
      raise ValueError(f"Tree reading/rooting failed: {_library().crpx_status_string(status).decode()} "
                       f"(Newick offset {offset.value})")

  @classmethod
  def _adopt(cls, pointer, logger=None):
    tree = cls.__new__(cls)
    tree._init_owner(pointer, logger)
    return tree

  def _init_owner(self, pointer, logger):
    self._pointer = pointer
    self._owner_lock = RLock()
    self._analysis_context = C.c_void_p()
    self._logger = logger
    self._native_logger = _log_callback(logger)

  def _alive(self):
    if not self._pointer:
      raise ValueError("Tree has been closed")

  def _context(self):
    # ctypes releases the GIL. Publish only one snapshot on first use,
    # then let concurrent calls share it with their own working memory.
    with self._owner_lock:
      self._alive()
      if not self._analysis_context:
        context = C.c_void_p()
        _check(_analysis_library().bt_context_create_with_logger(
          self._pointer, self._native_logger, None, C.byref(context)))
        self._analysis_context = context
      return self._analysis_context

  def analyse(self, method, values=None, **options):
    """Run any registered method against this tree using the common C API."""
    return _analyse(self, method, values, _tree_type=type(self), **options)

  def scorer(self, methods, **options):
    return AssociationScorer(self, methods, **options)

  def generator(self, values, kind, **options):
    return NullGenerator(self, values, kind, **options)

  def test_association(self, first, second, methods, **options):
    return association_test(self, first, second, methods, **options)

  def compare(self, values, methods=("brownian", "ou"), predictors=(), allow_missing=False):
    """Compare Gaussian likelihood fits. Pass method names or method -> options."""
    lib = _analysis_library()
    cases = methods.items() if hasattr(methods, "items") else ((name, {}) for name in methods)
    shared_predictors = tuple(predictors)
    requests = []
    for name, options in cases:
      options = dict(options)
      columns = options.pop("predictors", shared_predictors if name in {"pgls", "pgls-lambda"} else ())
      request, _, _ = _request(self, name, values, columns, None, None, None, allow_missing, options)
      requests.append(request)
    if not requests:
      raise ValueError("Supply at least one comparison method")
    entries = (_Comparison * len(requests))()
    _check(lib.bt_compare(self._context(), (_Request * len(requests))(*requests), len(requests), entries))
    return [dict(_scalars(entry), method=lib.bt_method_name(entry.method).decode()) for entry in entries]

  def close(self):
    """Release the tree after all calls using it have returned."""
    if not hasattr(self, "_owner_lock"):
      return
    with self._owner_lock:
      if self._analysis_context:
        _analysis_library().bt_context_free(self._analysis_context)
        self._analysis_context = C.c_void_p()
      if self._pointer:
        _library().crpx_tree_free(self._pointer)
        self._pointer = C.c_void_p()

  def __enter__(self):
    self._alive()
    return self

  def __copy__(self):
    raise TypeError("Tree owns C memory; create a new Tree(tree.newick) to copy it")

  def __deepcopy__(self, memo):
    return self.__copy__()

  def __exit__(self, *_):
    self.close()

  def __del__(self):
    self.close()

  @property
  def nodes(self):
    self._alive()
    lib = _library()
    result = []
    for i in range(lib.crpx_tree_node_count(self._pointer)):
      label = lib.crpx_tree_label(self._pointer, i)
      parent = lib.crpx_tree_parent(self._pointer, i)
      result.append({"node_id": i, "label": label.decode() if label else None,
                     "parent_id": None if parent == 2**32 - 1 else parent,
                     "is_tip": lib.crpx_tree_first_child(self._pointer, i) == 2**32 - 1})
    return result

  @property
  def newick(self):
    self._alive()
    pointer = C.c_void_p()
    _check(_library().crpx_tree_to_newick(self._pointer, C.byref(pointer)))
    try:
      return C.string_at(pointer).decode()
    finally:
      _library().crpx_tree_string_free(pointer)

  def _observations(self, values, kind=C.c_double, transform=float, allow_missing=False):
    nodes = self.nodes
    names = [node["label"] for node in nodes if node["is_tip"]]
    if any(name is None for name in names) or len(set(names)) != len(names):
      raise ValueError("Tree requires unique named tips")
    if set(values) - set(names):
      raise ValueError("Metadata contains taxa absent from the tree")
    if not allow_missing and set(values) != set(names):
      raise ValueError("Metadata and tree require the same taxon names; use allow_missing=True for omitted tips")
    array = (kind * len(nodes))()
    for node in nodes:
      if node["is_tip"]:
        array[node["node_id"]] = transform(values.get(node["label"]))
    return array

  def _continuous(self, values, allow_missing):
    def convert(value):
      if value is None:
        if allow_missing:
          return math.nan
        raise ValueError("Unknown continuous observations require allow_missing=True")
      number = float(value)
      if math.isnan(number) and not allow_missing:
        raise ValueError("NaN observations require allow_missing=True")
      if math.isinf(number):
        raise ValueError("Infinite observations are invalid")
      return number
    return self._observations(values, transform=convert, allow_missing=allow_missing)

  def midpoint_root(self):
    """Return a new tree; node IDs may change."""
    return self.analyse("midpoint")

  def extend_tips(self):
    """Return (new tree, added length), with internal edges fixed."""
    return self.analyse("extend-tips")

  @classmethod
  def upgma(cls, metadata, *, logger=None):
    """Build a descriptive tree from taxon -> sequence of scaled numeric features."""
    return _analyse(None, "upgma", metadata=metadata, _tree_type=cls, logger=logger)

  def _brownian_dict(self, fit, values):
    nodes = self.nodes
    for node in nodes:
      i = node["node_id"]
      observed = node["is_tip"] and values.get(node["label"]) is not None
      if observed:
        observed = not math.isnan(float(values[node["label"]]))
      node.update(mean=fit.mean[i], variance=fit.variance[i], observed=observed)
    return {"root_mean": fit.root_mean, "sigma2": fit.sigma2, "log_likelihood": fit.log_likelihood,
            "observed_tips": fit.tips, "nodes": nodes}

  def brownian(self, values, allow_missing=False):
    """Fit observed-data likelihood; predict missing tips with conditional variance."""
    return self.analyse("brownian", values, allow_missing=allow_missing)

  def brownian_many(self, traits, allow_missing=False):
    """Independent fits: mapping trait name -> taxon/value mapping."""
    return self.analyse("brownian-batch", traits, allow_missing=allow_missing)

  def _states(self, values, states, allow_missing=False):
    states = list(states) if states is not None else sorted({x for x in values.values() if x is not None}, key=str)
    if not states or None in states or len(set(states)) != len(states):
      raise ValueError("Supply a nonempty unique state alphabet; None is reserved for unknown")
    codes = {state: i for i, state in enumerate(states)}
    missing = _size(-1).value
    array = self._observations(values, _size, lambda x: missing if x is None else codes[x], allow_missing)
    return states, array

  def discrete(self, values, states=None, rate=1.0, fit_rate=False, allow_missing=False):
    return self.analyse("discrete", values, states=states, rate=rate, fit_rate=fit_rate, allow_missing=allow_missing)

  def _discrete_dict(self, fit, states, values):
    nodes = self.nodes
    for node in nodes:
      i = node["node_id"]
      node["probabilities"] = [fit.probabilities[i * len(states) + s] for s in range(len(states))]
      node["observed"] = node["is_tip"] and values.get(node["label"]) is not None
    return {"states": states, "rate": fit.rate, "log_likelihood": fit.log_likelihood, "nodes": nodes}

  def discrete_likelihoods(self, values, states, rate=1.0, fit_rate=False, allow_missing=False):
    """Taxon -> likelihood vector p(observation|state); None means all ones.

    Weights need not sum to one. Convert posterior vectors using their prior.
    """
    return self.analyse("discrete-likelihoods", values, states=states, rate=rate,
                        fit_rate=fit_rate, allow_missing=allow_missing)

  def parsimony(self, values, states=None, ordered=False, allow_missing=False):
    return self.analyse("parsimony", values, states=states, ordered=ordered, allow_missing=allow_missing)

  def pic(self, values, allow_missing=False):
    """Contrasts from observed tips."""
    return self.analyse("pic", values, allow_missing=allow_missing)

  def pgls(self, response, predictors=(), allow_missing=False):
    """Predictors are taxon -> number mappings; incomplete rows are omitted."""
    return self.analyse("pgls", response, predictors=predictors, allow_missing=allow_missing)


# These structures mirror the public C ABI. The initial loader also serves tree construction.
# The common entry points are resolved on the first analysis.
class _GaussianOptions(C.Structure):
  _fields_ = [(name, C.c_double) for name in ("alpha", "decay", "root", "optimum")] + [
    ("stationary_root", C.c_bool), ("edge_optimum", _doublep), ("edge_rate", _doublep)]


class _ShivaOptions(C.Structure):
  _fields_ = [(name, C.c_double) for name in ("alpha", "optimum_penalty", "variance_penalty", "tolerance")] + [
    ("max_iterations", _size)]


class _AssociationOptions(C.Structure):
  _fields_ = [("ancestral", C.c_bool), ("genotype_events", C.c_bool),
    ("scoary_direction", C.c_int),
    ("edge_mask", C.POINTER(C.c_ubyte)), ("tip_weights", _doublep),
    *((name, C.c_double) for name in ("pseudocount", "branch_cap", "lambda_", "random_variance", "tolerance")),
    ("max_iterations", _size), ("root_weights", C.c_double * 4)]


class _TailOptions(C.Structure):
  _fields_ = [("tail", C.c_int), *((name, C.c_double) for name in ("observed", "centre", "fraction")),
    ("minimum", _size)]


class _ShrinkageOptions(C.Structure):
  _fields_ = [("scales", _doublep), ("components", _size), ("max_iterations", _size),
    ("tolerance", C.c_double), ("null_weight", C.c_double)]


_DrawCallback = C.CFUNCTYPE(C.c_int, C.c_void_p, C.c_uint64, _size)
_ScoresCallback = C.CFUNCTYPE(C.c_int, C.c_void_p, _doublep, _size)


class _ResamplingRequest(C.Structure):
  _fields_ = [("observed", _doublep), ("tails", C.POINTER(C.c_int)), ("centres", _doublep),
    ("count", _size), ("simulations", _size), ("seed", C.c_uint64), ("keep_samples", C.c_bool),
    ("draw", _DrawCallback), ("evaluate", _ScoresCallback), ("user_data", C.c_void_p)]


class _Request(C.Structure):
  _fields_ = [
    ("size", _size), ("method", C.c_int),
    *((name, _doublep) for name in ("values", "predictors", "covariate", "tip_noise")),
    ("states", C.POINTER(_size)), ("names", C.POINTER(C.c_char_p)),
    *((name, _size) for name in ("value_count", "state_count", "predictor_count", "columns", "names_count", "alphabet")),
    *((name, C.c_double) for name in ("tolerance", "rate", "lambda_")),
    *((name, C.c_bool) for name in ("fit_rate", "ordered", "keep_samples")),
    ("simulations", _size), ("seed", C.c_uint64), ("gaussian", _GaussianOptions),
    ("shiva", _ShivaOptions), ("transform", C.c_int), ("reference", _size),
    ("association", _AssociationOptions), ("resampling", C.POINTER(_ResamplingRequest)),
    ("tail", _TailOptions), ("shrinkage", _ShrinkageOptions)]


class _PairScore(C.Structure):
  _fields_ = [*((name, _size) for name in ("tips", "pairs", "supporting_minimum", "supporting_maximum")),
    *((name, C.c_double) for name in ("score", "signed_score", "prevalence"))]


class _Logistic(C.Structure):
  _fields_ = [*((name, _size) for name in ("tips", "parameters", "iterations")),
    ("score", C.c_double), ("log_penalised_likelihood", C.c_double),
    *((name, _doublep) for name in ("coefficients", "probabilities", "latent"))]


class _BinaryModel(C.Structure):
  _fields_ = [*((name, C.c_double) for name in ("gain", "loss", "root_probability", "log_likelihood")),
    ("flags", C.c_uint)]


class _Pagel(C.Structure):
  _fields_ = [("tips", _size), *((name, C.c_double) for name in
    ("score", "independent_log_likelihood", "dependent_log_likelihood")),
    ("independent_rates", C.c_double * 8), ("dependent_rates", C.c_double * 8), ("flags", C.c_uint)]


class _Resampling(C.Structure):
  _fields_ = [("count", _size), ("simulations", _size), ("seed", C.c_uint64),
    *((name, _doublep) for name in ("observed", "mean", "standard_deviation", "p_values", "samples")),
    ("extreme", C.POINTER(_size))]


class _ParetoFit(C.Structure):
  _fields_ = [("observations", _size), ("exceedances", _size),
    *((name, C.c_double) for name in ("threshold", "shape", "scale", "tail_mass"))]


class _Pareto(C.Structure):
  _fields_ = [("fit", _ParetoFit), *((name, C.c_double) for name in ("p_value", "log_p_value", "empirical_p_value"))]


class _Shrinkage(C.Structure):
  _fields_ = [("count", _size), ("components", _size), ("iterations", _size), ("log_likelihood", C.c_double),
    *((name, _doublep) for name in ("scales", "weights", "mean", "standard_deviation",
                                   "local_false_sign_rate", "local_false_discovery_rate")), ("converged", C.c_uint)]


class _NullOptions(C.Structure):
  _fields_ = [("kind", C.c_int), ("binary", _BinaryModel), ("event_counts", C.POINTER(_size)),
    ("root_probabilities", _doublep), ("event_count", _size), ("root_probability", C.c_double),
    ("branch_cap", C.c_double), ("edge_mask", C.POINTER(C.c_ubyte))]


class _Comparison(C.Structure):
  _fields_ = [("method", C.c_int), ("tips", _size), ("parameters", _size),
              ("log_likelihood", C.c_double), ("aic", C.c_double), ("aicc", C.c_double), ("flags", C.c_uint)]


class _TreeInfo(C.Structure):
  _fields_ = [("nodes", _size), ("tips", _size), ("minimum_tip_depth", C.c_double),
              ("maximum_tip_depth", C.c_double), ("ultrametric", C.c_bool)]


class _Gaussian(C.Structure):
  _fields_ = [("nodes", _size), ("tips", _size), ("parameters", _size),
              *((name, C.c_double) for name in ("alpha", "decay", "root", "optimum", "sigma2",
                                                "log_likelihood", "peak_time", "likelihood_sigma2")),
              ("mean", _doublep), ("variance", _doublep), ("flags", C.c_uint)]


class _Lambda(C.Structure):
  _fields_ = [("fit", _PGLS), ("lambda", C.c_double), ("t_scores", _doublep),
              ("coefficient_p_values", _doublep), ("flags", C.c_uint)]


class _Signal(C.Structure):
  _fields_ = [("tips", _size), ("ones", _size), ("simulations", _size), ("seed", C.c_uint64),
              *((name, C.c_double) for name in
                ("d", "observed", "mean_random", "mean_brownian", "random_p_score", "brownian_p_score")),
              ("random_scores", _doublep), ("brownian_scores", _doublep)]


class _Shiva(C.Structure):
  _fields_ = [*((name, _size) for name in ("nodes", "tips", "parameters", "iterations")),
              *((name, C.c_double) for name in
                ("alpha", "root_mean", "sigma2", "log_likelihood", "bic", "optimum_penalty", "variance_penalty")),
              *((name, _doublep) for name in ("optimum_shift", "variance_shift", "edge_optimum", "edge_variance")),
              ("flags", C.c_uint)]


class _CompositionPIC(C.Structure):
  _fields_ = [("count", _size), ("node", C.POINTER(_id)),
              *((name, _doublep) for name in ("variance", "squared_norm", "noise", "covariate", "difference"))]


class _Vector(C.Structure):
  _fields_ = [("count", _size), ("values", _doublep)]


def _analysis_library():
  lib = _library()
  with _library_lock:
    if not getattr(lib, "_analysis_ready", False):
      _bind_analysis(lib)
      lib._analysis_ready = True
    return lib


def _bind_analysis(lib):
  pointer = C.c_void_p
  signatures = {
    "bt_method_name": ([C.c_int], C.c_char_p),
    "bt_method_lookup": ([C.c_char_p, C.POINTER(C.c_int)], C.c_int),
    "bt_request_init": ([C.POINTER(_Request), _size, C.c_int], C.c_int),
    "bt_context_create_with_logger": ([pointer, _LogCallback, pointer, C.POINTER(pointer)], C.c_int),
    "bt_context_free": ([pointer], None),
    "bt_run": ([pointer, C.POINTER(_Request), C.POINTER(pointer)], C.c_int),
    "bt_result_data": ([pointer, C.c_int], pointer),
    "bt_result_take_tree": ([pointer, _doublep], pointer),
    "bt_result_free": ([pointer], None),
    "bt_compare": ([pointer, C.POINTER(_Request), _size, C.POINTER(_Comparison)], C.c_int),
    "bt_association_options_default": ([], _AssociationOptions),
    "bt_association_prepare": ([pointer, C.POINTER(pointer)], C.c_int),
    "bt_association_workspace_free": ([pointer], None),
    "bt_association_scores": ([pointer, _doublep, _doublep, C.POINTER(C.c_int), _size,
      C.POINTER(_AssociationOptions), C.POINTER(_PairScore)], C.c_int),
    "bt_null_options_default": ([C.c_int], _NullOptions),
    "bt_null_create": ([pointer, _doublep, C.POINTER(_NullOptions), C.POINTER(pointer)], C.c_int),
    "bt_null_draw": ([pointer, C.c_uint64, _size, _doublep, _size], C.c_int),
    "bt_null_free": ([pointer], None),
    "bt_adjust_p_values": ([_doublep, _size, C.c_int, _doublep], C.c_int),
    "bt_branch_outlier_cap": ([pointer, _doublep], C.c_int),
    "bt_scoary_binomial": ([C.POINTER(_PairScore), _doublep, _doublep], C.c_int),
  }
  for name, (args, result) in signatures.items():
    function = getattr(lib, name)
    function.argtypes, function.restype = args, result


def methods():
  """Names registered by the shared library, in stable method-ID order."""
  lib = _analysis_library()
  result = []
  while name := lib.bt_method_name(len(result)):
    result.append(name.decode())
  return tuple(result)


_gaussian_methods = {"morley-bm", "ou", "early-burst", "ehd", "regime-ou"}
_tree_result_methods = {"upgma", "midpoint", "extend-tips"}
_discrete_methods = {"discrete", "discrete-likelihoods"}
_pair_methods = {"scoary", "treewas-simultaneous", "treewas-subsequent", "phyc", "evolink", "goldfinder", "simphyni"}
_regression_methods = {"pgls", "pgls-lambda", "pgls-association", "phylo-logistic"}


def _array(values):
  return (C.c_double * len(values))(*values)


def _unsigned(value, upper, name):
  if not isinstance(value, int) or not 0 <= value <= upper:
    raise ValueError(f"{name} must be an integer between 0 and {upper}")
  return value


def _request(tree, method, values, predictors, matrix, metadata, states, allow_missing, options):
  lib = _analysis_library()
  predictors = tuple(predictors)
  if predictors and method not in (_regression_methods | _pair_methods | {"pagel-binary", "composition-noise", "shrinkage"}):
    raise TypeError(f"{method} does not accept predictors")
  if matrix is not None and method not in {"composition-pic", "discrete-likelihoods"}:
    raise TypeError(f"{method} does not accept a matrix")
  if metadata is not None and method != "upgma":
    raise TypeError(f"{method} does not accept UPGMA metadata")
  if states is not None and method not in (_discrete_methods | {"parsimony"}):
    raise TypeError(f"{method} does not accept an arbitrary state alphabet")
  request = _Request()
  method_id = C.c_int()
  _check(lib.bt_method_lookup(method.encode(), C.byref(method_id)))
  _check(lib.bt_request_init(C.byref(request), C.sizeof(request), method_id))
  labels = None
  sources = values if values is not None else {}
  if method == "upgma":
    metadata = metadata if metadata is not None else values
    names = list(metadata)
    if len(names) < 2 or any(not isinstance(name, str) or not name or "\0" in name for name in names):
      raise ValueError("UPGMA requires at least two nonempty string taxon names")
    width = len(metadata[names[0]])
    if not width or any(len(metadata[name]) != width for name in names):
      raise ValueError("UPGMA feature rows must have the same positive length")
    request.names = (C.c_char_p * len(names))(*(name.encode() for name in names))
    request.names_count, request.columns = len(names), width
    data = _array([float(x) for name in names for x in metadata[name]])
    request.values, request.value_count = data, len(data)
  elif method in {"composition-transform", "composition-noise", "signal-scale", "pareto-tail", "shrinkage"}:
    data = _array(list(values))
    request.values, request.value_count = data, len(data)
    if method in {"composition-noise", "shrinkage"}:
      weights = _array(list(predictors))
      request.predictors, request.predictor_count = weights, len(weights)
  else:
    if tree is None:
      raise ValueError(f"{method} requires a tree")
    tree._alive()
    if method in {"signal-d", "signal-dispersion"}:
      data = tree._observations(sources, _size,
        lambda x: _unsigned(x, 1, "binary state"), allow_missing=False)
      request.states, request.state_count = data, len(data)
    elif method in {"discrete", "parsimony"}:
      if method == "parsimony" and options.get("ordered") and states is None:
        raise ValueError("Ordered parsimony requires an explicit ordered state alphabet")
      labels, data = tree._states(sources, states, allow_missing)
      request.states, request.state_count, request.alphabet = data, len(data), len(labels)
    elif method in {"composition-pic", "discrete-likelihoods"}:
      sources = matrix if matrix is not None else sources
      tree._observations(sources, transform=lambda _: 0, allow_missing=allow_missing and method == "discrete-likelihoods")
      if method == "discrete-likelihoods":
        labels = list(states) if states is not None else []
        if len(labels) < 2 or None in labels or len(set(labels)) != len(labels):
          raise ValueError("Supply at least two unique state labels")
        width = len(labels)
        request.alphabet = width
      else:
        width = len(next(iter(sources.values())))
        request.columns = width
      rows = []
      for node in tree.nodes:
        row = sources.get(node["label"]) if node["is_tip"] else None
        if row is not None and len(row) != width:
          raise ValueError("All matrix rows must match the declared width")
        rows.extend([1.] * width if row is None else (float(x) for x in row))
      data = _array(rows)
      request.values, request.value_count = data, len(data)
      for name in ("covariate", "tip_noise"):
        if name in options:
          setattr(request, name, tree._continuous(options.pop(name), False))
    elif method == "brownian-batch":
      labels = list(sources)
      if not labels:
        raise ValueError("At least one trait is required")
      columns = [tree._continuous(sources[name], allow_missing) for name in labels]
      data = _array([column[i] for i in range(len(columns[0])) for column in columns])
      request.values, request.value_count, request.columns = data, len(data), len(columns)
    elif method not in (_tree_result_methods | {"inspect"}):
      if method in _pair_methods and options.get("ancestral"):
        if len(sources) != len(tree.nodes) or any(len(column) != len(sources) for column in predictors):
          raise ValueError("ancestral arrays need one value for every node ID")
        data = _array(sources)
      else:
        data = tree._continuous(sources, allow_missing)
      request.values, request.value_count = data, len(data)
      if method in (_regression_methods | _pair_methods | {"pagel-binary"}):
        if method in _pair_methods and (options.get("ancestral") or options.get("genotype_events")):
          columns = [_array(column) for column in predictors]
          if any(len(column) != len(data) for column in columns):
            raise ValueError("Node arrays need one value per node ID")
        else:
          columns = [tree._continuous(column, allow_missing) for column in predictors]
        request.predictors = _array([column[i] for i in range(len(data)) for column in columns])
        request.predictor_count = len(columns)

  method_options = {
    "discrete": ("fit_rate", "rate"), "discrete-likelihoods": ("fit_rate", "rate"),
    "parsimony": ("ordered",), "signal-d": ("keep_samples",),
  }
  for option in method_options.get(method, ()):
    if option in options:
      setattr(request, option, options.pop(option))
  if method == "inspect" and "tolerance" in options:
    request.tolerance = options.pop("tolerance")
  integer_options = {"signal-d": ("simulations", "seed"), "composition-transform": ("reference",)}
  for option in integer_options.get(method, ()):
    if option in options:
      upper = (1 << 64) - 1 if option == "seed" else _size(-1).value
      setattr(request, option, _unsigned(options.pop(option), upper, option))
  if method in {"pgls-lambda", "pgls-association"} and "lambda_" in options:
    lambda_ = options.pop("lambda_")
    request.lambda_ = math.nan if lambda_ is None else float(lambda_)
  if method == "composition-transform" and "transform" in options:
    request.transform = ("clr", "ilr", "alr").index(options.pop("transform"))
  if method in _gaussian_methods:
    for option in ("alpha", "decay", "root", "optimum", "stationary_root", "edge_rate", "edge_optimum"):
      if option not in options:
        continue
      val = options.pop(option)
      if option in {"edge_rate", "edge_optimum"}:
        if len(val) != len(tree.nodes):
          raise ValueError(f"{option} needs one entry per node")
        val = _array(val)
      elif val is None and option != "stationary_root":
        val = math.nan
      setattr(request.gaussian, option, val)
  if method in (_pair_methods | {"phylo-logistic", "pagel-binary", "binary-fit", "simphyni-fit"}):
    _association_options(request.association, options, len(tree.nodes))
  if method == "pareto-tail":
    for name, _ in _TailOptions._fields_:
      if name in options:
        value = options.pop(name)
        if name == "tail": value = ("upper", "lower", "absolute").index(value)
        if name == "minimum": value = _unsigned(value, _size(-1).value, name)
        setattr(request.tail, name, value)
  if method == "shrinkage":
    if "scales" in options:
      scales = _array(options.pop("scales"))
      request.shrinkage.scales, request.shrinkage.components = scales, len(scales)
    for name in ("max_iterations", "tolerance", "null_weight"):
      if name in options:
        value = options.pop(name)
        if name == "max_iterations": value = _unsigned(value, _size(-1).value, name)
        setattr(request.shrinkage, name, value)
  if method == "shiva":
    for option, _ in _ShivaOptions._fields_:
      if option in options:
        val = options.pop(option)
        if option == "max_iterations":
          val = _unsigned(val, _size(-1).value, option)
        setattr(request.shiva, option, math.nan if val is None else val)
  if options:
    raise TypeError(f"Unexpected options for {method}: {', '.join(options)}")
  return request, labels, sources


def _association_options(target, options, nodes):
  """Consume only declared options, retaining ctypes-owned arrays with the request."""
  for name, _ in _AssociationOptions._fields_:
    if name not in options:
      continue
    value = options.pop(name)
    if name in {"tip_weights", "edge_mask"}:
      if len(value) != nodes: raise ValueError(f"{name} needs one entry per node")
      value = (C.c_ubyte * nodes)(*[_unsigned(x, 1, name) for x in value]) if name == "edge_mask" else _array(value)
    elif name == "root_weights":
      if len(value) != 4: raise ValueError("root_weights must contain four numbers")
      value = (C.c_double * 4)(*value)
    elif name == "max_iterations": value = _unsigned(value, _size(-1).value, name)
    elif name == "scoary_direction" and value not in (-1, 0, 1): raise ValueError("scoary_direction is -1, 0 or 1")
    setattr(target, name, value)


def _scalars(fit):
  return {name: getattr(fit, name) for name, typ in fit._fields_
          if typ in (_size, C.c_double, C.c_uint, C.c_uint64, C.c_bool)}


def _pgls_dict(fit):
  return {"coefficients": list(fit.coefficients[:fit.parameters]),
          "standard_errors": list(fit.standard_errors[:fit.parameters]),
          "sigma2": fit.sigma2, "log_likelihood": fit.log_likelihood, "used_tips": fit.tips}


def _analysis_result(lib, result, tree, kind, method, labels, sources, tree_type, logger):
  if method in _tree_result_methods:
    added = C.c_double()
    transformed = tree_type._adopt(C.c_void_p(lib.bt_result_take_tree(result, C.byref(added))), logger)
    return (transformed, added.value) if method == "extend-tips" else transformed
  payload = lib.bt_result_data(result, kind)
  types = {"inspect": _TreeInfo, "brownian": _Brownian, "brownian-batch": _BrownianBatch,
           "pgls": _PGLS, "pgls-lambda": _Lambda, "pic": _PIC, "discrete": _Discrete,
           "discrete-likelihoods": _Discrete, "parsimony": _Parsimony, "signal-d": _Signal,
           "shiva": _Shiva, "composition-pic": _CompositionPIC, "composition-transform": _Vector,
           "composition-noise": C.c_double, "pgls-association": _Lambda,
           "phylo-logistic": _Logistic, "pagel-binary": _Pagel, "binary-fit": _BinaryModel,
           "simphyni-fit": _BinaryModel,
           "signal-dispersion": C.c_double, "signal-squared": C.c_double,
           "signal-scale": C.c_double, "resample": _Resampling,
           "pareto-tail": _Pareto, "shrinkage": _Shrinkage, **{name: _PairScore for name in _pair_methods}}
  fit = C.cast(payload, C.POINTER(_Gaussian if method in _gaussian_methods else types[method])).contents
  if method == "brownian":
    return tree._brownian_dict(fit, sources)
  if method == "brownian-batch":
    return {name: tree._brownian_dict(fit.results[j].contents, sources[name]) for j, name in enumerate(labels)}
  if method in _gaussian_methods:
    data = _scalars(fit)
    data["nodes"] = tree.nodes
    for node in data["nodes"]:
      i = node["node_id"]
      node.update(mean=fit.mean[i], variance=fit.variance[i])
    return data
  if method.startswith("discrete"):
    return tree._discrete_dict(fit, labels, sources)
  if method == "parsimony":
    nodes = tree.nodes
    for node in nodes:
      i = node["node_id"]
      node.update(assignment=labels[fit.assignment[i]],
                  observed=node["is_tip"] and sources.get(node["label"]) is not None,
                  optimal_states=[labels[s] for s in range(len(labels)) if fit.optimal[i * len(labels) + s]])
    return {"nodes": nodes, "states": labels, "score": fit.score}
  if method == "pic":
    return [{"node_id": fit.node[i], "contrast": fit.contrast[i], "variance": fit.variance[i]}
            for i in range(fit.count)]
  if method == "pgls":
    return _pgls_dict(fit)
  if method in {"pgls-lambda", "pgls-association"}:
    data = _pgls_dict(fit.fit)
    data.update({"lambda": getattr(fit, "lambda"), "flags": fit.flags,
                 "t_scores": list(fit.t_scores[:fit.fit.parameters]),
                 "coefficient_p_values": list(fit.coefficient_p_values[:fit.fit.parameters])})
    if method == "pgls-association": data["score"] = fit.t_scores[1]
    return data
  if method in {"composition-noise", "signal-dispersion", "signal-squared", "signal-scale"}:
    return fit.value
  if method == "composition-transform":
    return list(fit.values[:fit.count])
  data = _scalars(fit)
  if method == "phylo-logistic":
    data["coefficients"] = list(fit.coefficients[:fit.parameters])
    data["probabilities"] = list(fit.probabilities[:len(tree.nodes)])
    data["latent"] = list(fit.latent[:len(tree.nodes)])
  if method == "pagel-binary":
    data.update(independent_rates=list(fit.independent_rates), dependent_rates=list(fit.dependent_rates))
  if method == "pareto-tail": data["fit"] = _scalars(fit.fit)
  if method == "shrinkage":
    for name in ("scales", "weights", "mean", "standard_deviation", "local_false_sign_rate", "local_false_discovery_rate"):
      data[name] = list(getattr(fit, name)[:fit.components if name in {"scales", "weights"} else fit.count])
  lengths = {"signal-d": "simulations", "shiva": "nodes", "composition-pic": "count"}
  if method in lengths:
    count = getattr(fit, lengths[method])
    for field, typ in fit._fields_:
      if typ in (_doublep, C.POINTER(_id)):
        pointer = getattr(fit, field)
        data[field] = list(pointer[:count]) if pointer else None
  return data


def _analyse(tree, method, values=None, *, predictors=(), matrix=None, metadata=None,
             states=None, allow_missing=False, _tree_type=Tree, logger=None, **options):
  if method == "resample":
    if predictors or matrix is not None or metadata is not None or states is not None or allow_missing:
      raise TypeError("resample accepts observed scores, draw and score callbacks, and sampling options")
    return resample(values, logger=tree._logger if tree is not None else logger, **options)
  request, labels, sources = _request(tree, method, values, predictors, matrix, metadata,
                                      states, allow_missing, options)
  lib = _analysis_library()
  owned_context = C.c_void_p()
  if tree is not None:
    if logger is not None:
      raise TypeError("Pass logger when constructing the Tree")
    logger = tree._logger
    context = tree._context()
  elif logger is not None:
    native_logger = _log_callback(logger)
    _check(lib.bt_context_create_with_logger(None, native_logger, None, C.byref(owned_context)))
    context = owned_context
  else:
    context = None
  result = C.c_void_p()
  try:
    _check(lib.bt_run(context, C.byref(request), C.byref(result)))
    return _analysis_result(lib, result, tree, request.method, method, labels, sources, _tree_type, logger)
  finally:
    lib.bt_result_free(result)
    lib.bt_context_free(owned_context)


def analyse(method, values=None, **options):
  """Run a tree-independent method such as UPGMA or a compositional transform."""
  return _analyse(None, method, values, **options)


class AssociationScorer:
  """Prepared score-only workspace. Share a Tree, but give each worker its own scorer.

  Calling the object returns a mapping of method names to numerical scores.
  Use details() to retain signed scores and Scoary's pairing counts as well.
  """
  def __init__(self, tree, methods, *, allow_missing=False, **options):
    self._pointer = C.c_void_p()
    self._nodes = tree.nodes
    self.methods = (methods,) if isinstance(methods, str) else tuple(methods)
    if not self.methods or len(set(self.methods)) != len(self.methods) or set(self.methods) - _pair_methods:
      raise ValueError("Choose distinct pair-score methods from the method catalogue")
    lib = _analysis_library()
    self._ids = (C.c_int * len(self.methods))()
    for i, name in enumerate(self.methods):
      value = C.c_int()
      _check(lib.bt_method_lookup(name.encode(), C.byref(value)))
      self._ids[i] = value.value
    self._options = lib.bt_association_options_default()
    _association_options(self._options, options, len(self._nodes))
    if options: raise TypeError(f"Unexpected score options: {', '.join(options)}")
    self._allow_missing = allow_missing
    _check(lib.bt_association_prepare(tree._pointer, C.byref(self._pointer)))

  def details(self, first, second):
    if not self._pointer: raise ValueError("Scorer has been closed")
    a = _node_values(self._nodes, first, self._options.ancestral, self._allow_missing)
    b = _node_values(self._nodes, second, self._options.ancestral or self._options.genotype_events,
                     self._allow_missing)
    results = (_PairScore * len(self.methods))()
    _check(_analysis_library().bt_association_scores(self._pointer, a, b, self._ids,
      len(self.methods), C.byref(self._options), results))
    return {name: _scalars(value) for name, value in zip(self.methods, results)}

  def __call__(self, first, second):
    return {name: result["score"] for name, result in self.details(first, second).items()}

  def close(self):
    if getattr(self, "_pointer", None):
      _analysis_library().bt_association_workspace_free(self._pointer)
      self._pointer = C.c_void_p()

  def __enter__(self): return self
  def __exit__(self, *_): self.close()
  def __del__(self): self.close()
  def __copy__(self): raise TypeError("Create a separate scorer for each worker")
  def __deepcopy__(self, memo): return self.__copy__()


def _node_values(nodes, values, ancestral=False, allow_missing=False):
  """Convert a label mapping or an explicitly node-indexed history without retaining it."""
  if ancestral:
    if hasattr(values, "keys") or len(values) != len(nodes):
      raise ValueError("A history needs a sequence with one value per node ID")
    return _array(values)
  names = [node["label"] for node in nodes if node["is_tip"]]
  if None in names or len(set(names)) != len(names): raise ValueError("Tree requires unique named tips")
  if set(values) - set(names) or (not allow_missing and set(values) != set(names)):
    raise ValueError("Metadata and tree must have matching tip names")
  result = [math.nan] * len(nodes)
  for node in nodes:
    if node["is_tip"]:
      value = values.get(node["label"])
      if value is None: value = math.nan
      value = float(value)
      if math.isinf(value) or (math.isnan(value) and not allow_missing):
        raise ValueError("Missing values require allow_missing=True; infinity is invalid")
      result[node["node_id"]] = value
  return _array(result)


class NullGenerator:
  """Independent deterministic draws indexed by (seed, replicate); no implicit test.

  kind is permutation, binary-ctmc, branch-events, brownian-threshold or phyc.
  PHYC produces edge-event arrays, while CTMC and branch-events can return full
  histories with ancestral=True. Each worker must own a separate generator.
  """
  def __init__(self, tree, values, kind, *, allow_missing=False, **options):
    self._pointer = C.c_void_p()
    self._nodes = tree.nodes
    self.kind = kind
    lib = _analysis_library()
    kinds = ("permutation", "binary-ctmc", "branch-events", "brownian-threshold", "phyc")
    settings = lib.bt_null_options_default(kinds.index(kind))
    if "model" in options:
      model = options.pop("model")
      for name in ("gain", "loss", "root_probability"):
        setattr(settings.binary, name, model[name])
    if "event_counts" in options:
      counts = list(options.pop("event_counts"))
      settings.event_counts = (_size * len(counts))(*[_unsigned(x, _size(-1).value, "event count") for x in counts])
      settings.event_count = len(counts)
    if "root_probabilities" in options:
      roots = list(options.pop("root_probabilities"))
      if len(roots) != settings.event_count: raise ValueError("Supply one root probability per event count")
      settings.root_probabilities = _array(roots)
    if "edge_mask" in options:
      mask = list(options.pop("edge_mask"))
      if len(mask) != len(self._nodes): raise ValueError("edge_mask needs one entry per node")
      settings.edge_mask = (C.c_ubyte * len(mask))(*[_unsigned(x, 1, "edge mask") for x in mask])
    for name in ("root_probability", "branch_cap"):
      if name in options: setattr(settings, name, options.pop(name))
    if options: raise TypeError(f"Unexpected generator options: {', '.join(options)}")
    data = _node_values(self._nodes, values, allow_missing=allow_missing)
    _check(lib.bt_null_create(tree._pointer, data, C.byref(settings), C.byref(self._pointer)))

  def draw(self, seed, replicate, *, ancestral=False):
    if not self._pointer: raise ValueError("Generator has been closed")
    if ancestral and self.kind in {"permutation", "brownian-threshold"}:
      raise ValueError("This generator produces tip observations, not binary ancestral histories")
    seed = _unsigned(seed, (1 << 64) - 1, "seed")
    replicate = _unsigned(replicate, _size(-1).value, "replicate")
    values = (C.c_double * len(self._nodes))()
    _check(_analysis_library().bt_null_draw(self._pointer, seed, replicate, values, len(values)))
    if ancestral or self.kind == "phyc": return list(values)
    return {node["label"]: values[node["node_id"]] for node in self._nodes if node["is_tip"]}

  def close(self):
    if getattr(self, "_pointer", None):
      _analysis_library().bt_null_free(self._pointer)
      self._pointer = C.c_void_p()

  def __enter__(self): return self
  def __exit__(self, *_): self.close()
  def __del__(self): self.close()
  def __copy__(self): raise TypeError("Create a separate generator for each worker")
  def __deepcopy__(self, memo): return self.__copy__()


def resample(observed, draw, score, *, simulations, seed=0, tails="upper", centres=None,
             keep_samples=False, logger=None):
  """Draw once per replicate and compute every requested score on that draw.

  draw(seed, replicate) returns any Python object; score(object) returns a
  numeric scalar, sequence or named mapping matching observed. Callback errors
  propagate to the caller. Tails are upper, lower, absolute or two-sided.
  """
  named = hasattr(observed, "keys")
  scalar = isinstance(observed, (int, float))
  names = list(observed) if named else None
  values = [observed[name] for name in names] if named else [observed] if scalar else list(observed)
  n = len(values)
  if not n: raise ValueError("Supply at least one observed score")
  if isinstance(tails, str): tails = [tails] * n
  if centres is None: centres = [0.] * n
  if len(tails) != n or len(centres) != n: raise ValueError("Supply one tail and centre per score")
  tail_ids = ("upper", "lower", "absolute", "two-sided")
  q = _ResamplingRequest()
  q.observed, q.tails, q.centres = _array(values), (C.c_int * n)(*(tail_ids.index(t) for t in tails)), _array(centres)
  q.count = n
  q.simulations = _unsigned(simulations, _size(-1).value, "simulations")
  q.seed = _unsigned(seed, (1 << 64) - 1, "seed")
  q.keep_samples = keep_samples
  sample, errors = [], []

  @_DrawCallback
  def generate(_, seed, replicate):
    try:
      sample[:] = [draw(seed, replicate)]
      return 0
    except Exception as error:
      errors.append(error)
      return 1

  @_ScoresCallback
  def evaluate(_, output, count):
    try:
      result = score(sample[0])
      if named:
        if set(result) != set(names): raise ValueError("Callback score names changed")
        result = [result[name] for name in names]
      elif scalar: result = [result]
      else: result = list(result)
      if len(result) != count: raise ValueError("Callback returned the wrong number of scores")
      for i, value in enumerate(result): output[i] = float(value)
      return 0
    except Exception as error:
      errors.append(error)
      return 1

  q.draw, q.evaluate = generate, evaluate
  lib = _analysis_library()
  request = _Request()
  method = C.c_int()
  _check(lib.bt_method_lookup(b"resample", C.byref(method)))
  _check(lib.bt_request_init(C.byref(request), C.sizeof(request), method))
  request.resampling = C.pointer(q)
  context, result = C.c_void_p(), C.c_void_p()
  callback = _log_callback(logger)
  try:
    if logger is not None: _check(lib.bt_context_create_with_logger(None, callback, None, C.byref(context)))
    status = lib.bt_run(context, C.byref(request), C.byref(result))
    if errors: raise errors[0]
    _check(status)
    fit = C.cast(lib.bt_result_data(result, method), C.POINTER(_Resampling)).contents
    data = _scalars(fit)
    data["names"] = names
    for name in ("observed", "mean", "standard_deviation", "p_values", "extreme"):
      data[name] = list(getattr(fit, name)[:n])
    data["samples"] = [list(fit.samples[i*n:(i+1)*n]) for i in range(fit.simulations)] if fit.samples else None
    return data
  finally:
    lib.bt_result_free(result)
    lib.bt_context_free(context)


def adjust_p_values(values, method="bh"):
  """Explicit family correction: bonferroni, holm, bh or by. Input is unchanged."""
  values = list(values)
  adjusted = (C.c_double * len(values))()
  _check(_analysis_library().bt_adjust_p_values(_array(values), len(values),
    ("bonferroni", "holm", "bh", "by").index(method), adjusted))
  return list(adjusted)


def homoplasy_profile(tree, traits):
  """Stream binary trait mappings into paired parsimony event counts and root P(1).

  Ambiguous root assignments contribute 0.5; caller chooses which loci define
  the empirical background. The returned profile can drive either treeWAS or
  Goldfinder simulations without retaining a genome-wide matrix.
  """
  counts, roots = [], []
  for values in traits:
    reconstruction = tree.analyse("parsimony", values, states=[0, 1])
    root = next(node for node in reconstruction["nodes"] if node["parent_id"] is None)
    counts.append(round(reconstruction["score"]))
    roots.append(sum(root["optimal_states"]) / len(root["optimal_states"]))
  if not counts: raise ValueError("Supply at least one trait for an empirical homoplasy profile")
  return {"event_counts": counts, "root_probabilities": roots}


def extrapolate_result(result, *, tails, centres=None, **options):
  """Return optional fitted probabilities beside an unchanged resampling result.

  Degenerate or undersampled tails retain their empirical probability and an
  explicit failure message. Fitting each directional tail is necessary for a
  two-sided test; it must not be replaced by an absolute score about zero.
  """
  if result["samples"] is None: raise ValueError("Retain samples to fit a Pareto tail")
  count = result["count"]
  if isinstance(tails, str): tails = [tails] * count
  if centres is None: centres = [0.] * count
  if len(tails) != count or len(centres) != count: raise ValueError("Supply one tail and centre per score")
  fits, probabilities = [], []
  for column in range(count):
    samples = [row[column] for row in result["samples"]]
    observed = result["observed"][column]
    directions = ("upper", "lower") if tails[column] == "two-sided" else (tails[column],)
    estimates = []
    records = []
    for direction in directions:
      try:
        fitted = analyse("pareto-tail", samples, observed=observed, tail=direction,
                         centre=centres[column], **options)
        estimates.append(fitted["p_value"])
        records.append(fitted)
      except ValueError as error:
        # This is a recorded fallback, never an unlabelled replacement estimate.
        if direction == "upper": extreme = sum(x >= observed for x in samples)
        elif direction == "lower": extreme = sum(x <= observed for x in samples)
        else: extreme = sum(abs(x-centres[column]) >= abs(observed-centres[column]) for x in samples)
        empirical = (extreme + 1) / (len(samples) + 1)
        estimates.append(empirical)
        records.append({"p_value": empirical, "fallback": str(error)})
    probabilities.append(min(1., 2*min(estimates)) if len(directions) == 2 else estimates[0])
    fits.append(records)
  return {"p_values": probabilities, "tails": fits}


def association_test(tree, first, second, methods, *, null, simulations, seed=0,
                     generator_options=None, score_options=None, tails=None,
                     keep_samples=False, pareto=None):
  """Explicit calibration recipe for one pair and one or several scores.

  null='scoary' permutes the phenotype; 'permutation' permutes the second trait;
  'treewas' simulates the second trait from an
  explicit homoplasy profile; 'goldfinder' simulates two independent profile
  draws; 'phyc' redistributes observed genotype gains. 'binary-ctmc' and
  'brownian-threshold' allow alternative calibrations. 'simphyni' fits both
  traits and takes the maximum of their two anchored, two-sided tests.
  These choices define different null hypotheses: see docs/association.md.
  """
  from contextlib import ExitStack
  methods = (methods,) if isinstance(methods, str) else tuple(methods)
  if not methods or set(methods) - _pair_methods: raise ValueError("Choose pair-score methods")
  generator_options = dict(generator_options or {})
  score_options = dict(score_options or {})
  if score_options.get("ancestral") or score_options.get("genotype_events"):
    raise ValueError("Recipes take tip mappings; use scorer and resample directly for supplied histories")
  if null == "simphyni":
    if methods != ("simphyni",): raise ValueError("The SimPhyNI recipe calibrates its weighted odds score")
    if tails is not None and tails != "two-sided": raise ValueError("SimPhyNI uses two directional, two-sided tests")
    return _simphyni_test(tree, first, second, simulations, seed, keep_samples, pareto,
                         generator_options, score_options)
  if null not in {"permutation", "scoary", "treewas", "goldfinder", "phyc", "binary-ctmc", "brownian-threshold"}:
    raise ValueError("Unknown association null recipe")
  if null == "phyc" and methods != ("phyc",): raise ValueError("PhyC draws edge gains, suitable only for its score")
  if tails is None:
    tails = ["absolute" if name in {"evolink", "simphyni", "goldfinder"} else "upper" for name in methods]
  with ExitStack() as stack:
    scorer = stack.enter_context(tree.scorer(methods, **score_options))
    details = scorer.details(first, second)
    observed = {name: value["score"] for name, value in details.items()}
    if "scoary" in methods and not score_options.get("scoary_direction"):
      # Scoary calibrates in the direction selected from the observed pair.
      # Select it once, rather than choosing again for each randomisation.
      score_options["scoary_direction"] = 1 if details["scoary"]["signed_score"] >= 0 else -1
      scorer = stack.enter_context(tree.scorer(methods, **score_options))
    if null == "phyc":
      generator_options.setdefault("event_counts", [details["phyc"]["pairs"]])
      if "edge_mask" in score_options: generator_options.setdefault("edge_mask", score_options["edge_mask"])
      event_scorer = stack.enter_context(tree.scorer(methods, genotype_events=True, **score_options))
      generator = stack.enter_context(tree.generator(second, "phyc", **generator_options))
      draw, evaluate = generator.draw, lambda events: event_scorer(first, events)
    elif null == "scoary":
      generator = stack.enter_context(tree.generator(first, "permutation", **generator_options))
      draw, evaluate = generator.draw, lambda values: scorer(values, second)
    elif null == "goldfinder":
      # Independent streams within a replicate use disjoint replicate indices.
      if simulations > _size(-1).value // 2: raise ValueError("Too many paired simulations")
      generator = stack.enter_context(tree.generator(first, "branch-events", **generator_options))
      other = stack.enter_context(tree.generator(second, "branch-events", **generator_options))
      history_scorer = stack.enter_context(tree.scorer(methods, ancestral=True, **score_options))
      draw = lambda s, r: (generator.draw(s, 2*r, ancestral=True), other.draw(s, 2*r+1, ancestral=True))
      evaluate = lambda pair: history_scorer(*pair)
    else:
      kind = "branch-events" if null == "treewas" else null
      generator = stack.enter_context(tree.generator(second, kind, **generator_options))
      draw, evaluate = generator.draw, lambda values: scorer(first, values)
    result = resample(observed, draw, evaluate, simulations=simulations, seed=seed, tails=tails,
                      keep_samples=keep_samples or pareto is not None, logger=tree._logger)
    result.update(null=null, scores=details)
    if pareto is not None: result["pareto"] = extrapolate_result(result, tails=tails, **pareto)
    return result


def _simphyni_test(tree, first, second, simulations, seed, keep_samples, pareto, generator_options, score_options):
  from contextlib import ExitStack
  cap = C.c_double()
  _check(_analysis_library().bt_branch_outlier_cap(tree._pointer, C.byref(cap)))
  branch_cap = generator_options.pop("branch_cap", score_options.get("branch_cap", cap.value))
  if generator_options: raise TypeError("The SimPhyNI recipe accepts branch_cap as its generator option")
  if "branch_cap" in score_options and score_options["branch_cap"] != branch_cap:
    raise ValueError("Use the same branch cap for weights and simulations")
  score_options["branch_cap"] = branch_cap
  models = [tree.analyse("simphyni-fit", values, branch_cap=branch_cap) for values in (first, second)]
  with ExitStack() as stack:
    scorer = stack.enter_context(tree.scorer("simphyni", **score_options))
    observed = scorer(first, second)
    results = []
    for direction, (anchor, values, model) in enumerate(((first, second, models[1]), (second, first, models[0]))):
      generator = stack.enter_context(tree.generator(values, "binary-ctmc", model=model, branch_cap=branch_cap))
      # Same user seed, disjoint streams for the two anchored nulls.
      if simulations > _size(-1).value // 2: raise ValueError("Too many paired simulations")
      result = resample(observed, lambda s, r: generator.draw(s, 2*r+direction),
                        lambda sample: scorer(anchor, sample), simulations=simulations, seed=seed,
                        tails="two-sided", keep_samples=keep_samples or pareto is not None, logger=tree._logger)
      if pareto is not None: result["pareto"] = extrapolate_result(result, tails="two-sided", **pareto)
      results.append(result)
    output = {"null": "simphyni", "score": observed["simphyni"], "branch_cap": branch_cap,
              "models": models, "directions": results, "p_value": max(r["p_values"][0] for r in results)}
    if pareto is not None: output["pareto_p_value"] = max(r["pareto"]["p_values"][0] for r in results)
    return output


def scoary_binomial(score):
  """Best/worst fair-binomial support probabilities, separate from the score."""
  record = _PairScore()
  for name in ("pairs", "supporting_minimum", "supporting_maximum"):
    setattr(record, name, _unsigned(score[name], _size(-1).value, name))
  best, worst = C.c_double(), C.c_double()
  _check(_analysis_library().bt_scoary_binomial(C.byref(record), C.byref(best), C.byref(worst)))
  return {"best": best.value, "worst": worst.value}


def simphyni_shrinkage(effects, standard_errors, **options):
  """Normal-mixture shrinkage with SimPhyNI's sqrt(2) grid and null prior 10.

  Supply effects and positive errors across features. No automatic filtering,
  replacement of zero errors, or random subsampling is performed. All features
  contribute to the fit. Other score families can use this helper unchanged.
  """
  effects, errors = list(effects), list(standard_errors)
  if not effects or len(effects) != len(errors) or any(not math.isfinite(x) for x in effects):
    raise ValueError("Supply equally sized finite effects and standard errors")
  if any(not math.isfinite(s) or s <= 0 for s in errors): raise ValueError("Standard errors must be positive and finite")
  lo = max(min(errors) / 10, 1e-3)
  hi = 2 * math.sqrt(max(max((b-s)*(b+s) for b, s in zip(map(abs, effects), errors)), lo*lo))
  if not math.isfinite(hi): raise ValueError("Rescale effects and standard errors before shrinkage")
  k = math.ceil(math.log(hi / lo) / math.log(math.sqrt(2))) + 1
  options.setdefault("scales", [0.] + [lo * math.sqrt(2)**j for j in range(k)])
  options.setdefault("null_weight", 10.)
  return analyse("shrinkage", effects, predictors=errors, **options)
