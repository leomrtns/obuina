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
    "crpx_tree_from_newick": ([C.c_char_p, C.POINTER(C.c_void_p), C.POINTER(_size)], C.c_int),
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
    status = _library().crpx_tree_from_newick(newick.encode(), C.byref(self._pointer), C.byref(offset))
    if status:
      raise ValueError(f"Newick parse failed at byte {offset.value}")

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


class _Request(C.Structure):
  _fields_ = [
    ("size", _size), ("method", C.c_int),
    *((name, _doublep) for name in ("values", "predictors", "covariate", "tip_noise")),
    ("states", C.POINTER(_size)), ("names", C.POINTER(C.c_char_p)),
    *((name, _size) for name in ("value_count", "state_count", "predictor_count", "columns", "names_count", "alphabet")),
    *((name, C.c_double) for name in ("tolerance", "rate", "lambda_")),
    *((name, C.c_bool) for name in ("fit_rate", "ordered", "keep_samples")),
    ("simulations", _size), ("seed", C.c_uint64), ("gaussian", _GaussianOptions),
    ("shiva", _ShivaOptions), ("transform", C.c_int), ("reference", _size)]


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


def _array(values):
  return (C.c_double * len(values))(*values)


def _unsigned(value, upper, name):
  if not isinstance(value, int) or not 0 <= value <= upper:
    raise ValueError(f"{name} must be an integer between 0 and {upper}")
  return value


def _request(tree, method, values, predictors, matrix, metadata, states, allow_missing, options):
  lib = _analysis_library()
  predictors = tuple(predictors)
  if predictors and method not in {"pgls", "pgls-lambda", "composition-noise"}:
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
  elif method in {"composition-transform", "composition-noise"}:
    data = _array(list(values))
    request.values, request.value_count = data, len(data)
    if method == "composition-noise":
      weights = _array(list(predictors))
      request.predictors, request.predictor_count = weights, len(weights)
  else:
    if tree is None:
      raise ValueError(f"{method} requires a tree")
    tree._alive()
    if method == "signal-d":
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
      data = tree._continuous(sources, allow_missing)
      request.values, request.value_count = data, len(data)
      if method in {"pgls", "pgls-lambda"}:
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
  if method == "pgls-lambda" and "lambda_" in options:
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
           "composition-noise": C.c_double}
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
  if method == "pgls-lambda":
    data = _pgls_dict(fit.fit)
    data.update({"lambda": getattr(fit, "lambda"), "flags": fit.flags,
                 "t_scores": list(fit.t_scores[:fit.fit.parameters]),
                 "coefficient_p_values": list(fit.coefficient_p_values[:fit.fit.parameters])})
    return data
  if method == "composition-noise":
    return fit.value
  if method == "composition-transform":
    return list(fit.values[:fit.count])
  data = _scalars(fit)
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
