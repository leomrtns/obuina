# SPDX-License-Identifier: MIT
"""Exercise every advertised method through the Python binding to the common ABI."""
import math
import logging
import os
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier, local

os.environ["OBUINA_LIBRARY"] = str(Path(sys.argv[1]).resolve())
sys.path.insert(0, str(Path(sys.argv[2]) / "python"))

from obuina import Tree, analyse, methods

# Reading prepares a root before any node arrays or analysis snapshots exist.
root_messages = []
with Tree('[&U](A:1,B:2,C:3);', logger=lambda level, text: root_messages.append((level, text))) as rooted:
  assert rooted.newick.startswith('[&R]')
  assert len(rooted.nodes) == 5
  assert math.isfinite(rooted.analyse('signal-squared', dict(A=1., B=2., C=4.)))
  assert len(root_messages) == 1 and root_messages[0][0] == logging.WARNING
  assert 'minimum root-to-tip variance' in root_messages[0][1]
with Tree('[&R](A:1,B:2,C:3);', logger=lambda *args: root_messages.append(args)) as rooted:
  assert len(rooted.nodes) == 4 and len(root_messages) == 1

names = "ABCDEFGH"
values = dict(zip(names, (1., 4., 2., 3., 4., 7., 3., 6.)))
states = {name: int(name >= "E") for name in names}
x = dict(zip(names, (2., 4., 0., 6., 5., 3., 2., 7.)))
vectors = {name: (value, value ** 2) for name, value in values.items()}
likelihoods = {name: (1. - state, float(state)) for name, state in states.items()}
tested = set()


def run(owner, name, *args, **kwargs):
  tested.add(name)
  return owner(name, *args, **kwargs)


with Tree("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);") as tree:
  assert run(tree.analyse, "inspect")["tips"] == 8
  for method in ("midpoint", "extend-tips"):
    result = run(tree.analyse, method)
    fitted_tree = result[0] if method == "extend-tips" else result
    with fitted_tree:
      assert {n["label"] for n in fitted_tree.nodes if n["is_tip"]} == set(names)
  bm = run(tree.analyse, "brownian", values)
  assert math.isclose(bm["sigma2"], tree.brownian(values)["sigma2"])
  assert len(run(tree.analyse, "brownian-batch", {"trait": values})) == 1
  morley = run(tree.analyse, "morley-bm", values)
  assert morley["sigma2"] < morley["likelihood_sigma2"]
  assert math.isclose(morley["log_likelihood"], bm["log_likelihood"])
  for method, kwargs in (("ou", {"alpha": .4}), ("early-burst", {"decay": .2}),
                         ("ehd", {"alpha": .4, "decay": .2}),
                         ("regime-ou", {"alpha": .4, "edge_rate": [1.] * len(tree.nodes)})):
    fit = run(tree.analyse, method, values, **kwargs)
    assert math.isfinite(fit["log_likelihood"]) and len(fit["nodes"]) == len(tree.nodes)
  gls = run(tree.analyse, "pgls", values, predictors=[x])
  lam = run(tree.analyse, "pgls-lambda", values, predictors=[x], lambda_=1.)
  assert gls["coefficients"] == lam["coefficients"] and lam["lambda"] == 1.
  assert len(run(tree.analyse, "pic", values)) == 7
  discrete = run(tree.analyse, "discrete", states, states=[0, 1])
  uncertain = run(tree.analyse, "discrete-likelihoods", likelihoods, states=[0, 1])
  assert math.isclose(discrete["log_likelihood"], uncertain["log_likelihood"])
  assert run(tree.analyse, "parsimony", states, states=[0, 1])["score"] == 1
  alternating = {name: int(i % 2) for i, name in enumerate(names)}
  for method in ("scoary", "treewas-simultaneous", "treewas-subsequent", "phyc", "evolink", "goldfinder", "simphyni"):
    assert math.isfinite(run(tree.analyse, method, states, predictors=[alternating])["score"])
  assert math.isfinite(run(tree.analyse, "pgls-association", values, predictors=[x])["score"])
  assert math.isfinite(run(tree.analyse, "phylo-logistic", alternating, predictors=[x])["score"])
  assert run(tree.analyse, "pagel-binary", states, predictors=[alternating])["score"] >= 0
  for method in ("binary-fit", "simphyni-fit"):
    assert run(tree.analyse, method, states)["gain"] > 0
  signal = run(tree.analyse, "signal-d", states, seed=0, simulations=1000, keep_samples=True)
  assert run(tree.analyse, "signal-dispersion", states) == signal["observed"]
  assert run(tree.analyse, "signal-squared", values) > 0
  assert run(analyse, "signal-scale", [signal["observed"], signal["mean_brownian"], signal["mean_random"]]) == signal["d"]
  assert math.isfinite(signal["d"]) and len(signal["random_scores"]) == 1000
  shifts = run(tree.analyse, "shiva", values, alpha=.4, optimum_penalty=100., variance_penalty=100.)
  assert len(shifts["edge_variance"]) == len(tree.nodes)
  assert run(tree.analyse, "composition-pic", matrix=vectors, covariate=x)["count"] == 7
  compare = tree.compare(values, {"brownian": {}, "ou": {"alpha": .4}, "pgls-lambda": {"predictors": [x]}})
  assert len(compare) == 3 and all(item["tips"] == 8 for item in compare)
  incomplete = {key: value for key, value in x.items() if key != "A"}
  try:
    tree.compare(values, ("brownian", "pgls"), predictors=[incomplete], allow_missing=True)
  except ValueError:
    pass
  else:
    raise AssertionError("Comparison accepted different complete-case masks")

with run(analyse, "upgma", vectors) as tree:
  assert tree.analyse("inspect")["tips"] == len(names)
clr = run(analyse, "composition-transform", (2., 4., 8.))
assert len(clr) == 3 and abs(sum(clr)) < 1e-12
assert run(analyse, "composition-noise", (2., 4., 8.), predictors=(2., 4., 8.)) > 0
assert run(analyse, "resample", 3, draw=lambda seed, i: i, score=float, simulations=4)["p_values"] == [.4]
exponential = [-math.log1p(-(i+.5)/1000) for i in range(1000)]
tail = run(analyse, "pareto-tail", exponential, observed=12., fraction=.2)
assert tail["p_value"] < tail["empirical_p_value"]
assert run(analyse, "shrinkage", [0., 1., 4.], predictors=[1., 1., 1.])["mean"][0] == 0
assert tested == set(methods())

# Start with no analysis context and share the tree across concurrent callers.
# A thread-local sink makes a message sent to the wrong caller fail the test.
observed = local()
workers = 4
first_use = Barrier(workers)


def capture(level, message):
  if not hasattr(observed, 'messages'): observed.messages = []
  observed.messages.append((level, message))


with Tree("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);", logger=capture) as tree:
  def concurrent_fit(_):
    observed.messages = []
    first_use.wait(timeout=10)
    fit = tree.analyse("signal-d", states, seed=0, keep_samples=True)
    assert observed.messages == [(logging.INFO, "Phylogenetic D: no simulation count supplied, "
                                             "using 1000 replicates per null")]
    return fit

  with ThreadPoolExecutor(max_workers=workers) as executor:
    results = list(executor.map(concurrent_fit, range(workers)))
  assert all(result == signal for result in results)

observed.messages = []
try:
  analyse("composition-transform", (0., 1.), logger=capture)
except ValueError:
  assert len(observed.messages) == 1 and observed.messages[0][0] == logging.ERROR
else:
  raise AssertionError("A zero part was accepted by the log-ratio transform")
