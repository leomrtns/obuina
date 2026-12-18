# SPDX-License-Identifier: MIT
"""Independent enumeration, public workflows and callback failure contracts."""
import itertools
import math
import os
from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor

os.environ['OBUINA_LIBRARY'] = str(Path(sys.argv[1]).resolve())
sys.path.insert(0, str(Path(sys.argv[2]) / 'python'))
from obuina import Tree, analyse, resample, adjust_p_values, homoplasy_profile, scoary_binomial, simphyni_shrinkage


def close(actual, expected, tolerance=1e-10):
  assert math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance), (actual, expected)


def rejects(operation, error=ValueError):
  try: operation()
  except error: return
  raise AssertionError('Expected a recoverable exception')


def enumerated_pairs(nodes, first, second):
  # List every eligible tip path, then every edge-disjoint path subset. This
  # deliberately avoids the dynamic programme used by the implementation.
  tips = [n for n in nodes if n['is_tip']]
  ancestors = {}
  for node in tips:
    path = set()
    i = node['node_id']
    while nodes[i]['parent_id'] is not None:
      path.add(i)
      i = nodes[i]['parent_id']
    ancestors[node['label']] = path
  paths = []
  for a, b in itertools.combinations(first, 2):
    if first[a] != first[b] and second[a] != second[b]:
      paths.append((ancestors[a] ^ ancestors[b], int(first[a] == second[a])))
  maximum, supports = 0, {0}
  for mask in range(1 << len(paths)):
    used, count, support = set(), 0, 0
    for i, (edges, positive) in enumerate(paths):
      if not mask >> i & 1: continue
      if used & edges: break
      used |= edges
      count += 1
      support += positive
    else:
      if count > maximum: maximum, supports = count, {support}
      elif count == maximum: supports.add(support)
  return maximum, min(supports), max(supports)


with Tree('((A:1,B:2):3,(C:4,D:5):6);') as tree:
  names = 'ABCD'
  binary = [dict(zip(names, values)) for values in itertools.product((0, 1), repeat=4)]
  with tree.scorer('scoary') as scorer:
    for first, second in itertools.product(binary, repeat=2):
      fit = scorer.details(first, second)['scoary']
      expected = enumerated_pairs(tree.nodes, first, second)
      assert (fit['pairs'], fit['supporting_minimum'], fit['supporting_maximum']) == expected
      maximum, low, high = expected
      close(fit['score'], max(high, maximum-low)/maximum if maximum else 0)
      probabilities = scoary_binomial(fit)
      def binomial(k):
        return min(1., 2*sum(math.comb(maximum, i) for i in range(min(k, maximum-k)+1))/2**maximum)
      close(probabilities['best'], min(binomial(low), binomial(high)))
      close(probabilities['worst'], max(binomial(low), binomial(high)))
  first = dict(zip(names, (0, 1, 0, 1)))
  second = dict(zip(names, (0, 0, 1, 1)))
  # GSC weights: the AB clade has mass 6, CD has mass 15. Its incoming
  # edge is split proportionally to terminal lengths; total mass becomes 4.
  weights = dict(A=8/21, B=16/21, C=80/63, D=100/63)
  fit = tree.analyse('simphyni', first, predictors=[second])
  close(fit['score'], math.log((1+weights['A'])*(1+weights['D'])/((1+weights['B'])*(1+weights['C']))))
  # Each phenotype subset has two tips spanning the root. Faith PD is the
  # sum of its pruned branches, including shared edges only once.
  evo = tree.analyse('evolink', first, predictors=[second])
  plus = ((5+6)-(2+3))/(2+3+5+6)
  minus = ((4+6)-(1+3))/(1+3+4+6)
  close(evo['score'], (plus-minus)/2)
  close(evo['prevalence'], (plus+minus)/2)

  profile = homoplasy_profile(tree, [first, second])
  assert profile['event_counts'] == [2, 1]
  for null, methods, options in (
      ('scoary', ['scoary'], {}),
      ('permutation', ['scoary', 'treewas-simultaneous', 'treewas-subsequent'], {}),
      ('treewas', ['treewas-simultaneous', 'treewas-subsequent'], profile),
      ('goldfinder', ['goldfinder'], profile), ('phyc', ['phyc'], {}),
      ('brownian-threshold', ['evolink'], {})):
    fit = tree.test_association(first, second, methods, null=null, simulations=31, seed=7,
                               keep_samples=True, generator_options=options)
    assert len(fit['samples']) == 31 and len(fit['samples'][0]) == len(methods)
    for observed, extreme, p in zip(fit['observed'], fit['extreme'], fit['p_values']):
      close(p, (extreme+1)/32)
    repeats = tree.test_association(first, second, methods, null=null, simulations=31, seed=7,
                                   keep_samples=True, generator_options=options)
    assert repeats['samples'] == fit['samples']
  fitted = tree.test_association(first, second, 'simphyni', null='simphyni', simulations=31)
  assert fitted['p_value'] == max(r['p_values'][0] for r in fitted['directions'])
  assert len(fitted['models']) == 2 and fitted['branch_cap'] > 0

  with tree.generator(first, 'permutation') as generator:
    for i in range(100): assert sorted(generator.draw(0, i).values()) == [0, 0, 1, 1]
    fixed = generator.draw(0, 98)
    assert fixed == generator.draw(0, 98)
    rejects(lambda: generator.draw(-1, 1))
  rejects(lambda: generator.draw(1, 1))
  missing = dict(first, A=None)
  with tree.generator(missing, 'permutation', allow_missing=True) as generator:
    sample = generator.draw(0, 0)
    assert math.isnan(sample['A']) and sum(sample[name] for name in 'BCD') == 2
  rejects(lambda: tree.scorer('phyc', edge_mask=[1]))
  rejects(lambda: tree.analyse('pagel-binary', dict.fromkeys(names, 1), predictors=[second]))
  with tree.scorer('simphyni') as scorer:
    rejects(lambda: scorer(first, dict(second, D=3)))

# Continuous dispersion composes with the existing generator and driver. On
# this equal-edge tree the two child means and root have a closed-form score;
# enumerate every placement independently before testing sampled replicates.
with Tree('((A:1,B:1):1,(C:1,D:1):1);') as tree:
  values = dict(zip('ABCD', (-2., .5, 3., 7.)))
  def expected_squared(sample):
    a, b, c, d = (sample[name] for name in 'ABCD')
    return (a-b)**2/2 + (c-d)**2/2 + (a+b-c-d)**2/8

  for placement in itertools.permutations(values.values()):
    sample = dict(zip('ABCD', placement))
    close(tree.analyse('signal-squared', sample), expected_squared(sample))

  def scores(sample):
    return {'dispersion': tree.analyse('signal-squared', sample),
            'negative_dispersion': -tree.analyse('signal-squared', sample)}

  with tree.generator(values, 'permutation') as generator:
    result = resample(scores(values), generator.draw, scores, simulations=47, seed=29,
                      tails=['lower', 'upper'], keep_samples=True)
    expected = []
    for i in range(47):
      sample = generator.draw(29, i)
      assert sorted(sample.values()) == sorted(values.values())
      expected.append(expected_squared(sample))
    for row, value in zip(result['samples'], expected):
      close(row[0], value)
      close(row[1], -value)
    # Opposite signs and tails describe the same event, even for perfectly
    # dependent scores. The driver estimates marginal probabilities separately.
    assert result['p_values'][0] == result['p_values'][1]
    count = sum(value <= expected_squared(values) for value in expected)
    close(result['p_values'][0], (count+1)/48)
  close(tree.analyse('signal-squared', dict.fromkeys('ABCD', 9.)), 0)
  rejects(lambda: tree.analyse('signal-squared', dict(values, A=None), allow_missing=True))

# Every callback invocation is visible, including the order within a replicate.
events = []
def draw(seed, i):
  events.append(('draw', i))
  assert seed == 13
  return i + 8

def score(sample):
  events.append(('score', sample-8))
  return {'a': sample, 'b': sample}

result = resample({'a': 9, 'b': 9}, draw, score, simulations=5, seed=13,
                  tails=['two-sided', 'absolute'], keep_samples=True)
assert events == [(kind, i) for i in range(5) for kind in ('draw', 'score')]
close(result['p_values'][0], 1)
close(result['p_values'][1], 5/6)
rejects(lambda: resample(1, lambda s, i: 0, lambda _: math.nan, simulations=2))
rejects(lambda: resample(1, lambda s, i: 0, lambda _: 0, simulations=0))
rejects(lambda: resample([1, 2], lambda s, i: 0, lambda _: [1], simulations=2))
rejects(lambda: resample(1, lambda s, i: 1/0, float, simulations=2), ZeroDivisionError)
rejects(lambda: resample(1, lambda s, i: 0, lambda _: 1/0, simulations=2), ZeroDivisionError)
close(adjust_p_values([.01, .04, .03, .002], 'bh')[0], .02)
close(adjust_p_values([.01, .04, .03, .002], 'by')[0], .02*(1+.5+1/3+.25))

# A prior with only a point mass has an exact posterior. A symmetric dataset
# tests the sign convention and optional point-mass penalty across methods.
fit = analyse('shrinkage', [-3., 0., 3.], predictors=[1., 1., 1.], scales=[0.])
assert fit['mean'] == [0., 0., 0.] and fit['local_false_sign_rate'] == [1., 1., 1.]
fit = simphyni_shrinkage([-3., -1., 0., 1., 3.], [1.] * 5)
close(fit['mean'][0], -fit['mean'][-1])
assert fit['mean'][2] == 0 and len(fit['scales']) > 2
rejects(lambda: analyse('shrinkage', [1.], predictors=[0.]))

# Shared trees with independent scratch/generator state must reproduce serial
# calls. This runs alongside the existing reentrant logger tests.
with Tree('((A:1,B:2):3,(C:4,D:5):6);') as tree:
  def worker(_):
    return tree.test_association(first, second, ['scoary', 'treewas-subsequent'],
      null='permutation', simulations=20, seed=1, keep_samples=True)['samples']
  expected = worker(0)
  with ThreadPoolExecutor(max_workers=4) as pool:
    assert all(x == expected for x in pool.map(worker, range(8)))
print('Association enumeration, recipes, callbacks and shared-tree concurrency passed')

# At lambda=0 the penalty is diagonal. Check the stationary conditions of the
# fitted objective independently, rather than only comparing two API routes.
with Tree('(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);') as tree:
  response = dict(zip('ABCDEFGH', (0, 1, 0, 1, 1, 0, 1, 0)))
  covariate = dict(zip('ABCDEFGH', (-3, -1, 0, 2, -2, 1, 3, 4)))
  fit = tree.analyse('phylo-logistic', response, predictors=[covariate], lambda_=0., random_variance=.5)
  residuals = []
  for node in tree.nodes:
    if not node['is_tip']: continue
    i, name = node['node_id'], node['label']
    eta = fit['coefficients'][0] + fit['coefficients'][1]*covariate[name] + fit['latent'][i]
    close(fit['probabilities'][i], 1/(1+math.exp(-eta)))
    residual = response[name] - fit['probabilities'][i]
    close(residual, fit['latent'][i]/1.5, 1e-6)
    residuals.append((residual, covariate[name]))
  close(sum(r for r, _ in residuals), 0, 1e-6)
  close(sum(r*x for r, x in residuals), 0, 1e-6)
