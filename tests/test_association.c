/* SPDX-License-Identifier: MIT */
/* Exact small cases exercise the public primitives without an external runtime. */
#include "obuina.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static void close_to(double actual, double expected)
{
  assert(isfinite(actual) && fabs(actual - expected) <= 1e-10 * (1 + fabs(expected)));
}

static void set_tip_values(const crpx_tree *tree, const double *tips, double *out)
{
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i) {
    const char *label = crpx_tree_label(tree, (crpx_node_id)i);
    out[i] = label && *label >= 'A' && *label <= 'D' ? tips[*label - 'A'] : 0;
  }
}

typedef struct { size_t draws, evaluations, current; bool fail; } callback_state;
static crpx_status draw(void *data, uint64_t seed, size_t replicate)
{
  callback_state *state = data;
  assert(seed == 19 && replicate == state->draws++);
  state->current = replicate;
  return state->fail ? CRPX_ERROR_IO : CRPX_OK;
}
static crpx_status scores(void *data, double *values, size_t n)
{
  callback_state *state = data;
  assert(n == 4 && state->evaluations++ == state->current);
  for (size_t i = 0; i < n; ++i) values[i] = (double)state->current;
  return CRPX_OK;
}

static void resampling(void)
{
  double observed[4] = {2, 2, 2, 2};
  bt_tail tails[4] = {BT_TAIL_UPPER, BT_TAIL_LOWER, BT_TAIL_ABSOLUTE, BT_TAIL_TWO_SIDED};
  callback_state state = {0};
  bt_resampling_request q = { .observed = observed, .tails = tails, .count = 4,
    .simulations = 5, .seed = 19, .keep_samples = true, .draw = draw, .evaluate = scores, .user_data = &state };
  bt_resampling_result *r = NULL;
  assert(bt_resample(&q, &r) == CRPX_OK);
  assert(state.draws == 5 && state.evaluations == 5);
  for (size_t i = 0; i < 4; ++i) {
    close_to(r->mean[i], 2); close_to(r->standard_deviation[i], sqrt(2.5));
    close_to(r->p_values[i], i == 3 ? 1 : 2.0 / 3);
    assert(r->extreme[i] == 3 && r->samples[4 * 4 + i] == 4);
  }
  bt_resampling_free(r);
  state = (callback_state){ .fail = true };
  assert(bt_resample(&q, &r) == CRPX_ERROR_IO && !r && state.evaluations == 0);
  q.simulations = 0;
  assert(bt_resample(&q, &r) == CRPX_ERROR_INVALID_ARGUMENT && !r);
  double p[] = {.01, .04, .03, .002}, adjusted[4];
  assert(bt_adjust_p_values(p, 4, BT_ADJUST_BH, adjusted) == CRPX_OK);
  close_to(adjusted[0], .02); close_to(adjusted[1], .04); close_to(adjusted[2], .04); close_to(adjusted[3], .008);
  assert(bt_adjust_p_values(p, 4, BT_ADJUST_HOLM, p) == CRPX_OK);
  close_to(p[0], .03); close_to(p[1], .06); close_to(p[2], .06); close_to(p[3], .008);
}

int main(void)
{
  resampling();
  crpx_tree *tree = NULL;
  assert(crpx_tree_from_newick("((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL) == CRPX_OK);
  size_t n = crpx_tree_node_count(tree), *states = calloc(n, sizeof(*states));
  double *x = calloc(n, sizeof(double)), *y = calloc(n, sizeof(double)), *w = calloc(n, sizeof(double));
  assert(states && x && y && w && n == 7);
  const double tips[] = {0, 1, 0, 1};
  set_tip_values(tree, tips, x); set_tip_values(tree, tips, y);
  assert(bt_phylogenetic_weights(tree, INFINITY, w) == CRPX_OK);
  for (size_t i = 0; i < n; ++i) if (crpx_tree_first_child(tree, (crpx_node_id)i) == CRPX_NODE_NONE) close_to(w[i], 1);
  bt_association_options o = bt_association_options_default();
  bt_pair_score score;
  assert(bt_association_score(tree, x, y, BT_METHOD_SCOARY, &o, &score) == CRPX_OK);
  assert(score.pairs == 2 && score.supporting_minimum == 2 && score.supporting_maximum == 2);
  close_to(score.score, 1);
  double best, worst;
  assert(bt_scoary_binomial(&score, &best, &worst) == CRPX_OK); close_to(best, .5); close_to(worst, .5);
  assert(bt_association_score(tree, x, y, BT_METHOD_SIMPHYNI, &o, &score) == CRPX_OK);
  close_to(score.score, 2 * log(3));
  for (size_t i = 0; i < n; ++i) states[i] = (size_t)x[i];
  double raw;
  assert(bt_signal_dispersion(tree, states, &raw) == CRPX_OK);
  bt_signal_result *d = NULL;
  assert(bt_signal_d(tree, states, 80, 1, false, &d) == CRPX_OK);
  close_to(d->observed, raw);
  double normalised;
  assert(bt_signal_normalise(raw, d->mean_brownian, d->mean_random, &normalised) == CRPX_OK);
  close_to(normalised, d->d); bt_signal_free(d);

  /* Explicit histories make branch scores testable without assumptions about
   * how ties in an ancestral reconstruction are resolved. */
  o.ancestral = true;
  assert(bt_association_score(tree, x, y, BT_METHOD_TREEWAS_SIMULTANEOUS, &o, &score) == CRPX_OK);
  close_to(score.score, 2);
  assert(bt_association_score(tree, x, y, BT_METHOD_TREEWAS_SUBSEQUENT, &o, &score) == CRPX_OK);
  close_to(score.score, (4 + 2.0/3) / 6);
  assert(bt_association_score(tree, x, y, BT_METHOD_PHYC, &o, &score) == CRPX_OK);
  close_to(score.score, 2); assert(score.pairs == 2);
  double cap; assert(bt_branch_outlier_cap(tree, &cap) == CRPX_OK); close_to(cap, 1);

  bt_null_options options = bt_null_options_default(BT_NULL_BRANCH_EVENTS);
  size_t events = 2; options.event_counts = &events; options.event_count = 1;
  bt_null_generator *generator = NULL;
  assert(bt_null_create(tree, x, &options, &generator) == CRPX_OK);
  double sample[7], repeat[7];
  for (size_t rep = 0; rep < 50; ++rep) {
    assert(bt_null_draw(generator, 42, rep, sample, n) == CRPX_OK);
    assert(bt_null_draw(generator, 42, rep, repeat, n) == CRPX_OK);
    assert(!memcmp(sample, repeat, sizeof(sample)));
    size_t changes = 0;
    for (size_t i = 0; i < n; ++i) {
      crpx_node_id parent = crpx_tree_parent(tree, (crpx_node_id)i);
      if (parent != CRPX_NODE_NONE) changes += sample[i] != sample[parent];
    }
    assert(changes == events);
  }
  bt_null_free(generator);
  options = bt_null_options_default(BT_NULL_BINARY_CTMC);
  options.binary.gain = options.binary.loss = 0; options.binary.root_probability = 1;
  assert(bt_null_create(tree, x, &options, &generator) == CRPX_OK);
  assert(bt_null_draw(generator, 0, 0, sample, n) == CRPX_OK);
  for (size_t i = 0; i < n; ++i) assert(sample[i] == 1);
  bt_null_free(generator);
  free(x); free(y); free(w); free(states); crpx_tree_free(tree);

  /* With independent unit-rate binary chains, sum the four possible roots
   * analytically. Each two-tip probability is (1 +/- exp(-4))/4. */
  assert(crpx_tree_from_newick("(A:1,B:1);", &tree, NULL) == CRPX_OK);
  double first[3], second[3], rates[8] = {1,1,1,1,1,1,1,1}, roots[4] = {.25,.25,.25,.25}, ll;
  set_tip_values(tree, (double[]){0,1}, first); set_tip_values(tree, (double[]){1,1}, second);
  assert(bt_pagel_log_likelihood(tree, first, second, rates, roots, &ll) == CRPX_OK);
  close_to(ll, log((1 - exp(-8)) / 16));
  crpx_tree_free(tree);
  return 0;
}
