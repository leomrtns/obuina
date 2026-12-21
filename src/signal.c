/* SPDX-License-Identifier: MIT */
#include "signal_internal.h"
#include <curupixa/random_stream.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
  crpx_node_id node;
  long double value;
  uint64_t tie_break;
} tip_rank;

static int compare_tips(const void *first, const void *second)
{
  const tip_rank *a = first, *b = second;
  if (a->value != b->value) return a->value < b->value ? -1 : 1;
  /* Randomise exact ties that result from finite-precision branch sums. */
  if (a->tie_break != b->tie_break) return a->tie_break < b->tie_break ? -1 : 1;
  return (a->node > b->node) - (a->node < b->node);
}

/* curupixa provides the reproducible uniform stream. Use both normal draws from
 * each Box–Muller pair and store the spare in this call's workspace. */
static double normal_draw(crpx_rng_stream *rng, bool *has_spare, double *spare)
{
  if (*has_spare) {
    *has_spare = false;
    return *spare;
  }
  double radius = sqrt(-2 * log1p(-crpx_rng_stream_double(rng)));
  double angle = 6.2831853071795864769 * crpx_rng_stream_double(rng);
  *has_spare = true;
  *spare = radius * sin(angle);
  return radius * cos(angle);
}

/* The inverse of the sum of the child precisions is added to the incoming
 * edge variance. The normalised child precisions are the weights for this
 * parent's state. Compute them once because every null draw uses the same
 * topology and edge lengths. Scaling relative to the shortest effective child
 * edge avoids taking the reciprocal of a very small edge. */
static void prepare_weights(const crpx_tree *tree, size_t n, const crpx_node_id *postorder,
                            long double *length, long double *weight)
{
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id node = postorder[i], child = crpx_tree_first_child(tree, node);
    if (child == CRPX_NODE_NONE) continue;
    long double shortest = length[child];
    for (crpx_node_id c = crpx_tree_next_sibling(tree, child); c != CRPX_NODE_NONE;
         c = crpx_tree_next_sibling(tree, c))
      shortest = fminl(shortest, length[c]);
    long double total = 0;
    for (crpx_node_id c = child; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c))
      total += shortest / length[c];
    for (crpx_node_id c = child; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c))
      weight[c] = (shortest / length[c]) / total;
    length[node] += shortest / total;
  }
}

/* Both scores use the same upward weighted means. The continuous extension
 * sums squared changes; binary D retains absolute changes and its existing
 * arithmetic. A unary node has weight one and contributes zero. */
static long double score(const crpx_tree *tree, size_t n, const crpx_node_id *postorder,
                         const long double *weight, long double *values, bool squared)
{
  long double total = 0;
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id node = postorder[i], child = crpx_tree_first_child(tree, node);
    if (child == CRPX_NODE_NONE) continue;
    long double estimate = 0;
    for (crpx_node_id c = child; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c))
      estimate += weight[c] * values[c];
    values[node] = estimate;
    for (crpx_node_id c = child; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c)) {
      long double difference = values[c] - estimate;
      total += squared ? difference * difference : fabsl(difference);
    }
  }
  return total;
}

/* Shared preparation for the two standalone scores. Exactly one input array
 * is supplied by the wrappers below; no reference distribution is generated. */
static crpx_status dispersion(const crpx_tree *tree, const size_t *states,
                              const double *observations, double *out)
{
  if (!tree || (!states && !observations) || !out) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_POSITIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count(tree);
  if (!n || n > SIZE_MAX / sizeof(long double)) return CRPX_ERROR_OVERFLOW;
  long double *length = calloc(n, sizeof(*length)), *weight = calloc(n, sizeof(*weight));
  long double *values = calloc(n, sizeof(*values));
  crpx_tree_workspace *walk = NULL;
  if (!length || !weight || !values) { status = CRPX_ERROR_ALLOCATION; goto done; }
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &walk);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh(walk, tree);
  if (status != CRPX_OK) goto done;
  long double maximum = 0;
  for (size_t i = 0; i < n; ++i) {
    if ((crpx_node_id)i != crpx_tree_root(tree)) {
      double edge; (void)crpx_tree_branch_length(tree, (crpx_node_id)i, &edge);
      length[i] = edge; maximum = fmaxl(maximum, edge);
    }
    if (crpx_tree_first_child(tree, (crpx_node_id)i) == CRPX_NODE_NONE) {
      if (observations) {
        if (!isfinite(observations[i])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
        values[i] = observations[i];
      } else {
        if (states[i] > 1) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
        values[i] = states[i];
      }
    }
  }
  if (!(maximum > 0)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  for (size_t i = 0; i < n; ++i) {
    length[i] /= maximum;
    if ((crpx_node_id)i != crpx_tree_root(tree) && !(length[i] > 0)) {
      status = CRPX_ERROR_OVERFLOW; goto done;
    }
  }
  long double scale = 1;
  if (observations) {
    /* Translation leaves all edge differences unchanged. Centre before the
     * weighted sums so even huge constant traits give exactly zero. Scaling
     * bounds intermediate squares; restore squared measurement units below. */
    long double origin = 0, largest = 0;
    bool found = false;
    for (size_t i = 0; i < n; ++i) if (crpx_tree_first_child(tree, (crpx_node_id)i) == CRPX_NODE_NONE) {
      if (!found) { origin = values[i]; found = true; }
      values[i] -= origin;
      largest = fmaxl(largest, fabsl(values[i]));
    }
    if (!isfinite(largest)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    if (largest > 0) scale = largest;
    for (size_t i = 0; i < n; ++i) values[i] /= scale;
  }
  const crpx_node_id *post = crpx_tree_workspace_postorder(walk);
  prepare_weights(tree, n, post, length, weight);
  long double raw = score(tree, n, post, weight, values, observations != NULL);
  bool positive = raw > 0;
  if (observations) raw = (raw * scale) * scale;
  double result = (double)raw;
  if (!isfinite(result) || (positive && result == 0)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  *out = result;
done:
  crpx_tree_workspace_free(walk); free(length); free(weight); free(values);
  return status;
}

crpx_status bt_signal_dispersion(const crpx_tree *tree, const size_t *states, double *out)
{
  return dispersion(tree, states, NULL, out);
}

crpx_status bt_signal_squared(const crpx_tree *tree, const double *values, double *out)
{
  return dispersion(tree, NULL, values, out);
}

crpx_status bt_signal_normalise(double observed, double brownian, double random, double *out)
{
  if (!out || !isfinite(observed) || !isfinite(brownian) || !isfinite(random) ||
      observed < 0 || brownian < 0 || random < 0) return CRPX_ERROR_INVALID_ARGUMENT;
  double width = random - brownian;
  if (!isfinite(width) || fabs(width) <= 32 * DBL_EPSILON * fmax(random, brownian))
    return CRPX_ERROR_UNSUPPORTED;
  double result = (observed - brownian) / width;
  if (!isfinite(result)) return CRPX_ERROR_OVERFLOW;
  *out = result;
  return CRPX_OK;
}

/* Drawing without replacement from the counts is a uniform permutation of a
 * binary trait. This avoids shuffling a second copy of the data. */
static void random_tips(const crpx_node_id *tips, size_t count, size_t ones, crpx_rng_stream *rng,
                        long double *values)
{
  for (size_t tip = 0; tip < count; ++tip) {
    size_t left = count - tip;
    uint64_t draw = 0;
    if (ones && ones != left) (void)crpx_rng_stream_range(rng, left, &draw);
    bool one = draw < ones;
    values[tips[tip]] = one;
    ones -= one;
  }
}

/* Brownian innovations are independent on the original edges. Set the top
 * ranks to one to retain the observed number of positives without quantile
 * interpolation. A common change of variance scale does not affect ranks. */
static void brownian_tips(const crpx_tree *tree, size_t n, const crpx_node_id *preorder,
                          const crpx_node_id *tips, size_t count, size_t ones,
                          const long double *step, crpx_rng_stream *rng,
                          bool *has_spare, double *spare, tip_rank *ranks, long double *values)
{
  values[preorder[0]] = 0;
  for (size_t i = 1; i < n; ++i) {
    crpx_node_id node = preorder[i];
    values[node] = values[crpx_tree_parent(tree, node)] + step[node] * normal_draw(rng, has_spare, spare);
  }
  for (size_t tip = 0; tip < count; ++tip)
    ranks[tip] = (tip_rank){ tips[tip], values[tips[tip]], crpx_rng_stream_next(rng) };
  qsort(ranks, count, sizeof(*ranks), compare_tips);
  for (size_t tip = 0; tip < count; ++tip) values[ranks[tip].node] = tip >= count - ones;
}

void bt_signal_free(bt_signal_result *result)
{
  if (!result) return;
  free(result->random_scores);
  free(result->brownian_scores);
  free(result);
}

crpx_status bt_signal_d_run(const crpx_tree *tree, const size_t *states, size_t simulations,
                           uint64_t seed, bool keep_samples, bool *used_fallback, bt_signal_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!tree || !states) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_POSITIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count(tree), count = crpx_tree_leaf_count(tree);
  if (count < 2) return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof(long double) || count > SIZE_MAX / sizeof(tip_rank) ||
      (keep_samples && simulations > SIZE_MAX / sizeof(double)))
    return CRPX_ERROR_OVERFLOW;

  crpx_tree_workspace *workspace = NULL;
  bt_signal_result *result = NULL;
  long double *length = NULL, *step = NULL, *weight = NULL, *values = NULL;
  crpx_node_id *tips = NULL;
  tip_rank *ranks = NULL;
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace);
  if (status != CRPX_OK) goto done;
  status = crpx_tree_workspace_refresh(workspace, tree);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *postorder = crpx_tree_workspace_postorder(workspace);
  const crpx_node_id *preorder = crpx_tree_workspace_preorder(workspace);
  length = calloc(n, sizeof(*length));
  step = calloc(n, sizeof(*step));
  weight = malloc(n * sizeof(*weight));
  values = malloc(n * sizeof(*values));
  tips = malloc(count * sizeof(*tips));
  ranks = malloc(count * sizeof(*ranks));
  result = calloc(1, sizeof(*result));
  if (!length || !step || !weight || !values || !tips || !ranks || !result) {
    status = CRPX_ERROR_ALLOCATION; goto done;
  }
  crpx_node_id root = crpx_tree_root(tree);
  long double max_length = 0;
  size_t ones = 0, tip = 0;
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id node = (crpx_node_id)i;
    if (node != root) {
      double edge;
      status = crpx_tree_branch_length(tree, node, &edge);
      if (status != CRPX_OK) goto done;
      length[i] = edge;
      max_length = fmaxl(max_length, edge);
    }
    if (crpx_tree_first_child(tree, node) == CRPX_NODE_NONE) {
      if (states[i] > 1) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      values[i] = states[i];
      ones += states[i];
      tips[tip++] = node;
    }
  }
  if (!ones || ones == count) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  if (!simulations) {
    simulations = BT_D_DEFAULT_SIMULATIONS;
    if (used_fallback) *used_fallback = true;
  }
  long double scale = sqrtl(max_length);
  for (size_t i = 0; i < n; ++i) {
    step[i] = sqrtl(length[i]) / scale;
    length[i] /= max_length;
    if ((crpx_node_id)i != root && !(length[i] > 0)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  }
  prepare_weights(tree, n, postorder, length, weight);
  result->tips = count;
  result->ones = ones;
  result->seed = seed;
  result->simulations = simulations;
  result->observed = (double)score(tree, n, postorder, weight, values, false);
  if (keep_samples) {
    result->random_scores = malloc(simulations * sizeof(double));
    result->brownian_scores = malloc(simulations * sizeof(double));
    if (!result->random_scores || !result->brownian_scores) { status = CRPX_ERROR_ALLOCATION; goto done; }
  }

  crpx_rng_stream random_stream, brownian_stream;
  crpx_rng_stream_init(&random_stream, seed, 0);
  crpx_rng_stream_init(&brownian_stream, seed, 1);
  size_t random_tail = 0, brownian_tail = 0;
  long double random_sum = 0, brownian_sum = 0;
  bool has_spare = false;
  double spare = 0;
  for (size_t rep = 0; rep < simulations; ++rep) {
    random_tips(tips, count, ones, &random_stream, values);
    double random = (double)score(tree, n, postorder, weight, values, false);
    brownian_tips(tree, n, preorder, tips, count, ones, step, &brownian_stream, &has_spare, &spare, ranks, values);
    double brownian = (double)score(tree, n, postorder, weight, values, false);
    random_sum += random;
    brownian_sum += brownian;
    random_tail += random < result->observed;
    brownian_tail += brownian > result->observed;
    if (keep_samples) {
      result->random_scores[rep] = random;
      result->brownian_scores[rep] = brownian;
    }
  }
  result->mean_random = (double)(random_sum / simulations);
  result->mean_brownian = (double)(brownian_sum / simulations);
  result->random_p_score = (double)random_tail / (double)simulations;
  result->brownian_p_score = (double)brownian_tail / (double)simulations;
  status = bt_signal_normalise(result->observed, result->mean_brownian, result->mean_random, &result->d);
  if (status != CRPX_OK) goto done;
  *out = result;
  result = NULL;
  status = CRPX_OK;
 done:
  crpx_tree_workspace_free(workspace);
  bt_signal_free(result);
  free(length); free(step); free(weight); free(values); free(tips); free(ranks);
  return status;
}

crpx_status bt_signal_d(const crpx_tree *tree, const size_t *states, size_t simulations,
                        uint64_t seed, bool keep_samples, bt_signal_result **out)
{
  return bt_signal_d_run(tree, states, simulations, seed, keep_samples, NULL, out);
}
