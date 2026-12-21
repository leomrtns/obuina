/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <curupixa/random_stream.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct { crpx_node_id node; long double key; uint64_t tie; } draw_rank;
struct bt_null_generator {
  crpx_tree *tree;
  crpx_tree_workspace *walk;
  bt_null_options options;
  size_t nodes, tips, observed_tips, ones, eligible_edges;
  double *observed, *lengths, *staged, *roots;
  long double *brownian;
  crpx_node_id *leaves;
  size_t *counts;
  unsigned char *mask;
  draw_rank *ranks;
};

bt_null_options bt_null_options_default(bt_null_kind kind)
{
  return (bt_null_options){ .kind = kind, .binary = { .gain = 1, .loss = 1, .root_probability = .5 },
    .root_probability = .5, .branch_cap = INFINITY };
}

void bt_null_free(bt_null_generator *g)
{
  if (!g) return;
  crpx_tree_free(g->tree); crpx_tree_workspace_free(g->walk);
  free(g->observed); free(g->lengths); free(g->staged); free(g->roots); free(g->brownian);
  free(g->leaves); free(g->counts); free(g->mask); free(g->ranks); free(g);
}

static int rank_compare(const void *first, const void *second)
{
  const draw_rank *a = first, *b = second;
  if (a->key != b->key) return a->key < b->key ? -1 : 1;
  if (a->tie != b->tie) return a->tie < b->tie ? -1 : 1;
  return (a->node > b->node) - (a->node < b->node);
}

crpx_status bt_null_create(const crpx_tree *tree, const double *observed, const bt_null_options *o,
                           bt_null_generator **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!tree || !observed || !o || (unsigned)o->kind > BT_NULL_PHYC || !(o->branch_cap > 0) ||
      !isfinite(o->root_probability) || o->root_probability < 0 || o->root_probability > 1)
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (o->kind == BT_NULL_BINARY_CTMC &&
      (!isfinite(o->binary.gain) || !isfinite(o->binary.loss) || o->binary.gain < 0 || o->binary.loss < 0 ||
       !isfinite(o->binary.root_probability) || o->binary.root_probability < 0 || o->binary.root_probability > 1))
    return CRPX_ERROR_INVALID_ARGUMENT;
  bool events = o->kind == BT_NULL_BRANCH_EVENTS || o->kind == BT_NULL_PHYC;
  if (events && (!o->event_counts || !o->event_count)) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED | (o->kind == BT_NULL_PERMUTE ? 0 :
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS));
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count(tree), tips = crpx_tree_leaf_count(tree);
  if (!n || !tips) return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof(draw_rank) || o->event_count > SIZE_MAX / sizeof(double) ||
      o->event_count > SIZE_MAX / sizeof(size_t)) return CRPX_ERROR_OVERFLOW;
  bt_null_generator *g = calloc(1, sizeof(*g));
  if (!g) return CRPX_ERROR_ALLOCATION;
  g->nodes = n; g->tips = tips; g->options = *o;
  status = crpx_tree_clone(tree, &g->tree);
  if (status == CRPX_OK) status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &g->walk);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh(g->walk, g->tree);
  if (status != CRPX_OK) goto done;
  g->observed = malloc(n * sizeof(double)); g->lengths = calloc(n, sizeof(double));
  g->staged = malloc(n * sizeof(double)); g->brownian = malloc(n * sizeof(long double));
  g->leaves = malloc(tips * sizeof(crpx_node_id)); g->ranks = malloc(n * sizeof(draw_rank));
  g->mask = malloc(n);
  if (events) { g->counts = malloc(o->event_count * sizeof(size_t)); g->roots = malloc(o->event_count * sizeof(double)); }
  if (!g->observed || !g->lengths || !g->staged || !g->brownian || !g->leaves || !g->ranks || !g->mask ||
      (events && (!g->counts || !g->roots))) { status = CRPX_ERROR_ALLOCATION; goto done; }
  memcpy(g->observed, observed, n * sizeof(double));
  crpx_node_id root = crpx_tree_root(tree);
  for (size_t i = 0; i < n; ++i) {
    g->mask[i] = !o->edge_mask || o->edge_mask[i];
    if ((crpx_node_id)i != root && o->kind != BT_NULL_PERMUTE) {
      double length; (void)crpx_tree_branch_length(tree, (crpx_node_id)i, &length);
      g->lengths[i] = fmin(length, o->branch_cap);
      g->eligible_edges += g->lengths[i] > 0 && g->mask[i];
    }
    if (crpx_tree_first_child(tree, (crpx_node_id)i) != CRPX_NODE_NONE) continue;
    if (isnan(observed[i])) continue;
    if (!isfinite(observed[i]) || (o->kind != BT_NULL_PERMUTE && observed[i] != 0 && observed[i] != 1)) {
      status = CRPX_ERROR_INVALID_ARGUMENT; goto done;
    }
    g->leaves[g->observed_tips++] = (crpx_node_id)i;
    g->ones += observed[i] == 1;
  }
  if (!g->observed_tips) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  if (events) for (size_t i = 0; i < o->event_count; ++i) {
    g->counts[i] = o->event_counts[i];
    g->roots[i] = o->root_probabilities ? o->root_probabilities[i] : o->root_probability;
    if (g->counts[i] > g->eligible_edges || !isfinite(g->roots[i]) || g->roots[i] < 0 || g->roots[i] > 1) {
      status = CRPX_ERROR_INVALID_ARGUMENT; goto done;
    }
  }
  /* Retain only owned arrays, never caller pointers in a prepared generator. */
  g->options.event_counts = g->counts; g->options.root_probabilities = g->roots; g->options.edge_mask = g->mask;
  *out = g; g = NULL;
done:
  bt_null_free(g);
  return status;
}

static double normal(crpx_rng_stream *stream)
{
  double radius = sqrt(-2 * log1p(-crpx_rng_stream_double(stream)));
  return radius * cos(6.2831853071795864769 * crpx_rng_stream_double(stream));
}

crpx_status bt_null_draw(bt_null_generator *g, uint64_t seed, size_t replicate, double *values, size_t count)
{
  if (!g || !values || count != g->nodes) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_rng_stream rng;
  crpx_rng_stream_init(&rng, seed, (uint64_t)replicate);
  size_t n = g->nodes, tips = g->observed_tips;
  double *s = g->staged;
  const crpx_node_id *pre = crpx_tree_workspace_preorder(g->walk);
  crpx_node_id root = crpx_tree_root(g->tree);
  for (size_t i = 0; i < n; ++i) s[i] = NAN;
  switch (g->options.kind) {
    case BT_NULL_PERMUTE:
      for (size_t i = 0; i < tips; ++i) s[g->leaves[i]] = g->observed[g->leaves[i]];
      for (size_t i = tips; i > 1; --i) {
        uint64_t j; (void)crpx_rng_stream_range(&rng, i, &j);
        crpx_node_id a = g->leaves[i - 1], b = g->leaves[j];
        double tmp = s[a]; s[a] = s[b]; s[b] = tmp;
      }
      break;
    case BT_NULL_BINARY_CTMC: {
      long double gain = g->options.binary.gain, loss = g->options.binary.loss, total = gain + loss;
      s[root] = crpx_rng_stream_double(&rng) < g->options.binary.root_probability;
      for (size_t i = 1; i < n; ++i) {
        crpx_node_id v = pre[i], p = crpx_tree_parent(g->tree, v);
        long double probability = total > 0 ? (s[p] ? loss : gain) / total *
          -expm1l(-total * g->lengths[v]) : 0;
        s[v] = crpx_rng_stream_double(&rng) < probability ? 1 - s[p] : s[p];
      }
      break;
    }
    case BT_NULL_BRANCH_EVENTS: case BT_NULL_PHYC: {
      uint64_t profile; (void)crpx_rng_stream_range(&rng, g->options.event_count, &profile);
      size_t events = g->counts[profile], eligible = 0;
      memset(s, 0, n * sizeof(double));
      /* Exponential races produce length-weighted sampling without replacement.
       * Log keys avoid overflow for very short edges. */
      for (size_t i = 0; i < n; ++i) if (g->lengths[i] > 0 && g->mask[i]) {
        double u = crpx_rng_stream_double(&rng);
        long double key = u > 0 ? logl(-logl(u)) - logl(g->lengths[i]) : INFINITY;
        g->ranks[eligible++] = (draw_rank){ (crpx_node_id)i, key, crpx_rng_stream_next(&rng) };
      }
      qsort(g->ranks, eligible, sizeof(draw_rank), rank_compare);
      for (size_t i = 0; i < events; ++i) s[g->ranks[i].node] = 1;
      if (g->options.kind == BT_NULL_BRANCH_EVENTS) {
        s[root] = crpx_rng_stream_double(&rng) < g->roots[profile];
        for (size_t i = 1; i < n; ++i) {
          crpx_node_id v = pre[i];
          double parent = s[crpx_tree_parent(g->tree, v)];
          s[v] = s[v] ? 1 - parent : parent;
        }
      }
      break;
    }
    case BT_NULL_BROWNIAN_THRESHOLD: {
      g->brownian[root] = 0;
      for (size_t i = 1; i < n; ++i) {
        crpx_node_id v = pre[i];
        g->brownian[v] = g->brownian[crpx_tree_parent(g->tree, v)] + sqrtl(g->lengths[v]) * normal(&rng);
      }
      for (size_t i = 0; i < tips; ++i) g->ranks[i] =
        (draw_rank){ g->leaves[i], g->brownian[g->leaves[i]], crpx_rng_stream_next(&rng) };
      qsort(g->ranks, tips, sizeof(draw_rank), rank_compare);
      for (size_t i = 0; i < tips; ++i) s[g->ranks[i].node] = i >= tips - g->ones;
      break;
    }
  }
  /* Missing observations remain missing in every replicate. PhyC generates
   * edge events, whose values are unrelated to missing tip observations. */
  if (g->options.kind != BT_NULL_PHYC)
    for (size_t i = 0; i < n; ++i)
      if (crpx_tree_first_child(g->tree, (crpx_node_id)i) == CRPX_NODE_NONE && isnan(g->observed[i])) s[i] = NAN;
  memcpy(values, s, n * sizeof(double));
  return CRPX_OK;
}
