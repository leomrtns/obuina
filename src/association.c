/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <curupixa/trait_association.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct bt_association_workspace {
  crpx_tree *tree;
  crpx_tree_workspace *walk;
  crpx_association_workspace *pairing;
  size_t nodes, tips;
  crpx_node_id *leaves;
  uint8_t *first_binary, *second_binary;
  double *first_history, *second_history;
  double *default_weights, weights_cap;
  bool weights_ready;
};

bt_association_options bt_association_options_default(void)
{
  return (bt_association_options){ .pseudocount = 1, .branch_cap = INFINITY, .lambda = 1,
    .random_variance = 1, .tolerance = 1e-7, .max_iterations = 4000,
    .root_weights = { .25, .25, .25, .25 } };
}

void bt_association_workspace_free(bt_association_workspace *w)
{
  if (!w) return;
  crpx_tree_free(w->tree); crpx_tree_workspace_free(w->walk);
  crpx_association_workspace_free(w->pairing);
  free(w->leaves); free(w->first_binary); free(w->second_binary);
  free(w->first_history); free(w->second_history); free(w->default_weights); free(w);
}

crpx_status bt_association_prepare(const crpx_tree *tree, bt_association_workspace **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!tree) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count(tree), tips = crpx_tree_leaf_count(tree);
  if (!n || !tips) return CRPX_ERROR_INVALID_ARGUMENT;
  if (n > SIZE_MAX / sizeof(double) || tips > SIZE_MAX / sizeof(crpx_node_id)) return CRPX_ERROR_OVERFLOW;
  bt_association_workspace *w = calloc(1, sizeof(*w));
  if (!w) return CRPX_ERROR_ALLOCATION;
  w->nodes = n; w->tips = tips;
  status = crpx_tree_clone(tree, &w->tree);
  if (status == CRPX_OK) status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &w->walk);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh(w->walk, w->tree);
  if (status == CRPX_OK) status = crpx_association_workspace_new(&w->pairing);
  if (status != CRPX_OK) goto done;
  w->leaves = malloc(tips * sizeof(*w->leaves));
  w->first_binary = malloc(tips); w->second_binary = malloc(tips);
  w->first_history = malloc(n * sizeof(double)); w->second_history = malloc(n * sizeof(double));
  if (!w->leaves || !w->first_binary || !w->second_binary || !w->first_history || !w->second_history) {
    status = CRPX_ERROR_ALLOCATION; goto done;
  }
  size_t at = 0;
  for (size_t i = 0; i < n; ++i)
    if (crpx_tree_first_child(tree, (crpx_node_id)i) == CRPX_NODE_NONE) w->leaves[at++] = (crpx_node_id)i;
  *out = w; w = NULL;
done:
  bt_association_workspace_free(w);
  return status;
}

/* GSC distributes an ancestral edge among descendant tips in proportion to
 * their accumulated descendant length. A postorder sum followed by a preorder
 * allocation implements that definition without storing a tip set per node. */
crpx_status bt_phylogenetic_weights(const crpx_tree *tree, double cap, double *weights)
{
  if (!tree || !weights || !(cap > 0)) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count(tree), tips = crpx_tree_leaf_count(tree);
  if (!tips || n > SIZE_MAX / sizeof(long double)) return CRPX_ERROR_OVERFLOW;
  crpx_tree_workspace *walk = NULL;
  long double *total = calloc(n, sizeof(*total)), *allocated = calloc(n, sizeof(*allocated));
  size_t *descendants = calloc(n, sizeof(*descendants));
  double *staged = calloc(n, sizeof(*staged));
  if (!total || !allocated || !descendants || !staged) { status = CRPX_ERROR_ALLOCATION; goto done; }
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &walk);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh(walk, tree);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *post = crpx_tree_workspace_postorder(walk), *pre = crpx_tree_workspace_preorder(walk);
  crpx_node_id root = crpx_tree_root(tree);
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id v = post[i], c = crpx_tree_first_child(tree, v);
    if (c == CRPX_NODE_NONE) descendants[v] = 1;
    for (; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c)) {
      descendants[v] += descendants[c]; total[v] += total[c];
    }
    if (v != root) { double length; (void)crpx_tree_branch_length(tree, v, &length); total[v] += fmin(length, cap); }
  }
  allocated[root] = tips;
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id v = pre[i], c = crpx_tree_first_child(tree, v);
    if (c == CRPX_NODE_NONE) { staged[v] = (double)allocated[v]; continue; }
    long double subtotal = 0;
    for (crpx_node_id child = c; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling(tree, child))
      subtotal += total[child];
    for (; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c))
      allocated[c] = allocated[v] * (subtotal > 0 ? total[c] / subtotal :
        (long double)descendants[c] / descendants[v]);
  }
  memcpy(weights, staged, n * sizeof(double));
done:
  crpx_tree_workspace_free(walk); free(total); free(allocated); free(descendants); free(staged);
  return status;
}

static bool binary_or_missing(double value)
{
  return value == 0 || value == 1 || isnan(value);
}

/* Parsimony returns a coherent history, unlike independent marginal modes.
 * No tie-breaking RNG is used: callers wanting another reconstruction can
 * supply complete node arrays with ancestral=true. */
static crpx_status reconstruct(bt_association_workspace *w, const double *values, double *history)
{
  size_t *states = malloc(w->nodes * sizeof(*states));
  if (!states) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < w->nodes; ++i) states[i] = SIZE_MAX;
  for (size_t i = 0; i < w->tips; ++i) states[w->leaves[i]] = (size_t)values[w->leaves[i]];
  bt_parsimony_result *fit = NULL;
  crpx_status status = bt_parsimony_asr(w->tree, states, 2, false, &fit);
  if (status == CRPX_OK) for (size_t i = 0; i < w->nodes; ++i) history[i] = (double)fit->assignment[i];
  bt_parsimony_free(fit); free(states);
  return status;
}

/* Faith diversity in each phenotype subtree. The edge above the subset MRCA
 * is excluded, as when pruning to that subset and measuring its rooted tree.
 * counts[node][phenotype][genotype] includes descendant tips of each class. */
static crpx_status evolink(bt_association_workspace *w, const double *x, const double *y, bt_pair_score *r)
{
  crpx_status status = crpx_tree_validate_policy(w->tree,
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  if (w->nodes > SIZE_MAX / (4 * sizeof(size_t))) return CRPX_ERROR_OVERFLOW;
  size_t *counts = calloc(w->nodes * 4, sizeof(*counts));
  if (!counts) return CRPX_ERROR_ALLOCATION;
  const crpx_node_id *post = crpx_tree_workspace_postorder(w->walk);
  crpx_node_id root = crpx_tree_root(w->tree);
  for (size_t i = 0; i < w->nodes; ++i) {
    crpx_node_id v = post[i], child = crpx_tree_first_child(w->tree, v);
    if (child == CRPX_NODE_NONE) counts[4 * v + 2 * (size_t)x[v] + (size_t)y[v]] = 1;
    for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling(w->tree, child))
      for (size_t k = 0; k < 4; ++k) counts[4 * v + k] += counts[4 * child + k];
  }
  size_t total[2] = { counts[4 * root] + counts[4 * root + 1], counts[4 * root + 2] + counts[4 * root + 3] };
  long double diversity[4] = {0}, denominator[2] = {0};
  for (size_t i = 0; i < w->nodes; ++i) {
    if ((crpx_node_id)i == root) continue;
    double length; (void)crpx_tree_branch_length(w->tree, (crpx_node_id)i, &length);
    for (size_t phenotype = 0; phenotype < 2; ++phenotype) {
      size_t k = 4 * i + 2 * phenotype, descendants = counts[k] + counts[k + 1];
      if (!descendants || descendants == total[phenotype]) continue;
      denominator[phenotype] += length;
      if (counts[k]) diversity[2 * phenotype] += length;
      if (counts[k + 1]) diversity[2 * phenotype + 1] += length;
    }
  }
  if (!(denominator[0] > 0 && denominator[1] > 0)) status = CRPX_ERROR_UNSUPPORTED;
  else {
    long double negative = (diversity[1] - diversity[0]) / denominator[0];
    long double positive = (diversity[3] - diversity[2]) / denominator[1];
    r->score = r->signed_score = (double)((positive - negative) / 2);
    r->prevalence = (double)((positive + negative) / 2);
  }
  free(counts);
  return status;
}

crpx_status bt_association_scores(bt_association_workspace *w, const double *x, const double *y,
                                  const bt_method *methods, size_t count,
                                  const bt_association_options *supplied, bt_pair_score *out)
{
  if (!w || !x || !y || !methods || !out || !count) return CRPX_ERROR_INVALID_ARGUMENT;
  if (count > SIZE_MAX / sizeof(bt_pair_score)) return CRPX_ERROR_OVERFLOW;
  bt_association_options defaults = bt_association_options_default();
  const bt_association_options *o = supplied ? supplied : &defaults;
  if (o->scoary_direction < -1 || o->scoary_direction > 1) return CRPX_ERROR_INVALID_ARGUMENT;
  bool histories = false, weights_needed = false, complete = false, fractional = o->ancestral;
  for (size_t i = 0; i < count; ++i) {
    bt_method method = methods[i];
    if (method < BT_METHOD_SCOARY || method > BT_METHOD_SIMPHYNI) return CRPX_ERROR_INVALID_ARGUMENT;
    if (o->genotype_events && method != BT_METHOD_PHYC) return CRPX_ERROR_INVALID_ARGUMENT;
    if (method == BT_METHOD_EVOLINK || method == BT_METHOD_SCOARY || method == BT_METHOD_SIMPHYNI || method == BT_METHOD_PHYC)
      fractional = false;
    histories |= method == BT_METHOD_TREEWAS_SIMULTANEOUS || method == BT_METHOD_TREEWAS_SUBSEQUENT ||
                 method == BT_METHOD_PHYC || method == BT_METHOD_GOLDFINDER;
    weights_needed |= method == BT_METHOD_SIMPHYNI;
    complete |= method != BT_METHOD_SCOARY && method != BT_METHOD_SIMPHYNI;
  }
  size_t observed = 0;
  for (size_t i = 0; i < w->tips; ++i) {
    crpx_node_id v = w->leaves[i];
    if (fractional) {
      if (!isfinite(x[v]) || !isfinite(y[v]) || x[v] < 0 || x[v] > 1 || y[v] < 0 || y[v] > 1)
        return CRPX_ERROR_INVALID_ARGUMENT;
    } else if (!binary_or_missing(x[v]) || !binary_or_missing(y[v]) ||
               (complete && (isnan(x[v]) || isnan(y[v])))) return CRPX_ERROR_INVALID_ARGUMENT;
    bool missing = isnan(x[v]) || isnan(y[v]);
    observed += !missing;
    w->first_binary[i] = missing ? UINT8_MAX : (uint8_t)x[v];
    w->second_binary[i] = missing ? UINT8_MAX : (uint8_t)y[v];
  }
  if (!observed) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = CRPX_OK;
  if (histories) {
    if (o->ancestral) {
      for (size_t i = 0; i < w->nodes; ++i)
        if (!isfinite(x[i]) || !isfinite(y[i]) || x[i] < 0 || x[i] > 1 || y[i] < 0 || y[i] > 1 ||
            (!fractional && (x[i] != 0 && x[i] != 1)) || (!fractional && (y[i] != 0 && y[i] != 1)))
          return CRPX_ERROR_INVALID_ARGUMENT;
      memcpy(w->first_history, x, w->nodes * sizeof(double));
      memcpy(w->second_history, y, w->nodes * sizeof(double));
    } else {
      status = reconstruct(w, x, w->first_history);
      if (status == CRPX_OK && !o->genotype_events) status = reconstruct(w, y, w->second_history);
      if (status != CRPX_OK) return status;
    }
    if (o->genotype_events) {
      for (size_t i = 0; i < count; ++i)
        if (methods[i] != BT_METHOD_PHYC) return CRPX_ERROR_INVALID_ARGUMENT;
      for (size_t i = 0; i < w->nodes; ++i) {
        if (y[i] != 0 && y[i] != 1) return CRPX_ERROR_INVALID_ARGUMENT;
        w->second_history[i] = y[i];
      }
    }
  }
  const double *weights = o->tip_weights;
  if (weights_needed && !weights) {
    /* Weights depend only on the immutable tree and cap, not on the tested
     * locus. Retain them across score calls and simulation replicates. */
    if (!w->default_weights) w->default_weights = malloc(w->nodes * sizeof(double));
    if (!w->default_weights) return CRPX_ERROR_ALLOCATION;
    if (!w->weights_ready || o->branch_cap != w->weights_cap) {
      status = bt_phylogenetic_weights(w->tree, o->branch_cap, w->default_weights);
      if (status != CRPX_OK) return status;
      w->weights_cap = o->branch_cap; w->weights_ready = true;
    }
    weights = w->default_weights;
  }
  bt_pair_score *staged = calloc(count, sizeof(*staged));
  if (!staged) return CRPX_ERROR_ALLOCATION;
  if (status != CRPX_OK) goto done;
  for (size_t k = 0; k < count; ++k) {
    bt_pair_score *r = staged + k;
    r->tips = observed; r->prevalence = NAN;
    bt_method method = methods[k];
    if (method == BT_METHOD_SCOARY) {
      crpx_pairing_result pairs;
      status = crpx_trait_contrasting_pairs(w->tree, w->leaves, w->tips,
        w->first_binary, w->second_binary, w->pairing, &pairs);
      if (status != CRPX_OK) goto done;
      r->pairs = pairs.pairs; r->supporting_minimum = pairs.supporting_minimum;
      r->supporting_maximum = pairs.supporting_maximum;
      size_t opposing = pairs.pairs - pairs.supporting_minimum;
      bool positive = o->scoary_direction ? o->scoary_direction > 0 : pairs.supporting_maximum >= opposing;
      size_t selected = positive ? pairs.supporting_maximum : opposing;
      r->score = pairs.pairs ? (double)selected / pairs.pairs : 0;
      r->signed_score = positive ? r->score : -r->score;
    } else if (method == BT_METHOD_EVOLINK) {
      status = evolink(w, x, y, r);
      if (status != CRPX_OK) goto done;
    } else if (method == BT_METHOD_SIMPHYNI) {
      if (!(o->pseudocount > 0) || !isfinite(o->pseudocount)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      long double cell[4] = { o->pseudocount, o->pseudocount, o->pseudocount, o->pseudocount }, mass = 0;
      for (size_t i = 0; i < w->tips; ++i) {
        crpx_node_id v = w->leaves[i];
        if (!isfinite(weights[v]) || weights[v] < 0) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
        if (isnan(x[v]) || isnan(y[v])) continue;
        cell[2 * (size_t)x[v] + (size_t)y[v]] += weights[v]; mass += weights[v];
      }
      if (!(mass > 0)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      r->score = r->signed_score = (double)(logl(cell[0]) + logl(cell[3]) - logl(cell[1]) - logl(cell[2]));
    } else {
      long double sum = 0;
      size_t edges = 0;
      const double *a = w->first_history, *b = w->second_history;
      for (size_t i = 0; i < w->nodes; ++i) {
        crpx_node_id parent = crpx_tree_parent(w->tree, (crpx_node_id)i);
        if (parent == CRPX_NODE_NONE || (o->edge_mask && !o->edge_mask[i])) continue;
        ++edges;
        if (method == BT_METHOD_PHYC) {
          /* PhyC counts gains of the genotype on phenotype-positive branches.
           * The descendant's phenotype defines the branch class. */
          bool gain = o->genotype_events ? b[i] == 1 : b[parent] == 0 && b[i] == 1;
          if (gain) { ++r->pairs; sum += a[i] == 1; }
        } else if (method == BT_METHOD_TREEWAS_SUBSEQUENT) {
          /* Integral of (2a(t)-1)(2b(t)-1) over a unit branch with linear
           * interpolation of each state. Average across eligible branches
           * before taking the absolute value, as in treeWAS get.score3. */
          long double ap = 2 * a[parent] - 1, bp = 2 * b[parent] - 1;
          long double da = 2 * (a[i] - a[parent]), db = 2 * (b[i] - b[parent]);
          sum += ap * bp + (ap * db + bp * da) / 2 + da * db / 3;
        } else sum += (a[i] - a[parent]) * (b[i] - b[parent]);
      }
      if (method == BT_METHOD_TREEWAS_SUBSEQUENT) {
        if (!edges) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
        sum /= edges;
      }
      r->signed_score = (double)sum;
      r->score = (method == BT_METHOD_GOLDFINDER || method == BT_METHOD_PHYC) ? (double)sum : fabs((double)sum);
    }
    if (!isfinite(r->score)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  }
  memcpy(out, staged, count * sizeof(*out));
done:
  free(staged);
  return status;
}

crpx_status bt_association_score(const crpx_tree *tree, const double *first, const double *second,
                                bt_method method, const bt_association_options *options, bt_pair_score *out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_association_workspace *w = NULL;
  crpx_status status = bt_association_prepare(tree, &w);
  if (status == CRPX_OK) status = bt_association_scores(w, first, second, &method, 1, options, out);
  bt_association_workspace_free(w);
  return status;
}

/* Conditional fair-binomial support test, kept separate from pair enumeration
 * and from permutation calibration. Sum relative to the largest term in the
 * lower tail to retain tiny probabilities without overflowing combinations. */
static double binomial_two_sided(size_t n, size_t support)
{
  size_t k = support < n - support ? support : n - support;
  if (k >= n / 2) return 1;
  long double term = 1, sum = 1;
  for (size_t j = k; j > 0; --j) { term *= (long double)j / (n - j + 1); sum += term; }
  long double log_mass = lgammal(n + 1.0L) - lgammal(k + 1.0L) - lgammal(n - k + 1.0L) - n * logl(2);
  return (double)fminl(1, 2 * expl(log_mass + logl(sum)));
}

crpx_status bt_scoary_binomial(const bt_pair_score *score, double *best, double *worst)
{
  if (!score || !best || !worst || score->supporting_minimum > score->supporting_maximum ||
      score->supporting_maximum > score->pairs) return CRPX_ERROR_INVALID_ARGUMENT;
  double low = binomial_two_sided(score->pairs, score->supporting_minimum);
  double high = binomial_two_sided(score->pairs, score->supporting_maximum);
  *best = fmin(low, high);
  *worst = fmax(low, high);
  return CRPX_OK;
}
