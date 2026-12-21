/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define BT_LOG_2PI 1.837877066409345483560659472811

typedef struct {
  double y, x[2];
} regression_row;

typedef struct {
  regression_row row;
  double weight;
} gaussian_message;

typedef struct {
  regression_row expected;
  gaussian_message message;
  double length, depth, attenuation, innovation;
  double observation;
  bool observed;
} gaussian_node;

typedef struct {
  const crpx_tree *tree;
  crpx_tree_workspace *workspace;
  const crpx_node_id *preorder, *postorder;
  gaussian_node *node;
  size_t nodes, tips;
  crpx_node_id root;
  double origin, height, min_tip_depth, max_tip_depth;
  bt_method method;
  bt_gaussian_options options;
} gaussian_tree;

typedef struct {
  size_t count;
  regression_row root, optimum;
  unsigned flags;
} mean_model;

typedef struct {
  mean_model means;
  double alpha, decay, root_variance;
  double beta[2], sse, sigma2, log_likelihood;
} gaussian_profile;

static bool uses_optimum(bt_method method)
{
  return method == BT_METHOD_OU || method == BT_METHOD_EHD || method == BT_METHOD_REGIME_OU;
}

static bool uses_decay(bt_method method)
{
  return method == BT_METHOD_EARLY_BURST || method == BT_METHOD_EHD;
}

static crpx_status gaussian_prepare(gaussian_tree *fit, const double *values)
{
  crpx_status status = crpx_tree_validate_policy(fit->tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_POSITIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  fit->nodes = crpx_tree_node_count(fit->tree);
  fit->root = crpx_tree_root(fit->tree);
  if (fit->nodes > SIZE_MAX / sizeof(*fit->node)) return CRPX_ERROR_OVERFLOW;
  fit->node = calloc(fit->nodes, sizeof(*fit->node));
  if (!fit->node) return CRPX_ERROR_ALLOCATION;
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &fit->workspace);
  if (status != CRPX_OK) return status;
  status = crpx_tree_workspace_refresh(fit->workspace, fit->tree);
  if (status != CRPX_OK) return status;
  fit->preorder = crpx_tree_workspace_preorder(fit->workspace);
  fit->postorder = crpx_tree_workspace_postorder(fit->workspace);
  fit->min_tip_depth = INFINITY;
  for (size_t i = 0; i < fit->nodes; ++i) {
    crpx_node_id node = fit->preorder[i];
    gaussian_node *item = &fit->node[node];
    if (node != fit->root) {
      status = crpx_tree_branch_length(fit->tree, node, &item->length);
      if (status != CRPX_OK) return status;
      item->depth = fit->node[crpx_tree_parent(fit->tree, node)].depth + item->length;
      if (!isfinite(item->depth)) return CRPX_ERROR_OVERFLOW;
      if (fit->method == BT_METHOD_REGIME_OU &&
          ((fit->options.edge_optimum && !isfinite(fit->options.edge_optimum[node])) ||
           (fit->options.edge_rate && !(isfinite(fit->options.edge_rate[node]) && fit->options.edge_rate[node] > 0))))
        return CRPX_ERROR_INVALID_ARGUMENT;
    }
    if (item->depth > fit->height) fit->height = item->depth;
    if (crpx_tree_first_child(fit->tree, node) != CRPX_NODE_NONE) continue;
    if (isinf(values[node])) return CRPX_ERROR_INVALID_ARGUMENT;
    if (isnan(values[node])) continue;
    if (!fit->tips) fit->origin = values[node];
    ++fit->tips;
    if (item->depth < fit->min_tip_depth) fit->min_tip_depth = item->depth;
    if (item->depth > fit->max_tip_depth) fit->max_tip_depth = item->depth;
    item->observed = true;
    item->observation = values[node] - fit->origin;
    if (!isfinite(item->observation)) return CRPX_ERROR_OVERFLOW;
  }
  return fit->tips >= 2 ? CRPX_OK : CRPX_ERROR_INVALID_ARGUMENT;
}

static mean_model set_mean_model(const gaussian_tree *tree, double alpha, bool tie)
{
  const bt_gaussian_options *options = &tree->options;
  bool edge_optimum = tree->method == BT_METHOD_REGIME_OU && options->edge_optimum;
  mean_model model = {0};
  double root = options->root, optimum = options->optimum;
  if (options->stationary_root) {
    double common = isnan(root) ? optimum : root;
    if (isnan(common)) {
      model.count = 1;
      model.root.x[0] = model.optimum.x[0] = 1;
    } else model.root.y = model.optimum.y = common - tree->origin;
  } else if (tie) {
    /* Equal tip depths identify only the weighted combination of both means. */
    model.flags |= BT_FIT_NONIDENTIFIABLE;
    model.count = 1;
    model.root.x[0] = model.optimum.x[0] = 1;
  } else {
    if (isnan(root)) model.root.x[model.count++] = 1;
    else model.root.y = root - tree->origin;
    if (alpha > 0 && !edge_optimum) {
      if (isnan(optimum)) model.optimum.x[model.count++] = 1;
      else model.optimum.y = optimum - tree->origin;
    } else if (uses_optimum(tree->method) && alpha == 0) {
      if (!edge_optimum && isnan(optimum)) model.flags |= BT_FIT_NONIDENTIFIABLE;
      if (isfinite(optimum)) model.optimum.y = optimum - tree->origin;
    }
  }
  return model;
}

static regression_row row_mix(regression_row a, double w, regression_row b, double z)
{
  return (regression_row){w * a.y + z * b.y, {w * a.x[0] + z * b.x[0], w * a.x[1] + z * b.x[1]}};
}

static double row_value(regression_row row, const double beta[2])
{
  return row.y + row.x[0] * beta[0] + row.x[1] * beta[1];
}

static bool equal_tip_depths(const gaussian_tree *tree)
{
  return tree->max_tip_depth - tree->min_tip_depth <= 32 * DBL_EPSILON * tree->max_tip_depth;
}

static crpx_status set_transitions(gaussian_tree *tree, gaussian_profile *profile)
{
  const bt_gaussian_options *options = &tree->options;
  const double alpha = profile->alpha, decay = profile->decay;
  tree->node[tree->root].expected = profile->means.root;
  profile->root_variance = options->stationary_root ? (0.5 / alpha) : 0.0;
  if (!isfinite(profile->root_variance)) return CRPX_ERROR_OVERFLOW;
  for (size_t i = 1; i < tree->nodes; ++i) {
    crpx_node_id node = tree->preorder[i];
    gaussian_node *item = &tree->node[node];
    const gaussian_node *parent = &tree->node[crpx_tree_parent(tree->tree, node)];
    double a = alpha * item->length, d = decay * item->length;
    double gap = fabs(2 * a - d);
    if (!isfinite(gap)) return CRPX_ERROR_OVERFLOW;
    /* Integrate the diffusion along the edge after damping to its child.
     * The smaller exponential keeps the difference stable even at 2*alpha = decay. */
    double window = gap > 0 ? -expm1(-gap) / gap : 1.0;
    double rate = tree->method == BT_METHOD_REGIME_OU && options->edge_rate ? options->edge_rate[node] : 1.0;
    item->innovation = rate * item->length * window * exp(-(decay * parent->depth + fmin(2 * a, d)));
    if (!(item->innovation > 0) || !isfinite(item->innovation)) return CRPX_ERROR_OUT_OF_RANGE;
    item->attenuation = exp(-a);
    regression_row optimum = profile->means.optimum;
    if (tree->method == BT_METHOD_REGIME_OU && options->edge_optimum && alpha > 0)
      optimum = (regression_row){options->edge_optimum[node] - tree->origin, {0, 0}};
    item->expected = row_mix(parent->expected, item->attenuation, optimum, -expm1(-a));
    if (!isfinite(item->expected.y)) return CRPX_ERROR_OVERFLOW;
  }
  return CRPX_OK;
}

typedef struct {
  double r[2][3], sse, logdet;
  size_t rank, rows;
} regression;

static void regression_add(regression *fit, regression_row row)
{
  double z[3] = {row.x[0], row.x[1], 0};
  z[fit->rank] = row.y;
  for (size_t i = 0; i < fit->rank; ++i) {
    double norm = hypot(fit->r[i][i], z[i]);
    if (!norm) continue;
    double c = fit->r[i][i] / norm, s = z[i] / norm;
    fit->r[i][i] = norm;
    for (size_t j = i + 1; j <= fit->rank; ++j) {
      double old = fit->r[i][j];
      fit->r[i][j] = c * old + s * z[j];
      z[j] = c * z[j] - s * old;
    }
  }
  fit->sse += z[fit->rank] * z[fit->rank];
  ++fit->rows;
}

static void message_add(gaussian_message *sum, gaussian_message add, regression *fit)
{
  if (add.weight == 0) {
    regression_add(fit, add.row);
  } else if (sum->weight == 0) {
    *sum = add;
  } else {
    double weight = hypot(sum->weight, add.weight);
    double c = sum->weight / weight, s = add.weight / weight;
    /* The first rotated row retains the ancestral state. The contrast has no
     * ancestral component and can enter the regression immediately. */
    regression_add(fit, row_mix(sum->row, -s, add.row, c));
    sum->row = row_mix(sum->row, c, add.row, s);
    sum->weight = weight;
  }
}

static crpx_status fit_profile(gaussian_tree *tree, double alpha, double decay, gaussian_profile *profile)
{
  memset(profile, 0, sizeof(*profile));
  profile->alpha = alpha;
  profile->decay = decay;
  bool tie = alpha > 0 && !tree->options.stationary_root && isnan(tree->options.root) &&
    isnan(tree->options.optimum) && !(tree->method == BT_METHOD_REGIME_OU && tree->options.edge_optimum) &&
    equal_tip_depths(tree);
  for (;;) {
    profile->means = set_mean_model(tree, alpha, tie);
    crpx_status status = set_transitions(tree, profile);
    if (status != CRPX_OK) return status;
    regression fit = {.rank = profile->means.count};
    if (tree->tips <= fit.rank) return CRPX_ERROR_INVALID_ARGUMENT;
    for (size_t i = 0; i < tree->nodes; ++i) {
      crpx_node_id node = tree->postorder[i];
      gaussian_node *item = &tree->node[node];
      item->message = (gaussian_message){0};
      for (crpx_node_id child = crpx_tree_first_child(tree->tree, node); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling(tree->tree, child)) {
        const gaussian_node *descendant = &tree->node[child];
        gaussian_message message = descendant->message;
        double sd = sqrt(descendant->innovation);
        if (descendant->observed) {
          regression_row row = descendant->expected;
          row.y = descendant->observation - row.y;
          message = (gaussian_message){row_mix(row, 1 / sd, (regression_row){0}, 0), descendant->attenuation / sd};
        } else if (message.weight != 0) {
          sd = hypot(1, message.weight * sd);
          message.row = row_mix(message.row, 1 / sd, (regression_row){0}, 0);
          message.weight *= descendant->attenuation / sd;
        } else continue;
        if (!isfinite(message.weight) || !isfinite(sd)) return CRPX_ERROR_OVERFLOW;
        fit.logdet += 2 * log(sd);
        message_add(&item->message, message, &fit);
      }
    }
    gaussian_message root = tree->node[tree->root].message;
    if (root.weight != 0) {
      double sd = hypot(1, root.weight * sqrt(profile->root_variance));
      fit.logdet += 2 * log(sd);
      regression_add(&fit, row_mix(root.row, 1 / sd, (regression_row){0}, 0));
    }
    if (fit.rows != tree->tips || !isfinite(fit.sse) || !isfinite(fit.logdet)) return CRPX_ERROR_OVERFLOW;
    if (fit.rank == 2) {
      double norm = fmax(fabs(fit.r[0][0]), hypot(fit.r[0][1], fit.r[1][1]));
      if (fmin(fit.r[0][0], fit.r[1][1]) <= 32 * DBL_EPSILON * norm) {
        tie = true;
        continue;
      }
    } else if (fit.rank == 1 && !(fit.r[0][0] > 0)) return CRPX_ERROR_OUT_OF_RANGE;
    for (size_t i = fit.rank; i-- > 0;) {
      double value = fit.r[i][fit.rank];
      for (size_t j = i + 1; j < fit.rank; ++j) value -= fit.r[i][j] * profile->beta[j];
      profile->beta[i] = value / fit.r[i][i];
      if (!isfinite(profile->beta[i])) return CRPX_ERROR_OVERFLOW;
    }
    profile->sse = fit.sse;
    profile->sigma2 = fit.sse / (double)tree->tips;
    if (!(profile->sigma2 > 0)) return CRPX_ERROR_INVALID_ARGUMENT;
    profile->log_likelihood = -0.5 * (fit.logdet + (double)tree->tips * (BT_LOG_2PI + log(profile->sigma2) + 1));
    return isfinite(profile->log_likelihood) ? CRPX_OK : CRPX_ERROR_OVERFLOW;
  }
}

typedef struct {
  double alpha, decay;
  gaussian_profile profile;
  crpx_status status;
} candidate;

static bool evaluate_candidate(gaussian_tree *tree, double alpha, double decay, candidate *best)
{
  gaussian_profile profile;
  crpx_status status = fit_profile(tree, alpha, decay, &profile);
  if (status != CRPX_OK) {
    if (best->status != CRPX_OK) best->status = status;
    return false;
  }
  double tolerance = best->status == CRPX_OK ? 16 * DBL_EPSILON * fmax(1, fabs(best->profile.log_likelihood)) : 0;
  if (best->status == CRPX_OK && profile.log_likelihood <= best->profile.log_likelihood + tolerance) return false;
  *best = (candidate){alpha, decay, profile, CRPX_OK};
  return true;
}

/* Search in inverse tree-height units, independent of branch-length units. */
static const double shape_grid[] = {0, .005, .025, .12, .4, 1, 2, 5, 10, 20, 40, 80};
static const double shape_max = 80;

static bool evaluate_delta(gaussian_tree *tree, double delta, double alpha_base, candidate *best)
{
  double alpha = fmax(alpha_base, delta / 2), decay = 2 * alpha - delta;
  return evaluate_candidate(tree, alpha / tree->height, decay / tree->height, best);
}

static crpx_status fit_ultrametric_ehd(gaussian_tree *tree, gaussian_profile *profile, unsigned *flags)
{
  /* For equal tip depth T the covariance is proportional to
   * exp(-2*alpha*T) * expm1((2*alpha-decay)*shared_depth)/(2*alpha-decay).
   * Sigma2 absorbs the first factor. Fit the identifiable difference. Keep
   * alpha positive if a free optimum must determine the observed mean. */
  double base = !isnan(tree->options.root) && isnan(tree->options.optimum) ? .5 : 0;
  double lower = 2 * base - shape_max, upper = 2 * shape_max;
  candidate best = {.status = CRPX_ERROR_INVALID_ARGUMENT};
  double delta = 0;
  for (size_t i = 0; i < sizeof(shape_grid) / sizeof(*shape_grid); ++i) {
    double positive = 2 * shape_grid[i], negative = fmax(lower, -shape_grid[i]);
    if (evaluate_delta(tree, positive, base, &best)) delta = positive;
    if (i && evaluate_delta(tree, negative, base, &best)) delta = negative;
  }
  if (best.status != CRPX_OK) return best.status;
  double step = fmax(.005, fabs(delta) / 2);
  size_t iteration = 0;
  for (; iteration < 256 && step > 1e-6; ++iteration) {
    double left = fmax(lower, delta - step), right = fmin(upper, delta + step);
    bool improved = false;
    if (left != delta && evaluate_delta(tree, left, base, &best)) { delta = left; improved = true; }
    if (right != delta && evaluate_delta(tree, right, base, &best)) { delta = right; improved = true; }
    if (!improved) step *= .5;
  }
  *flags |= BT_FIT_NONIDENTIFIABLE;
  if (delta <= lower + 1e-6 || delta >= upper - 1e-6) *flags |= BT_FIT_BOUNDARY | BT_FIT_LIMIT;
  if (iteration == 256) *flags |= BT_FIT_LIMIT;
  return fit_profile(tree, best.alpha, best.decay, profile);
}

static crpx_status fit_shapes(gaussian_tree *tree, bool fit_alpha, bool fit_decay, gaussian_profile *profile,
                              unsigned *flags)
{
  double alpha = uses_optimum(tree->method) ? tree->options.alpha : 0;
  double decay = uses_decay(tree->method) ? tree->options.decay : 0;
  if (!fit_alpha && !fit_decay) return fit_profile(tree, alpha, decay, profile);

  const double *grid = shape_grid;
  const size_t grid_size = sizeof(shape_grid) / sizeof(*shape_grid);
  double lo = tree->options.stationary_root ? 1e-6 : 0;
  double hi = grid[grid_size - 1];
  size_t alphas = fit_alpha ? grid_size : 1, decays = fit_decay ? grid_size : 1;
  candidate best = {.status = CRPX_ERROR_INVALID_ARGUMENT};
  size_t best_a = 0, best_d = 0;
  for (size_t i = 0; i < alphas; ++i) {
    double a = fit_alpha ? fmax(lo, grid[i]) / tree->height : alpha;
    for (size_t j = 0; j < decays; ++j) {
      double d = fit_decay ? grid[j] / tree->height : decay;
      if (evaluate_candidate(tree, a, d, &best)) { best_a = i; best_d = j; }
    }
  }
  if (best.status != CRPX_OK) return best.status;
  double step_a = fit_alpha ? (grid[best_a + (best_a + 1 < grid_size)] - grid[best_a - (best_a > 0)]) / 2 : 0;
  double step_d = fit_decay ? (grid[best_d + (best_d + 1 < grid_size)] - grid[best_d - (best_d > 0)]) / 2 : 0;
  if (fit_alpha && fit_decay) {
    /* Include both nested profile maxima, even when the best coarse interior
     * point falls in a different basin from either boundary. */
    gaussian_tree edge = *tree;
    gaussian_profile nested;
    unsigned nested_flags = 0;
    edge.options.decay = 0;
    if (fit_shapes(&edge, true, false, &nested, &nested_flags) == CRPX_OK)
      evaluate_candidate(tree, nested.alpha, 0, &best);
    edge.options.decay = tree->options.decay;
    edge.options.alpha = 0;
    if (fit_shapes(&edge, false, true, &nested, &nested_flags) == CRPX_OK)
      evaluate_candidate(tree, 0, nested.decay, &best);
  }
  size_t iteration = 0;
  for (; iteration < 256 && fmax(step_a, step_d) > 1e-6; ++iteration) {
    candidate current = best;
    double x = current.alpha * tree->height, y = current.decay * tree->height;
    bool improved = false;
    for (int i = fit_alpha ? -1 : 0; i <= (fit_alpha ? 1 : 0); ++i) {
      double a = fit_alpha ? fmax(lo, fmin(hi, x + i * step_a)) / tree->height : alpha;
      for (int j = fit_decay ? -1 : 0; j <= (fit_decay ? 1 : 0); ++j) {
        if (!i && !j) continue;
        double d = fit_decay ? fmax(0, fmin(hi, y + j * step_d)) / tree->height : decay;
        if (a == current.alpha && d == current.decay) continue;
        if (evaluate_candidate(tree, a, d, &best)) improved = true;
      }
    }
    if (!improved) { step_a *= 0.5; step_d *= 0.5; }
  }
  double a = best.alpha * tree->height, d = best.decay * tree->height;
  if ((fit_alpha && (a <= lo + 1e-6 || a >= hi - 1e-6)) ||
      (fit_decay && (d <= 1e-6 || d >= hi - 1e-6))) *flags |= BT_FIT_BOUNDARY;
  if (iteration == 256 || (fit_alpha && (a >= hi - 1e-6 || (lo > 0 && a <= lo + 1e-6))) ||
      (fit_decay && d >= hi - 1e-6)) *flags |= BT_FIT_LIMIT;
  /* With unequal tip depths, vanishing attraction and an increasingly distant
   * fitted optimum can retain a mean trend at the Brownian variance limit. */
  if (fit_alpha && a > 0 && a <= 1e-6 && isnan(tree->options.optimum) && !equal_tip_depths(tree) &&
      !(tree->method == BT_METHOD_REGIME_OU && tree->options.edge_optimum)) *flags |= BT_FIT_LIMIT;
  return fit_profile(tree, best.alpha, best.decay, profile);
}

static double optimum_peak(double alpha, double decay)
{
  if (!(alpha > 0 && decay > 0)) return NAN;
  if (decay == 2 * alpha) return 0.5 / alpha;
  double gap = decay - 2 * alpha;
  if (fabs(gap) < alpha) return log1p(gap / (2 * alpha)) / gap;
  return (log(decay) - log(alpha) - log(2)) / gap;
}

static crpx_status reconstruct(const gaussian_tree *tree, const double *values, const gaussian_profile *profile,
                                bt_gaussian_result *result)
{
  /* Pass the posterior state down the original topology. Unobserved subtrees
   * carry no upward likelihood and receive predictions from their ancestors. */
  for (size_t i = 0; i < tree->nodes; ++i) {
    crpx_node_id id = tree->preorder[i];
    const gaussian_node *item = &tree->node[id];
    if (item->observed) {
      result->mean[id] = item->observation - row_value(item->expected, profile->beta);
      result->variance[id] = 0;
      continue;
    }
    double mean, variance, inherited;
    if (id == tree->root) {
      mean = inherited = 0;
      variance = profile->root_variance;
    } else {
      crpx_node_id parent = crpx_tree_parent(tree->tree, id);
      mean = item->attenuation * result->mean[parent];
      inherited = item->attenuation * item->attenuation * result->variance[parent];
      variance = item->innovation;
    }
    const gaussian_message *message = &item->message;
    double sd = sqrt(variance), signal = message->weight * sd;
    double adjustment = hypot(1, signal);
    if (!isfinite(adjustment)) return CRPX_ERROR_OVERFLOW;
    double inverse = 1 / adjustment;
    double residual = message->row.y - message->row.x[0] * profile->beta[0] - message->row.x[1] * profile->beta[1];
    result->mean[id] = mean * inverse * inverse + (sd * inverse) * (signal * inverse) * residual;
    result->variance[id] = (variance * inverse) * inverse + (((inherited * inverse) * inverse) * inverse) * inverse;
  }
  for (size_t i = 0; i < tree->nodes; ++i) {
    const gaussian_node *item = &tree->node[i];
    result->mean[i] = item->observed ? values[i] :
      row_value(item->expected, profile->beta) + result->mean[i] + tree->origin;
    result->variance[i] *= result->sigma2;
    if (!isfinite(result->mean[i]) || !isfinite(result->variance[i])) return CRPX_ERROR_OVERFLOW;
  }
  return CRPX_OK;
}

void bt_gaussian_free(bt_gaussian_result *result)
{
  if (!result) return;
  free(result->mean);
  free(result->variance);
  free(result);
}

crpx_status bt_gaussian_fit(const crpx_tree *tree, const double *values, bt_method method,
                            const bt_gaussian_options *options, bt_gaussian_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!tree || !values) return CRPX_ERROR_INVALID_ARGUMENT;
  if (method != BT_METHOD_BROWNIAN && method != BT_METHOD_MORLEY_BM && method != BT_METHOD_OU &&
      method != BT_METHOD_EARLY_BURST && method != BT_METHOD_EHD && method != BT_METHOD_REGIME_OU)
    return CRPX_ERROR_UNSUPPORTED;
  gaussian_tree model = {
    .tree = tree, .method = method,
    .options = options ? *options : (bt_gaussian_options){.alpha = NAN, .decay = NAN, .root = NAN, .optimum = NAN}
  };
  const bt_gaussian_options *opt = &model.options;
  bool has_alpha = uses_optimum(method), has_decay = uses_decay(method);
  if (isinf(opt->root) || (has_alpha && (isinf(opt->optimum) || isinf(opt->alpha) || opt->alpha < 0)) ||
      (has_decay && (isinf(opt->decay) || opt->decay < 0)))
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (opt->stationary_root &&
      ((method != BT_METHOD_OU && method != BT_METHOD_REGIME_OU) || opt->alpha == 0 ||
       (!isnan(opt->root) && !isnan(opt->optimum) && opt->root != opt->optimum)))
    return CRPX_ERROR_INVALID_ARGUMENT;

  bool fit_alpha = has_alpha && isnan(opt->alpha), fit_decay = has_decay && isnan(opt->decay);
  crpx_status status = gaussian_prepare(&model, values);
  bt_gaussian_result *result = NULL;
  gaussian_profile profile;
  unsigned flags = 0;
  if (status != CRPX_OK) goto done;
  /* Two unequal-depth tips can interpolate two free means exactly and give
   * no finite positive-variance fit at an active attraction rate. Avoid
   * silently substituting the zero-attraction candidate in that case. */
  if (model.tips == 2 && has_alpha && (fit_alpha || opt->alpha > 0) &&
      !equal_tip_depths(&model) && !opt->stationary_root &&
      isnan(opt->root) && isnan(opt->optimum) &&
      !(method == BT_METHOD_REGIME_OU && opt->edge_optimum)) {
    status = CRPX_ERROR_INVALID_ARGUMENT;
    goto done;
  }
  bool collapsed = method == BT_METHOD_EHD && fit_alpha && fit_decay && equal_tip_depths(&model) &&
    (isnan(opt->root) || isnan(opt->optimum) || opt->root == opt->optimum);
  status = collapsed ? fit_ultrametric_ehd(&model, &profile, &flags) :
    fit_shapes(&model, fit_alpha, fit_decay, &profile, &flags);
  if (status != CRPX_OK) goto done;
  result = calloc(1, sizeof(*result));
  if (!result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  result->mean = malloc(model.nodes * sizeof(double));
  result->variance = malloc(model.nodes * sizeof(double));
  if (!result->mean || !result->variance) { status = CRPX_ERROR_ALLOCATION; goto done; }
  result->nodes = model.nodes;
  result->tips = model.tips;
  result->parameters = 1 + profile.means.count + fit_alpha + fit_decay - collapsed;
  result->flags = flags | profile.means.flags;
  result->alpha = profile.alpha;
  result->decay = profile.decay;
  result->root = row_value(profile.means.root, profile.beta) + model.origin;
  bool meaningful_optimum = has_alpha && (opt->stationary_root ||
    (profile.alpha > 0 && !(method == BT_METHOD_REGIME_OU && opt->edge_optimum)));
  result->optimum = meaningful_optimum ? row_value(profile.means.optimum, profile.beta) + model.origin : NAN;
  result->sigma2 = result->likelihood_sigma2 = profile.sigma2;
  result->log_likelihood = profile.log_likelihood;
  result->peak_time = method == BT_METHOD_EHD && !collapsed ? optimum_peak(profile.alpha, profile.decay) : NAN;
  if (method == BT_METHOD_MORLEY_BM) {
    /* anc.ML uses the joint Gaussian density of tips and optimised internal
     * states. Its residual sum of squares is the same, but its dimension
     * includes the non-root internal states. Comparison still uses tip ML. */
    result->sigma2 = profile.sse / (double)(model.nodes - 1);
    result->flags |= BT_FIT_COMPATIBILITY;
  }
  if (!(result->sigma2 > 0) || !isfinite(result->root) || (meaningful_optimum && !isfinite(result->optimum))) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  status = reconstruct(&model, values, &profile, result);
  if (status == CRPX_OK) { *out = result; result = NULL; }
 done:
  bt_gaussian_free(result);
  crpx_tree_workspace_free(model.workspace);
  free(model.node);
  return status;
}
