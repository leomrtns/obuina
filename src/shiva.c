/* SPDX-License-Identifier: MIT */
#include "obuina.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double log_two_pi = 1.83787706640934548356;

/* In an ultrametric tree, rescaling each node at time t by exp(-alpha*(T-t))
 * makes inherited stochastic deviations additive. The tips keep their original
 * scale, and each branch contributes independent noise to its descendant tips. */
typedef struct {
  double depth, fraction, weight, response;
  double path_mean, rate, mean, variance, mean_gradient, variance_gradient;
  size_t observed;
  crpx_node_id owner;
  bool fit_optimum, fit_variance;
} shiva_node;

typedef struct {
  double beta, gamma;
} shiva_parameter;

typedef struct {
  const crpx_tree *tree;
  crpx_tree_workspace *traversal;
  const crpx_node_id *preorder, *postorder;
  shiva_node *node;
  shiva_parameter *current, *trial, *best, *gradient;
  size_t nodes, tips;
  crpx_node_id root;
  double height, centre, scale, rate_scale, alpha;
} shiva_workspace;

static void workspace_free(shiva_workspace *work)
{
  crpx_tree_workspace_free(work->traversal);
  free(work->node);
  free(work->current);
  free(work->trial);
  free(work->best);
  free(work->gradient);
}

static crpx_status workspace_prepare(shiva_workspace *work, const crpx_tree *tree, const double *values)
{
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED | CRPX_TREE_REQUIRE_COMPLETE_LENGTHS |
                                                 CRPX_TREE_REQUIRE_POSITIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  work->tree = tree;
  work->nodes = crpx_tree_node_count(tree);
  work->root = crpx_tree_root(tree);
  if (work->nodes < 3 || work->root == CRPX_NODE_NONE) return CRPX_ERROR_INVALID_ARGUMENT;
  if (work->nodes > SIZE_MAX / sizeof(*work->node)) return CRPX_ERROR_OVERFLOW;
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &work->traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh(work->traversal, tree);
  if (status != CRPX_OK) return status;
  work->preorder = crpx_tree_workspace_preorder(work->traversal);
  work->postorder = crpx_tree_workspace_postorder(work->traversal);
  const size_t n = work->nodes;
  work->node = calloc(n, sizeof(*work->node));
  work->current = calloc(n, sizeof(*work->current));
  work->trial = calloc(n, sizeof(*work->trial));
  work->best = calloc(n, sizeof(*work->best));
  work->gradient = calloc(n, sizeof(*work->gradient));
  if (!work->node || !work->current || !work->trial || !work->best || !work->gradient) return CRPX_ERROR_ALLOCATION;

  double min_height = INFINITY, max_height = 0.0;
  double largest = 0.0;
  for (size_t i = 0; i < n; ++i) {
    const crpx_node_id b = work->preorder[i];
    shiva_node *node = &work->node[b];
    if (b != work->root) {
      double length;
      status = crpx_tree_branch_length(tree, b, &length);
      if (status != CRPX_OK) return status;
      node->fraction = length;
      node->depth = work->node[crpx_tree_parent(tree, b)].depth + length;
      if (!isfinite(node->depth)) return CRPX_ERROR_OVERFLOW;
    }
    if (crpx_tree_first_child(tree, b) != CRPX_NODE_NONE) continue;
    min_height = fmin(min_height, node->depth);
    max_height = fmax(max_height, node->depth);
    if (isinf(values[b])) return CRPX_ERROR_INVALID_ARGUMENT;
    if (!isnan(values[b])) {
      node->observed = 1;
      ++work->tips;
      largest = fmax(largest, fabs(values[b]));
    }
  }
  if (work->tips < 3 || !(largest > 0.0) || !(max_height > 0.0)) return CRPX_ERROR_INVALID_ARGUMENT;
  if (max_height - min_height > 1e-8 * max_height) return CRPX_ERROR_UNSUPPORTED;
  work->height = max_height;

  /* Centre and scale before fitting to make the optimiser insensitive to the
   * units of the trait or time. Scale by max |y| first to avoid squaring it. */
  double average = 0.0, sum_square = 0.0;
  size_t count = 0;
  for (size_t i = 0; i < n; ++i) if (work->node[i].observed) {
    double y = values[i] / largest;
    double difference = y - average;
    average += difference / (double)++count;
    sum_square += difference * (y - average);
  }
  double deviation = sqrt(sum_square / (double)work->tips);
  work->centre = average * largest;
  work->scale = largest * deviation;
  if (!(work->scale > 0.0) || !isfinite(work->scale)) return CRPX_ERROR_INVALID_ARGUMENT;
  for (size_t i = 0; i < n; ++i) {
    shiva_node *node = &work->node[i];
    node->depth /= max_height;
    node->fraction /= max_height;
    if (node->observed) node->response = (values[i] / largest - average) / deviation;
  }
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id b = work->postorder[i];
    for (crpx_node_id c = crpx_tree_first_child(tree, b); c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(tree, c))
      work->node[b].observed += work->node[c].observed;
    /* A shift affecting all observed tips is confounded with the intercept. */
    work->node[b].fit_optimum = work->node[b].observed > 0 && work->node[b].observed < work->tips;
    work->node[b].fit_variance = b != work->root && work->node[b].observed > 0;
  }
  return CRPX_OK;
}

static void set_alpha(shiva_workspace *work, double alpha)
{
  work->alpha = alpha;
  for (size_t b = 0; b < work->nodes; ++b) {
    shiva_node *node = &work->node[b];
    node->weight = exp(-2.0 * alpha * (1.0 - node->depth)) *
      (-expm1(-2.0 * alpha * node->fraction) / (2.0 * alpha));
  }
}

/* Combine the child messages into N(m, v) times a constant. Each merge adds
 * one independent contrast, so the root and all merges account for every tip. */
static bool prune(shiva_workspace *work, double *log_variance, double *contrast_square)
{
  *log_variance = *contrast_square = 0.0;
  for (size_t i = 0; i < work->nodes; ++i) {
    crpx_node_id b = work->postorder[i];
    shiva_node *node = &work->node[b];
    crpx_node_id c = crpx_tree_first_child(work->tree, b);
    if (!node->observed || c == CRPX_NODE_NONE) continue;
    double mean = 0.0, variance = 0.0;
    for (; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(work->tree, c)) {
      const shiva_node *child = &work->node[c];
      if (!child->observed) continue;
      const double child_variance = child->variance + child->rate * child->weight;
      if (!(child_variance > 0.0) || !isfinite(child_variance)) return false;
      if (variance == 0.0) {
        mean = child->mean;
        variance = child_variance;
        continue;
      }
      const double total = variance + child_variance;
      const double difference = child->mean - mean;
      *log_variance += log(total);
      *contrast_square += difference * (difference / total);
      const double fraction = variance / total;
      mean += fraction * difference;
      variance = fraction * child_variance;
    }
    node->mean = mean;
    node->variance = variance;
  }
  return isfinite(*log_variance) && isfinite(*contrast_square);
}

static double null_profile(shiva_workspace *work, double alpha, double *intercept, double *rate)
{
  set_alpha(work, alpha);
  for (size_t i = 0; i < work->nodes; ++i) {
    work->node[i].mean = work->node[i].response;
    work->node[i].variance = 0.0;
    work->node[i].rate = 1.0;
  }
  double log_variance, contrast_square;
  if (!prune(work, &log_variance, &contrast_square)) return INFINITY;
  const shiva_node *root = &work->node[work->root];
  *rate = contrast_square / (double)work->tips;
  *intercept = root->mean;
  if (!(*rate > 0.0) || !(root->variance > 0.0)) return INFINITY;
  return 0.5 * ((double)work->tips * (log_two_pi + 1.0 + log(*rate)) + log_variance + log(root->variance));
}

static double fit_alpha(shiva_workspace *work, bool *boundary)
{
  /* Profile homogeneous OU once. Scale-free grid bounds are in units of tree height. */
  const double lower = log(1e-6), upper = log(32.0);
  const size_t intervals = 32;
  const double spacing = (upper - lower) / (double)intervals;
  double best_log = lower, best_value = INFINITY, intercept, rate;
  for (size_t i = 0; i <= intervals; ++i) {
    double point = lower + (double)i * spacing;
    const double value = null_profile(work, exp(point), &intercept, &rate);
    if (value < best_value) {
      best_value = value;
      best_log = point;
    }
  }
  double low = fmax(lower, best_log - spacing), high = fmin(upper, best_log + spacing);
  for (size_t i = 0; i < 38; ++i) {
    const double left = low + (high - low) / 3.0, right = high - (high - low) / 3.0;
    const double f_left = null_profile(work, exp(left), &intercept, &rate);
    const double f_right = null_profile(work, exp(right), &intercept, &rate);
    if (f_left < best_value) {
      best_value = f_left;
      best_log = left;
    }
    if (f_right < best_value) {
      best_value = f_right;
      best_log = right;
    }
    if (f_left <= f_right) high = right;
    else low = left;
  }
  *boundary = best_log - lower < 1e-5 || upper - best_log < 1e-5;
  return exp(best_log);
}

/* Holding the null variance as a scale keeps signed diffusion changes and the
 * optimiser's step sizes well behaved across trait and time units. Bounds on
 * each inherited positive regime also regularise variance-collapse solutions. */
static const double rate_minimum = 1e-4;
static const double rate_maximum = 1e4;

static double likelihood(shiva_workspace *work, const shiva_parameter *parameter)
{
  for (size_t i = 0; i < work->nodes; ++i) {
    const crpx_node_id b = work->preorder[i];
    shiva_node *node = &work->node[b];
    const crpx_node_id parent = crpx_tree_parent(work->tree, b);
    node->path_mean = parameter[b].beta;
    if (parent == CRPX_NODE_NONE) node->rate = exp(parameter[b].gamma);
    else {
      node->path_mean += work->node[parent].path_mean;
      node->rate = work->node[parent].rate + parameter[b].gamma;
    }
    if (!isfinite(node->path_mean) || !(node->rate >= rate_minimum && node->rate <= rate_maximum)) return INFINITY;
    node->mean = node->response - node->path_mean;
    node->variance = 0.0;
  }
  double log_variance, contrast_square;
  if (!prune(work, &log_variance, &contrast_square)) return INFINITY;
  const shiva_node *root = &work->node[work->root];
  if (!(root->variance > 0.0)) return INFINITY;
  return 0.5 * ((double)work->tips * log_two_pi + log_variance + log(root->variance) +
                contrast_square + root->mean * (root->mean / root->variance));
}

static void gradients(shiva_workspace *work)
{
  shiva_node *root = &work->node[work->root];
  root->mean_gradient = root->mean / root->variance;
  root->variance_gradient = 0.5 * (1.0 - root->mean * root->mean_gradient) / root->variance;
  for (size_t i = 0; i < work->nodes; ++i) {
    const crpx_node_id b = work->preorder[i];
    const shiva_node *node = &work->node[b];
    if (!node->observed) continue;
    for (crpx_node_id c = crpx_tree_first_child(work->tree, b); c != CRPX_NODE_NONE;
         c = crpx_tree_next_sibling(work->tree, c)) {
      shiva_node *child = &work->node[c];
      if (!child->observed) continue;
      /* Derivatives of both the merged normal and its normalising constant
       * walk down the tree. The derivative of child variance is also the
       * derivative of its incoming branch's innovation variance. */
      const double variance = child->variance + child->rate * child->weight;
      const double fraction = node->variance / variance;
      const double difference = (child->mean - node->mean) / variance;
      child->mean_gradient = difference + node->mean_gradient * fraction;
      child->variance_gradient = (0.5 * (1.0 - fraction) / variance - 0.5 * difference * difference) +
        fraction * (node->variance_gradient * fraction - node->mean_gradient * difference);
    }
  }
  for (size_t i = 0; i < work->nodes; ++i) {
    const crpx_node_id b = work->postorder[i];
    const shiva_node *node = &work->node[b];
    double beta = 0.0, gamma = 0.0;
    if (node->observed) {
      beta = -node->mean_gradient;
      gamma = node->variance_gradient * node->weight;
      const crpx_node_id first = crpx_tree_first_child(work->tree, b);
      if (first != CRPX_NODE_NONE) {
        beta = 0.0;
        for (crpx_node_id c = first; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling(work->tree, c)) {
          beta += work->gradient[c].beta;
          gamma += work->gradient[c].gamma;
        }
      }
    }
    work->gradient[b] = (shiva_parameter){ beta, gamma };
  }
  work->gradient[work->root].gamma *= root->rate;
}

static double penalty(const shiva_workspace *work, const shiva_parameter *parameter, double beta, double gamma)
{
  double total = 0.0;
  for (size_t b = 0; b < work->nodes; ++b) if (b != work->root)
    total += beta * fabs(parameter[b].beta) + gamma * fabs(parameter[b].gamma);
  return total;
}

static double shrink(double value, double threshold)
{
  return copysign(fmax(0.0, fabs(value) - threshold), value);
}

static double update(shiva_workspace *work, double f, double beta, double gamma, bool mean_block, double *step)
{
  gradients(work);
  const double old_loss = f + penalty(work, work->current, beta, gamma);
  double trial_step = fmin(4.0, *step * 1.35);
  for (int attempt = 0; attempt < 60; ++attempt, trial_step *= 0.5) {
    double linear = 0.0, squared = 0.0;
    for (size_t b = 0; b < work->nodes; ++b) {
      const shiva_node *node = &work->node[b];
      const bool root = b == work->root;
      double delta = 0.0;
      double gradient = mean_block ? work->gradient[b].beta : work->gradient[b].gamma;
      work->trial[b] = work->current[b];
      if (root || (mean_block ? node->fit_optimum : node->fit_variance)) {
        if (mean_block) {
          double value = work->current[b].beta - trial_step * gradient;
          work->trial[b].beta = root ? value : shrink(value, trial_step * beta);
          delta = work->trial[b].beta - work->current[b].beta;
        } else {
          double value = work->current[b].gamma - trial_step * gradient;
          work->trial[b].gamma = root ? value : shrink(value, trial_step * gamma);
          delta = work->trial[b].gamma - work->current[b].gamma;
        }
      }
      linear += delta * gradient;
      squared += delta * delta;
    }

    const double trial = likelihood(work, work->trial);
    const double rounding = 16.0 * DBL_EPSILON * fmax(1.0, fabs(old_loss));
    if (isfinite(trial) && trial <= f + linear + 0.5 * (squared / trial_step) + rounding &&
        trial + penalty(work, work->trial, beta, gamma) <= old_loss + rounding) {
      memcpy(work->current, work->trial, work->nodes * sizeof(*work->current));
      *step = trial_step;
      return trial;
    }
  }
  /* Rejected trials overwrite the traversal scratch. Restore the accepted point. */
  *step = fmax(DBL_EPSILON, trial_step);
  return likelihood(work, work->current);
}

typedef struct {
  double nll;
  bool converged;
  size_t iterations;
} shiva_fit;

static shiva_fit optimise(shiva_workspace *work, double beta, double gamma, size_t limit, double tolerance)
{
  double f = likelihood(work, work->current);
  if (!isfinite(f)) return (shiva_fit){ f, false, 0 };
  double objective = f + penalty(work, work->current, beta, gamma);
  double mean_step = 0.25, variance_step = 0.25;
  for (size_t i = 0; i < limit; ++i) {
    f = update(work, f, beta, gamma, true, &mean_step);
    f = update(work, f, beta, gamma, false, &variance_step);
    const double next = f + penalty(work, work->current, beta, gamma);
    /* The update is constrained by inherited rates. An extremely small step
     * alone does not distinguish convergence from a blocked search direction. */
    if (fabs(objective - next) <= tolerance * fmax(1.0, fabs(objective))) {
      const bool stalled = mean_step < sqrt(DBL_EPSILON) || variance_step < sqrt(DBL_EPSILON);
      return (shiva_fit){ f, !stalled, i + 1 };
    }
    objective = next;
  }
  return (shiva_fit){ f, false, limit };
}

static void reset(shiva_workspace *work, double intercept)
{
  for (size_t b = 0; b < work->nodes; ++b) {
    work->current[b] = (shiva_parameter){ 0.0, 0.0 };
    work->node[b].fit_optimum = work->node[b].observed > 0 && work->node[b].observed < work->tips;
    work->node[b].fit_variance = b != work->root && work->node[b].observed > 0;
  }
  work->current[work->root].beta = intercept;
}

static size_t selected_parameters(const shiva_workspace *work, bool alpha_fitted)
{
  size_t count = alpha_fitted ? 3 : 2;
  for (size_t b = 0; b < work->nodes; ++b) if (b != work->root) {
    if (work->current[b].beta != 0.0) ++count;
    if (work->current[b].gamma != 0.0) ++count;
  }
  return count;
}

static bool canonicalise_mean(shiva_workspace *work)
{
  /* Descendant indicators form a laminar family. A shifted branch with no
   * exclusive tip is represented by its selected descendants and can be
   * removed without changing fitted means. The intercept remains unpenalised. */
  const crpx_node_id root = work->root;
  for (size_t i = 0; i < work->nodes; ++i) work->node[i].mean_gradient = 0.0;
  for (size_t i = 0; i < work->nodes; ++i) {
    const crpx_node_id b = work->preorder[i];
    shiva_node *node = &work->node[b];
    const crpx_node_id parent = crpx_tree_parent(work->tree, b);
    node->owner = (b == root || work->current[b].beta != 0.0) ? b : work->node[parent].owner;
    if (node->observed && crpx_tree_first_child(work->tree, b) == CRPX_NODE_NONE)
      work->node[node->owner].mean_gradient += 1.0;
  }
  bool ambiguous = false;
  for (size_t i = 0; i < work->nodes; ++i) {
    const crpx_node_id b = work->preorder[i];
    shiva_node *node = &work->node[b];
    node->path_mean = 0.0;
    if (b == root) continue;
    const crpx_node_id parent = crpx_tree_parent(work->tree, b);
    node->path_mean = work->node[parent].path_mean;
    if (work->current[b].beta == 0.0) continue;
    if (node->mean_gradient == 0.0) {
      node->path_mean += work->current[b].beta;
      work->current[b].beta = 0.0;
      ambiguous = true;
    } else {
      work->current[b].beta += node->path_mean;
      node->path_mean = 0.0;
    }
  }
  if (work->node[root].mean_gradient == 0.0) {
    double offset = 0.0;
    for (size_t i = 0; i < work->nodes; ++i) {
      const crpx_node_id b = work->preorder[i];
      const crpx_node_id parent = crpx_tree_parent(work->tree, b);
      work->node[b].owner = b == root ? root : work->node[parent].owner;
      if (work->current[b].beta != 0.0 && b != root && work->node[b].owner == root) {
        if (offset == 0.0) offset = work->current[b].beta;
        work->current[b].beta -= offset;
        work->node[b].owner = b;
      }
    }
    work->current[root].beta += offset;
    ambiguous = true;
  }
  return ambiguous;
}

static void freeze_support(shiva_workspace *work)
{
  for (size_t b = 0; b < work->nodes; ++b) if (b != work->root) {
    work->node[b].fit_optimum = work->current[b].beta != 0.0;
    work->node[b].fit_variance = work->current[b].gamma != 0.0;
  }
}

static bool variance_ambiguity(const shiva_workspace *work)
{
  /* If every observed root clade shifts immediately, root diffusion and
   * those shifts are interchangeable. Also flag terminal mean/variance
   * combinations with only one supporting observation. */
  bool all = true;
  for (crpx_node_id child = crpx_tree_first_child(work->tree, work->root); child != CRPX_NODE_NONE;
       child = crpx_tree_next_sibling(work->tree, child)) {
    if (work->node[child].observed && work->current[child].gamma == 0.0) all = false;
  }
  if (all) return true;
  for (size_t b = 0; b < work->nodes; ++b) if (b != work->root) {
    if (work->node[b].observed == 1 && work->current[b].gamma != 0.0 && work->current[b].beta != 0.0) return true;
  }
  return false;
}

typedef struct {
  crpx_node_id branch;
  bool mean;
  double score;
} shift_candidate;

static void shortlist(shift_candidate *candidates, size_t capacity, shift_candidate candidate)
{
  for (size_t i = 0; i < capacity; ++i) if (candidate.score > candidates[i].score) {
    shift_candidate displaced = candidates[i];
    candidates[i] = candidate;
    candidate = displaced;
  }
}

static void refine_support(shiva_workspace *work, bool auto_beta, bool auto_gamma, bool alpha_fitted,
                           size_t limit, double tolerance, shiva_fit *best_fit, size_t *best_count,
                           double *best_bic, bool *ambiguous)
{
  /* Revisit scores after refitting a support. A strong optimum shift can
   * conceal a variance shift in residuals from the no-shift model. Try a
   * short list of the remaining score directions and retain BIC improvements. */
  const double log_tips = log((double)work->tips);
  for (size_t addition = 0; addition < 2 && *best_count + 1 < work->tips; ++addition) {
    memcpy(work->current, work->best, work->nodes * sizeof(*work->current));
    bool mean_present = false, variance_present = false;
    for (size_t b = 0; b < work->nodes; ++b) if (b != work->root) {
      mean_present |= work->current[b].beta != 0.0;
      variance_present |= work->current[b].gamma != 0.0;
    }
    if (!(auto_beta && !mean_present) && !(auto_gamma && !variance_present)) return;
    if (!isfinite(likelihood(work, work->current))) return;
    gradients(work);
    shift_candidate candidates[8] = {0};
    for (size_t b = 0; b < work->nodes; ++b) if (b != work->root && work->node[b].observed) {
      const shiva_parameter parameter = work->current[b];
      if (auto_beta && !mean_present && parameter.beta == 0.0 && work->node[b].observed < work->tips)
        shortlist(candidates, 4, (shift_candidate){ (crpx_node_id)b, true, fabs(work->gradient[b].beta) });
      if (auto_gamma && !variance_present && parameter.gamma == 0.0)
        shortlist(candidates + 4, 4, (shift_candidate){ (crpx_node_id)b, false, fabs(work->gradient[b].gamma) });
    }

    bool improved = false;
    for (size_t i = 0; i < sizeof(candidates) / sizeof(*candidates); ++i) {
      const shift_candidate candidate = candidates[i];
      if (!(candidate.score > 0.0)) continue;
      memcpy(work->current, work->best, work->nodes * sizeof(*work->current));
      freeze_support(work);
      shiva_node *node = &work->node[candidate.branch];
      if (candidate.mean) node->fit_optimum = true;
      else node->fit_variance = true;
      shiva_fit fit = optimise(work, 0.0, 0.0, limit, tolerance);
      const bool mean_ambiguous = canonicalise_mean(work);
      const size_t count = selected_parameters(work, alpha_fitted);
      const double bic = 2.0 * fit.nll + (double)count * log_tips;
      if (isfinite(bic) && bic < *best_bic - tolerance * fmax(1.0, fabs(*best_bic))) {
        fit.iterations += best_fit->iterations;
        *best_fit = fit;
        *best_count = count;
        *best_bic = bic;
        *ambiguous = mean_ambiguous || variance_ambiguity(work);
        memcpy(work->best, work->current, work->nodes * sizeof(*work->best));
        improved = true;
        break;
      }
    }
    if (!improved) return;
  }
}

void bt_shiva_free(bt_shiva_result *result)
{
  if (!result) return;
  free(result->optimum_shift);
  free(result->variance_shift);
  free(result->edge_optimum);
  free(result->edge_variance);
  free(result);
}

static crpx_status package_result(shiva_workspace *work, const shiva_fit *fit, size_t parameters, bool ambiguous,
                                  bool alpha_boundary, double beta, double gamma, bt_shiva_result **out)
{
  bt_shiva_result *result = calloc(1, sizeof(*result));
  if (!result) return CRPX_ERROR_ALLOCATION;
  const size_t n = work->nodes;
  result->optimum_shift = calloc(n, sizeof(*result->optimum_shift));
  result->variance_shift = calloc(n, sizeof(*result->variance_shift));
  result->edge_optimum = calloc(n, sizeof(*result->edge_optimum));
  result->edge_variance = calloc(n, sizeof(*result->edge_variance));
  if (!result->optimum_shift || !result->variance_shift || !result->edge_optimum || !result->edge_variance) {
    bt_shiva_free(result);
    return CRPX_ERROR_ALLOCATION;
  }

  const double variance_unit = work->rate_scale * (work->scale / sqrt(work->height)) *
    (work->scale / sqrt(work->height));
  result->nodes = n;
  result->tips = work->tips;
  result->parameters = parameters;
  result->iterations = fit->iterations;
  result->alpha = work->alpha / work->height;
  result->root_mean = work->centre + work->best[work->root].beta * work->scale;
  result->sigma2 = exp(work->best[work->root].gamma) * variance_unit;
  result->log_likelihood = -fit->nll - (double)work->tips * log(work->scale);
  result->bic = -2.0 * result->log_likelihood + (double)parameters * log((double)work->tips);
  result->optimum_penalty = beta / work->scale;
  result->variance_penalty = gamma / variance_unit;
  if (alpha_boundary) result->flags |= BT_FIT_BOUNDARY;
  if (ambiguous || parameters >= work->tips) result->flags |= BT_FIT_NONIDENTIFIABLE;
  if (!fit->converged) result->flags |= BT_FIT_LIMIT;

  for (size_t i = 0; i < n; ++i) {
    crpx_node_id b = work->preorder[i];
    const crpx_node_id parent = crpx_tree_parent(work->tree, b);
    if (parent == CRPX_NODE_NONE) {
      result->edge_optimum[b] = result->root_mean;
      result->edge_variance[b] = result->sigma2;
    } else {
      const double remaining = 1.0 - work->node[parent].depth;
      const double attenuation = -expm1(-work->alpha * remaining);
      result->optimum_shift[b] = work->best[b].beta == 0.0 ? 0.0 : work->scale * work->best[b].beta / attenuation;
      result->variance_shift[b] = variance_unit * work->best[b].gamma;
      result->edge_optimum[b] = result->edge_optimum[parent] + result->optimum_shift[b];
      result->edge_variance[b] = result->edge_variance[parent] + result->variance_shift[b];
    }
    if (!isfinite(result->edge_optimum[b]) || !isfinite(result->edge_variance[b])) {
      bt_shiva_free(result);
      return CRPX_ERROR_OVERFLOW;
    }
    const double ratio = result->edge_variance[b] / variance_unit;
    if (ratio <= 1.0001 * rate_minimum || ratio >= 0.9999 * rate_maximum) result->flags |= BT_FIT_BOUNDARY;
  }
  if (!(result->sigma2 > 0.0) || !isfinite(result->alpha) || !isfinite(result->bic) ||
      !isfinite(result->root_mean) || !isfinite(result->optimum_penalty) || !isfinite(result->variance_penalty)) {
    bt_shiva_free(result);
    return CRPX_ERROR_OVERFLOW;
  }
  *out = result;
  return CRPX_OK;
}

crpx_status bt_shiva_fit(const crpx_tree *tree, const double *values, const bt_shiva_options *options,
                        bt_shiva_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  const bt_shiva_options defaults = { .alpha = NAN, .optimum_penalty = NAN, .variance_penalty = NAN };
  if (!options) options = &defaults;
  const bool profile = isnan(options->alpha), auto_beta = isnan(options->optimum_penalty),
    auto_gamma = isnan(options->variance_penalty);
  if (!tree || !values || (!profile && (!isfinite(options->alpha) || options->alpha <= 0.0)) ||
      (!auto_beta && (!isfinite(options->optimum_penalty) || options->optimum_penalty < 0.0)) ||
      (!auto_gamma && (!isfinite(options->variance_penalty) || options->variance_penalty < 0.0)) ||
      !isfinite(options->tolerance) || options->tolerance < 0.0) return CRPX_ERROR_INVALID_ARGUMENT;
  const size_t limit = options->max_iterations ? options->max_iterations : 180;
  const double tolerance = options->tolerance > 0.0 ? options->tolerance : 1e-8;
  shiva_workspace work = {0};
  crpx_status status = workspace_prepare(&work, tree, values);
  if (status != CRPX_OK) goto done;

  bool boundary = false;
  const double alpha = profile ? fit_alpha(&work, &boundary) : options->alpha * work.height;
  if (!(alpha > 0.0) || !isfinite(alpha)) { status = CRPX_ERROR_OUT_OF_RANGE; goto done; }
  double intercept, rate;
  const double null_nll = null_profile(&work, alpha, &intercept, &rate);
  if (!isfinite(null_nll)) { status = CRPX_ERROR_CONVERGENCE; goto done; }
  work.rate_scale = rate;
  for (size_t b = 0; b < work.nodes; ++b) work.node[b].weight *= rate;
  reset(&work, intercept);
  if (!isfinite(likelihood(&work, work.current))) { status = CRPX_ERROR_CONVERGENCE; goto done; }
  gradients(&work);

  const double variance_unit = rate * (work.scale / sqrt(work.height)) * (work.scale / sqrt(work.height));
  if (!(variance_unit > 0.0) || !isfinite(variance_unit)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  double beta_max = 0.0, gamma_max = 0.0;
  for (size_t b = 0; b < work.nodes; ++b) {
    if (work.node[b].fit_optimum) beta_max = fmax(beta_max, fabs(work.gradient[b].beta));
    if (work.node[b].fit_variance) gamma_max = fmax(gamma_max, fabs(work.gradient[b].gamma));
  }
  /* Include several points near the first entry of a shift. Profiling the
   * diffusion scale can change support rapidly below this first knot. */
  const double factors[] = {128.0, 1.01, 0.99, 0.96, 0.90, 0.75, 0.46, 0.18, 0.065};
  const size_t lengths = sizeof(factors) / sizeof(*factors);
  const double log_tips = log((double)work.tips);
  double best_bic = INFINITY, beta = 0.0, gamma = 0.0;
  shiva_fit best_fit = {0};
  size_t best_count = 0;
  bool ambiguous = false;
  for (size_t i = 0; i < (auto_beta ? lengths : 1); ++i) {
    const double beta_value = auto_beta ? beta_max * factors[i] : options->optimum_penalty * work.scale;
    for (size_t j = 0; j < (auto_gamma ? lengths : 1); ++j) {
      const double gamma_value = auto_gamma ? gamma_max * factors[j] : options->variance_penalty * variance_unit;
      reset(&work, intercept);
      const shiva_fit sparse = optimise(&work, beta_value, gamma_value, limit, tolerance);
      if (!isfinite(sparse.nll)) continue;
      const bool mean_ambiguous = canonicalise_mean(&work);
      freeze_support(&work);
      size_t count = selected_parameters(&work, profile);
      if ((auto_beta || auto_gamma) && count >= work.tips && count > (profile ? 3u : 2u)) continue;
      shiva_fit refit = count > (profile ? 3u : 2u) ? optimise(&work, 0.0, 0.0, limit, tolerance) : sparse;
      if (!isfinite(refit.nll)) continue;
      if (count > (profile ? 3u : 2u)) refit.iterations += sparse.iterations;
      refit.converged = refit.converged && sparse.converged;
      count = selected_parameters(&work, profile);
      const double bic = 2.0 * refit.nll + (double)count * log_tips;
      if (bic < best_bic) {
        best_bic = bic;
        best_fit = refit;
        best_count = count;
        beta = beta_value;
        gamma = gamma_value;
        ambiguous = mean_ambiguous || variance_ambiguity(&work);
        memcpy(work.best, work.current, work.nodes * sizeof(*work.best));
      }
    }
  }
  if (best_count && (auto_beta || auto_gamma))
    refine_support(&work, auto_beta, auto_gamma, profile, limit, tolerance, &best_fit, &best_count,
                   &best_bic, &ambiguous);
  status = best_count ? package_result(&work, &best_fit, best_count, ambiguous, boundary, beta, gamma, out) :
    CRPX_ERROR_CONVERGENCE;
done:
  workspace_free(&work);
  return status;
}
