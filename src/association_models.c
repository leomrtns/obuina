/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <curupixa/character_data.h>
#include <curupixa/likelihood.h>
#include <curupixa/substitution_model.h>
#include <curupixa/minimiser_simplex.h>
#include <curupixa/phylogenetic_regression.h>
#include <curupixa/reconstruction.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void bt_logistic_free(bt_logistic_result *r)
{
  if (!r) return;
  free(r->coefficients); free(r->probabilities); free(r->latent); free(r);
}

crpx_status bt_phylo_logistic(const crpx_tree *tree, const double *response, const double *predictors,
                             size_t columns, const bt_association_options *supplied, bt_logistic_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!tree || !response || !predictors || !columns || columns == SIZE_MAX) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_association_options defaults = bt_association_options_default();
  const bt_association_options *o = supplied ? supplied : &defaults;
  if (!(o->random_variance > 0) || !isfinite(o->random_variance) || !isfinite(o->lambda) ||
      o->lambda < 0 || o->lambda > 1 || !(o->tolerance > 0) || !isfinite(o->tolerance) || !o->max_iterations)
    return CRPX_ERROR_INVALID_ARGUMENT;
  size_t n = crpx_tree_node_count(tree), p = columns + 1, used = 0;
  if (!n || p > SIZE_MAX / n || n * p > SIZE_MAX / sizeof(double)) return CRPX_ERROR_OVERFLOW;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return status;
  crpx_node_id *tips = malloc(n * sizeof(*tips));
  uint8_t *y = malloc(n);
  double *design = malloc(n * p * sizeof(double));
  crpx_covariance *covariance = NULL;
  crpx_regression_workspace *workspace = NULL;
  crpx_logistic_result *fit = NULL;
  bt_logistic_result *r = NULL;
  if (!tips || !y || !design) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t v = 0; v < n; ++v) {
    if (crpx_tree_first_child(tree, (crpx_node_id)v) != CRPX_NODE_NONE) continue;
    bool missing = isnan(response[v]);
    if (!missing && response[v] != 0 && response[v] != 1) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    for (size_t j = 0; j < columns; ++j) {
      double x = predictors[v * columns + j];
      if (isinf(x)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      missing |= isnan(x);
    }
    if (missing) continue;
    tips[used] = (crpx_node_id)v; y[used] = (uint8_t)response[v]; design[used * p] = 1;
    memcpy(design + used * p + 1, predictors + v * columns, columns * sizeof(double));
    ++used;
  }
  if (used <= p) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  crpx_trait_covariance_options covariance_options;
  crpx_trait_covariance_options_init(&covariance_options);
  covariance_options.lambda = o->lambda;
  status = crpx_phylogenetic_covariance(tree, tips, used, &covariance_options, &covariance);
  if (status != CRPX_OK) goto done;
  /* Scaling a retained Cholesky factor is equivalent to scaling its covariance,
   * and avoids constructing a second dense matrix merely to multiply it. */
  double scale = sqrt(o->random_variance);
  for (size_t i = 0; i < used * used; ++i) {
    covariance->lower[i] *= scale;
    if (!isfinite(covariance->lower[i])) { status = CRPX_ERROR_OVERFLOW; goto done; }
  }
  covariance->log_determinant += used * log(o->random_variance);
  status = crpx_regression_workspace_new(&workspace);
  if (status == CRPX_OK) status = crpx_logistic_mixed_fit(covariance, design, p, y,
    o->tolerance, o->max_iterations, workspace, &fit);
  if (status != CRPX_OK) goto done;
  r = calloc(1, sizeof(*r));
  if (!r) { status = CRPX_ERROR_ALLOCATION; goto done; }
  r->probabilities = malloc(n * sizeof(double)); r->latent = malloc(n * sizeof(double));
  if (!r->probabilities || !r->latent) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t i = 0; i < n; ++i) r->probabilities[i] = r->latent[i] = NAN;
  for (size_t i = 0; i < used; ++i) {
    r->probabilities[tips[i]] = fit->probabilities[i]; r->latent[tips[i]] = fit->latent[i];
  }
  r->tips = used; r->parameters = p; r->iterations = fit->iterations;
  r->score = fit->coefficients[1];
  r->log_penalised_likelihood = fit->log_penalised_likelihood;
  r->coefficients = fit->coefficients; fit->coefficients = NULL;
  *out = r; r = NULL;
done:
  free(tips); free(y); free(design); crpx_covariance_free(covariance);
  crpx_regression_workspace_free(workspace); crpx_logistic_result_free(fit); bt_logistic_free(r);
  return status;
}

typedef struct {
  crpx_tree *tree;
  crpx_character_data *data;
  crpx_likelihood_binding *binding;
  crpx_likelihood_workspace *workspace;
  size_t nodes, tips;
  double mean_edge, *lengths, *scaled_lengths, roots[4];
  bool binary, independent;
} trait_likelihood;

static void likelihood_free(trait_likelihood *w)
{
  crpx_likelihood_binding_free(w->binding); crpx_likelihood_workspace_free(w->workspace);
  crpx_character_data_free(w->data); crpx_tree_free(w->tree);
  free(w->lengths); free(w->scaled_lengths);
}

static crpx_status likelihood_prepare(const crpx_tree *tree, const double *x, const double *y,
                                      const double *roots, trait_likelihood *w)
{
  if (!tree || !x) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  w->nodes = crpx_tree_node_count(tree); w->tips = crpx_tree_leaf_count(tree); w->binary = y == NULL;
  size_t k = y ? 4 : 2, n = w->nodes, t = w->tips;
  if (!t || n < 2) return CRPX_ERROR_INVALID_ARGUMENT;
  if (t > SIZE_MAX / k / sizeof(double) || t > SIZE_MAX / sizeof(char *) || n > SIZE_MAX / sizeof(double))
    return CRPX_ERROR_OVERFLOW;
  const char **names = malloc(t * sizeof(*names));
  double *observations = malloc(t * k * sizeof(*observations));
  w->lengths = calloc(n, sizeof(double)); w->scaled_lengths = calloc(n, sizeof(double));
  if (!names || !observations || !w->lengths || !w->scaled_lengths) { status = CRPX_ERROR_ALLOCATION; goto done; }
  status = crpx_tree_clone(tree, &w->tree);
  if (status != CRPX_OK) goto done;
  size_t used = 0;
  long double length_sum = 0;
  for (size_t i = 0; i < n; ++i) {
    if ((crpx_node_id)i != crpx_tree_root(tree)) {
      (void)crpx_tree_branch_length(tree, (crpx_node_id)i, w->lengths + i);
      length_sum += w->lengths[i];
    }
    if (crpx_tree_first_child(tree, (crpx_node_id)i) != CRPX_NODE_NONE) continue;
    if ((x[i] != 0 && x[i] != 1 && !isnan(x[i])) ||
        (y && y[i] != 0 && y[i] != 1 && !isnan(y[i]))) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    char label[32]; snprintf(label, sizeof(label), "%zu", i);
    status = crpx_tree_set_label(w->tree, (crpx_node_id)i, label);
    if (status != CRPX_OK) goto done;
    names[used] = crpx_tree_label(w->tree, (crpx_node_id)i);
    for (size_t state = 0; state < k; ++state) {
      size_t first = y ? state / 2 : state, second = state % 2;
      observations[used * k + state] = (isnan(x[i]) || x[i] == first) && (!y || isnan(y[i]) || y[i] == second);
    }
    ++used;
  }
  w->mean_edge = (double)(length_sum / (n - 1));
  if (!(w->mean_edge > 0) || !isfinite(w->mean_edge)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  if (roots) memcpy(w->roots, roots, sizeof(w->roots));
  status = crpx_character_data_from_tip_likelihoods(names, t, 1, k, observations, NULL, false, &w->data);
  if (status == CRPX_OK) status = crpx_likelihood_workspace_new(&w->workspace);
  if (status == CRPX_OK) status = crpx_likelihood_binding_new(w->tree, w->data, &w->binding);
done:
  free(names); free(observations);
  return status;
}

static void independent_rates(const double parameters[4], double rates[8])
{
  rates[0] = rates[5] = parameters[2]; rates[2] = rates[7] = parameters[3];
  rates[1] = rates[3] = parameters[0]; rates[4] = rates[6] = parameters[1];
}

static crpx_status evaluate_rates(trait_likelihood *w, const double *rates, double *log_likelihood)
{
  crpx_substitution_model *model = NULL;
  crpx_likelihood_options options;
  crpx_likelihood_options_init(&options);
  crpx_status status;
  if (w->binary) {
    /* F81's unit expected-exit-rate normalisation is undone explicitly. */
    long double sum = (long double)rates[0] + rates[1];
    double frequencies[2] = { (double)(rates[1] / sum), (double)(rates[0] / sum) };
    double scale = 2 * frequencies[0] * rates[0];
    status = crpx_substitution_model_f81(2, frequencies, &model);
    for (size_t i = 0; i < w->nodes; ++i) {
      long double length = (long double)scale * w->lengths[i];
      w->scaled_lengths[i] = length > DBL_MAX ? DBL_MAX : (double)length;
    }
    options.edge_values = w->scaled_lengths; options.edge_count = w->nodes;
  } else status = crpx_substitution_model_binary_pair(rates, w->roots, &model);
  if (status == CRPX_OK) status = crpx_likelihood_evaluate_prepared(w->binding, model, &options,
    w->workspace, log_likelihood);
  crpx_substitution_model_free(model);
  return status;
}

/* Optimise dimensionless log rates, so changing the tree's length unit does
 * not change the search geometry. Explicit finite bounds avoid an unbounded
 * rate search on likelihood plateaux; boundary fits are marked in the result. */
static crpx_status rate_objective(const double *point, size_t count, void *data, double *value)
{
  trait_likelihood *w = data;
  double parameters[8], rates[8];
  long double penalty = 0;
  for (size_t i = 0; i < count; ++i) {
    if (!isfinite(point[i])) return CRPX_ERROR_INVALID_ARGUMENT;
    if (point[i] < -16) penalty += (-16 - point[i]) * (-16 - point[i]);
    if (point[i] > 8) penalty += (point[i] - 8) * (point[i] - 8);
    parameters[i] = exp(fmax(-16, fmin(8, point[i]))) / w->mean_edge;
    if (!isfinite(parameters[i]) || parameters[i] <= 0) return CRPX_ERROR_OVERFLOW;
  }
  if (w->independent) independent_rates(parameters, rates);
  else memcpy(rates, parameters, count * sizeof(double));
  double ll;
  crpx_status status = evaluate_rates(w, rates, &ll);
  if (status != CRPX_OK) return status;
  /* Impossible observations have a defined likelihood zero. Keep them out of
   * the optimum without sending a non-finite objective into the minimiser. */
  *value = isfinite(ll) ? -ll + (double)fminl(penalty * 1e6L, 1e90L) : 1e100;
  return CRPX_OK;
}

static crpx_status optimise_rates(trait_likelihood *w, const bt_association_options *o,
                                  const double *initial_rates, double *rates, double *ll, unsigned *flags)
{
  if (!(o->tolerance > 0) || !isfinite(o->tolerance) || !o->max_iterations) return CRPX_ERROR_INVALID_ARGUMENT;
  size_t dimensions = w->binary ? 2 : w->independent ? 4 : 8;
  double best = INFINITY, best_point[8] = {0};
  bool converged = false;
  for (size_t start = 0; start < 3; ++start) {
    double point[8], step[8];
    for (size_t j = 0; j < dimensions; ++j) {
      point[j] = initial_rates ? log(initial_rates[j] * w->mean_edge) : 0;
      point[j] = fmax(-15.5, fmin(7.5, point[j] + (double)start - 1));
      step[j] = .5;
    }
    crpx_simplex *simplex = NULL;
    size_t iterations = 0;
    crpx_status status = crpx_simplex_new(dimensions, rate_objective, w, &simplex);
    if (status == CRPX_OK) status = crpx_simplex_initialise(simplex, point, step);
    if (status == CRPX_OK) status = crpx_simplex_run(simplex, o->max_iterations, sqrt(o->tolerance),
      o->tolerance, &iterations);
    if (status != CRPX_OK && status != CRPX_ERROR_CONVERGENCE) { crpx_simplex_free(simplex); return status; }
    double objective = crpx_simplex_best_value(simplex);
    if (objective < best) {
      best = objective; memcpy(best_point, crpx_simplex_best_point(simplex), dimensions * sizeof(double));
      converged = status == CRPX_OK;
    }
    crpx_simplex_free(simplex);
  }
  double parameters[8];
  for (size_t j = 0; j < dimensions; ++j) {
    parameters[j] = exp(fmax(-16, fmin(8, best_point[j]))) / w->mean_edge;
    if (best_point[j] < -15.99 || best_point[j] > 7.99) *flags |= BT_FIT_BOUNDARY;
  }
  if (!converged) *flags |= BT_FIT_LIMIT;
  if (w->independent) independent_rates(parameters, rates);
  else memcpy(rates, parameters, dimensions * sizeof(double));
  return evaluate_rates(w, rates, ll);
}

crpx_status bt_binary_fit(const crpx_tree *tree, const double *values,
                          const bt_association_options *supplied, bt_binary_model *out)
{
  if (!out || !tree || !values) return CRPX_ERROR_INVALID_ARGUMENT;
  bool zero = false, one = false;
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i)
    if (crpx_tree_first_child(tree, (crpx_node_id)i) == CRPX_NODE_NONE) {
      zero |= values[i] == 0; one |= values[i] == 1;
    }
  if (!zero || !one) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_association_options defaults = bt_association_options_default();
  trait_likelihood w = {0};
  bt_binary_model result = {0};
  crpx_status status = likelihood_prepare(tree, values, NULL, NULL, &w);
  double rates[2];
  if (status == CRPX_OK) status = optimise_rates(&w, supplied ? supplied : &defaults, NULL, rates,
    &result.log_likelihood, &result.flags);
  if (status == CRPX_OK) {
    result.gain = rates[0]; result.loss = rates[1];
    result.root_probability = (double)(rates[0] / ((long double)rates[0] + rates[1]));
    *out = result;
  }
  likelihood_free(&w);
  return status;
}

static int compare_lengths(const void *first, const void *second)
{
  double a = *(const double *)first, b = *(const double *)second;
  return (a > b) - (a < b);
}

crpx_status bt_branch_outlier_cap(const crpx_tree *tree, double *out)
{
  if (!tree || !out) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  size_t nodes = crpx_tree_node_count(tree), count = 0;
  if (nodes > SIZE_MAX / sizeof(double)) return CRPX_ERROR_OVERFLOW;
  double *lengths = malloc(nodes * sizeof(double));
  if (!lengths) return CRPX_ERROR_ALLOCATION;
  for (size_t i = 0; i < nodes; ++i) if ((crpx_node_id)i != crpx_tree_root(tree)) {
    double length; (void)crpx_tree_branch_length(tree, (crpx_node_id)i, &length);
    if (length > 0) lengths[count++] = log(length);
  }
  if (!count) *out = INFINITY;
  else {
    qsort(lengths, count, sizeof(double), compare_lengths);
    double quartiles[2];
    for (size_t j = 0; j < 2; ++j) {
      double position = (count - 1) * (j ? .75 : .25);
      size_t low = (size_t)floor(position), high = (size_t)ceil(position);
      quartiles[j] = lengths[low] + (position - low) * (lengths[high] - lengths[low]);
    }
    long double cap = expl(quartiles[1] + .5L * (quartiles[1] - quartiles[0]));
    *out = cap > DBL_MAX ? INFINITY : (double)cap;
  }
  free(lengths);
  return CRPX_OK;
}

crpx_status bt_simphyni_fit(const crpx_tree *tree, const double *values,
                           const bt_association_options *supplied, bt_binary_model *out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_association_options defaults = bt_association_options_default();
  const bt_association_options *o = supplied ? supplied : &defaults;
  if (!(o->branch_cap > 0)) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_binary_model fit;
  crpx_status status = bt_binary_fit(tree, values, o, &fit);
  if (status != CRPX_OK) return status;
  trait_likelihood w = {0};
  crpx_substitution_model *model = NULL;
  crpx_reconstruction_workspace *workspace = NULL;
  crpx_likelihood_reconstruction *marginal = NULL;
  crpx_joint_reconstruction *joint = NULL;
  status = likelihood_prepare(tree, values, NULL, NULL, &w);
  if (status != CRPX_OK) goto done;
  double frequencies[2] = { 1 - fit.root_probability, fit.root_probability };
  status = crpx_substitution_model_f81(2, frequencies, &model);
  if (status == CRPX_OK) status = crpx_reconstruction_workspace_new(&workspace);
  if (status != CRPX_OK) goto done;
  double scale = 2 * frequencies[0] * fit.gain;
  for (size_t i = 0; i < w.nodes; ++i) {
    long double length = (long double)scale * w.lengths[i];
    w.scaled_lengths[i] = length > DBL_MAX ? DBL_MAX : (double)length;
  }
  crpx_likelihood_options options;
  crpx_likelihood_options_init(&options);
  options.edge_values = w.scaled_lengths; options.edge_count = w.nodes;
  status = crpx_likelihood_reconstruct(w.tree, w.data, model, &options, workspace, &marginal);
  if (status == CRPX_OK) status = crpx_likelihood_joint_states(w.tree, w.data, model, &options,
    false, NULL, NULL, workspace, &joint);
  if (status != CRPX_OK) goto done;
  long double gains = 0, losses = 0, gain_exposure = 0, loss_exposure = 0;
  for (size_t i = 0; i < w.nodes; ++i) {
    crpx_node_id parent = crpx_tree_parent(tree, (crpx_node_id)i);
    if (parent == CRPX_NODE_NONE) continue;
    double p = crpx_likelihood_reconstruction_probabilities(marginal, parent, 0)[1];
    double child = crpx_likelihood_reconstruction_probabilities(marginal, (crpx_node_id)i, 0)[1];
    gains += fmax(0, child - p); losses += fmax(0, p - child);
    double length = fmin(w.lengths[i], o->branch_cap);
    gain_exposure += (1 - p) * length; loss_exposure += p * length;
  }
  /* These are marginal-flow rates, not expected counts of all CTMC jumps. */
  fit.gain = gain_exposure > 0 ? (double)(gains / gain_exposure) : 0;
  fit.loss = loss_exposure > 0 ? (double)(losses / loss_exposure) : 0;
  fit.root_probability = (double)joint->assignment[crpx_tree_root(tree)];
  if (!isfinite(fit.gain) || !isfinite(fit.loss)) { status = CRPX_ERROR_OVERFLOW; goto done; }
  *out = fit;
done:
  crpx_joint_reconstruction_free(joint); crpx_likelihood_reconstruction_free(marginal);
  crpx_reconstruction_workspace_free(workspace); crpx_substitution_model_free(model); likelihood_free(&w);
  return status;
}

crpx_status bt_pagel_log_likelihood(const crpx_tree *tree, const double *first, const double *second,
                                   const double rates[8], const double root_weights[4], double *out)
{
  if (!out || !second || !rates || !root_weights) return CRPX_ERROR_INVALID_ARGUMENT;
  trait_likelihood w = {0};
  double value;
  crpx_status status = likelihood_prepare(tree, first, second, root_weights, &w);
  if (status == CRPX_OK) status = evaluate_rates(&w, rates, &value);
  if (status == CRPX_OK) *out = value;
  likelihood_free(&w);
  return status;
}

crpx_status bt_pagel_binary(const crpx_tree *tree, const double *first, const double *second,
                            const bt_association_options *supplied, bt_pagel_result *out)
{
  if (!out || !tree || !first || !second) return CRPX_ERROR_INVALID_ARGUMENT;
  unsigned states[2] = {0};
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i)
    if (crpx_tree_first_child(tree, (crpx_node_id)i) == CRPX_NODE_NONE) {
      if (first[i] == 0 || first[i] == 1) states[0] |= 1u << (unsigned)first[i];
      if (second[i] == 0 || second[i] == 1) states[1] |= 1u << (unsigned)second[i];
    }
  if (states[0] != 3 || states[1] != 3) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_association_options defaults = bt_association_options_default();
  const bt_association_options *o = supplied ? supplied : &defaults;
  trait_likelihood w = {0};
  bt_pagel_result result = {0};
  crpx_status status = likelihood_prepare(tree, first, second, o->root_weights, &w);
  if (status != CRPX_OK) goto done;
  result.tips = w.tips;
  w.independent = true;
  status = optimise_rates(&w, o, NULL, result.independent_rates, &result.independent_log_likelihood, &result.flags);
  if (status != CRPX_OK) goto done;
  w.independent = false;
  status = optimise_rates(&w, o, result.independent_rates, result.dependent_rates,
    &result.dependent_log_likelihood, &result.flags);
  if (status != CRPX_OK) goto done;
  /* The independent optimum is itself an admissible dependent fit. Retaining
   * it prevents a failed local improvement from producing a negative LR. */
  if (result.dependent_log_likelihood < result.independent_log_likelihood) {
    result.dependent_log_likelihood = result.independent_log_likelihood;
    memcpy(result.dependent_rates, result.independent_rates, sizeof(result.dependent_rates));
    result.flags |= BT_FIT_LIMIT;
  }
  result.score = 2 * (result.dependent_log_likelihood - result.independent_log_likelihood);
  if (!isfinite(result.score)) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  *out = result;
done:
  likelihood_free(&w);
  return status;
}
