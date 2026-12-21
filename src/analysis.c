/* SPDX-License-Identifier: MIT */
#include "signal_internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct bt_context {
  crpx_tree *tree;
  bt_log_fn log;
  void *user_data;
};
struct bt_result {
  bt_method method;
  void *data;
  double total_added;
};

static const char *const method_names[BT_METHOD_COUNT] = {
  [BT_METHOD_INSPECT] = "inspect",
  [BT_METHOD_MIDPOINT] = "midpoint",
  [BT_METHOD_EXTEND_TIPS] = "extend-tips",
  [BT_METHOD_UPGMA] = "upgma",
  [BT_METHOD_BROWNIAN] = "brownian",
  [BT_METHOD_BROWNIAN_BATCH] = "brownian-batch",
  [BT_METHOD_MORLEY_BM] = "morley-bm",
  [BT_METHOD_OU] = "ou",
  [BT_METHOD_EARLY_BURST] = "early-burst",
  [BT_METHOD_EHD] = "ehd",
  [BT_METHOD_REGIME_OU] = "regime-ou",
  [BT_METHOD_PGLS] = "pgls",
  [BT_METHOD_PGLS_LAMBDA] = "pgls-lambda",
  [BT_METHOD_PIC] = "pic",
  [BT_METHOD_DISCRETE] = "discrete",
  [BT_METHOD_DISCRETE_LIKELIHOODS] = "discrete-likelihoods",
  [BT_METHOD_PARSIMONY] = "parsimony",
  [BT_METHOD_SIGNAL_D] = "signal-d",
  [BT_METHOD_SHIVA] = "shiva",
  [BT_METHOD_COMPOSITION_TRANSFORM] = "composition-transform",
  [BT_METHOD_COMPOSITION_PIC] = "composition-pic",
  [BT_METHOD_COMPOSITION_NOISE] = "composition-noise",
  [BT_METHOD_SCOARY] = "scoary",
  [BT_METHOD_TREEWAS_SIMULTANEOUS] = "treewas-simultaneous",
  [BT_METHOD_TREEWAS_SUBSEQUENT] = "treewas-subsequent",
  [BT_METHOD_PHYC] = "phyc",
  [BT_METHOD_EVOLINK] = "evolink",
  [BT_METHOD_GOLDFINDER] = "goldfinder",
  [BT_METHOD_SIMPHYNI] = "simphyni",
  [BT_METHOD_PGLS_ASSOCIATION] = "pgls-association",
  [BT_METHOD_PHYLO_LOGISTIC] = "phylo-logistic",
  [BT_METHOD_PAGEL_BINARY] = "pagel-binary",
  [BT_METHOD_BINARY_FIT] = "binary-fit",
  [BT_METHOD_SIGNAL_DISPERSION] = "signal-dispersion",
  [BT_METHOD_SIGNAL_SQUARED] = "signal-squared",
  [BT_METHOD_SIGNAL_SCALE] = "signal-scale",
  [BT_METHOD_RESAMPLE] = "resample",
  [BT_METHOD_PARETO_TAIL] = "pareto-tail",
  [BT_METHOD_SHRINKAGE] = "shrinkage",
  [BT_METHOD_SIMPHYNI_FIT] = "simphyni-fit",
};

const char *bt_method_name(bt_method method)
{
  return (unsigned)method < BT_METHOD_COUNT ? method_names[method] : NULL;
}

crpx_status bt_method_lookup(const char *name, bt_method *out)
{
  if (!name || !out) return CRPX_ERROR_INVALID_ARGUMENT;
  for (int i = 0; i < BT_METHOD_COUNT; ++i)
    if (method_names[i] && !strcmp(name, method_names[i])) {
      *out = (bt_method)i;
      return CRPX_OK;
    }
  return CRPX_ERROR_NOT_FOUND;
}

crpx_status bt_request_init(bt_request *request, size_t size, bt_method method)
{
  if (!request || size < sizeof(*request) || !bt_method_name(method)) return CRPX_ERROR_INVALID_ARGUMENT;
  *request = (bt_request){ .size = size, .method = method, .tolerance = 1e-9, .rate = 1, .lambda = NAN,
    .gaussian = { .alpha = NAN, .decay = NAN, .root = NAN, .optimum = NAN },
    .shiva = { .alpha = NAN, .optimum_penalty = NAN, .variance_penalty = NAN } };
  request->association = bt_association_options_default();
  request->tail = (bt_tail_options){ .tail = BT_TAIL_UPPER, .fraction = .1, .minimum = 20 };
  request->shrinkage = (bt_shrinkage_options){ .max_iterations = 2000, .tolerance = 1e-8, .null_weight = 1 };
  return CRPX_OK;
}

typedef struct {
#ifdef CRPX_REPORT_STATUS
  crpx_status_handler previous;
#endif
  crpx_status status;
  char function[80];
} upstream_error;

#ifdef CRPX_REPORT_STATUS
static void capture_upstream_error(void *user_data, crpx_status status, const char *file, int line,
                                   const char *function)
{
  upstream_error *error = user_data;
  (void)file;
  (void)line;
  /* Propagation may report the same failure again. Keep its first location. */
  if (error->status == CRPX_OK && function) {
    error->status = status;
    snprintf(error->function, sizeof(error->function), "%s", function);
  }
}
#endif

static void capture_begin(upstream_error *error, bt_log_fn log)
{
#ifdef CRPX_REPORT_STATUS
  if (log) error->previous = crpx_status_set_handler(capture_upstream_error, error);
#else
  (void)error;
  (void)log;
#endif
}

static void capture_end(const upstream_error *error, bt_log_fn log)
{
#ifdef CRPX_REPORT_STATUS
  if (log) crpx_status_set_handler(error->previous.callback, error->previous.user_data);
#else
  (void)error;
  (void)log;
#endif
}

static crpx_status report_error(bt_log_fn log, void *user_data, const char *operation, crpx_status status,
                                const upstream_error *upstream)
{
  if (log && status != CRPX_OK) {
    char message[256];
    if (upstream && upstream->status == status)
      snprintf(message, sizeof(message), "%s: %s in Curupixa %s", operation, crpx_status_string(status),
               upstream->function);
    else
      snprintf(message, sizeof(message), "%s: %s", operation, crpx_status_string(status));
    log(BT_LOG_ERROR, message, user_data);
  }
#ifdef CRPX_REPORT_STATUS
  if (!log) return CRPX_REPORT_STATUS(status);
#endif
  return status;
}

crpx_status bt_context_create_with_logger(const crpx_tree *tree, bt_log_fn log, void *user_data, bt_context **out)
{
  if (!out) return report_error(log, user_data, "create analysis context", CRPX_ERROR_INVALID_ARGUMENT, NULL);
  *out = NULL;
  bt_context *context = calloc(1, sizeof(*context));
  if (!context) return report_error(log, user_data, "create analysis context", CRPX_ERROR_ALLOCATION, NULL);
  upstream_error error = {0};
  capture_begin(&error, log);
  /* Node-indexed requests must refer to this exact orientation. Prepare an
   * unrooted tree before constructing arrays, rather than rerooting secretly. */
  crpx_status status = tree ? crpx_tree_require_rooted(tree) : CRPX_OK;
  if (status == CRPX_OK && tree) status = crpx_tree_clone(tree, &context->tree);
  capture_end(&error, log);
  if (status != CRPX_OK) {
    bt_context_free(context);
    return report_error(log, user_data,
      tree && !crpx_tree_is_rooted(tree) ? "prepare tree with bt_tree_prepare_rooted before creating context" :
      "create analysis context", status, &error);
  }
  context->log = log;
  context->user_data = user_data;
  *out = context;
  return CRPX_OK;
}

crpx_status bt_context_create(const crpx_tree *tree, bt_context **out)
{
  return bt_context_create_with_logger(tree, NULL, NULL, out);
}

size_t bt_context_node_count(const bt_context *context)
{
  return context && context->tree ? crpx_tree_node_count(context->tree) : 0;
}

void bt_context_free(bt_context *context)
{
  if (!context) return;
  crpx_tree_free(context->tree);
  free(context);
}

static bool produces_tree(bt_method method)
{
  return method == BT_METHOD_MIDPOINT || method == BT_METHOD_EXTEND_TIPS || method == BT_METHOD_UPGMA;
}

const void *bt_result_data(const bt_result *result, bt_method method)
{
  return result && result->method == method ? result->data : NULL;
}

crpx_tree *bt_result_take_tree(bt_result *result, double *total_added)
{
  if (!result || !produces_tree(result->method) || !result->data) return NULL;
  crpx_tree *tree = result->data;
  result->data = NULL;
  if (total_added) *total_added = result->total_added;
  return tree;
}

void bt_result_free(bt_result *result)
{
  if (!result) return;
  switch (result->method) {
    case BT_METHOD_MIDPOINT: case BT_METHOD_EXTEND_TIPS: case BT_METHOD_UPGMA:
      crpx_tree_free(result->data); break;
    case BT_METHOD_BROWNIAN: bt_brownian_free(result->data); break;
    case BT_METHOD_BROWNIAN_BATCH: bt_brownian_batch_free(result->data); break;
    case BT_METHOD_MORLEY_BM: case BT_METHOD_OU: case BT_METHOD_EARLY_BURST:
    case BT_METHOD_EHD: case BT_METHOD_REGIME_OU: bt_gaussian_free(result->data); break;
    case BT_METHOD_PGLS: bt_pgls_free(result->data); break;
    case BT_METHOD_PGLS_LAMBDA: case BT_METHOD_PGLS_ASSOCIATION: bt_lambda_free(result->data); break;
    case BT_METHOD_PIC: bt_pic_free(result->data); break;
    case BT_METHOD_DISCRETE: case BT_METHOD_DISCRETE_LIKELIHOODS: bt_discrete_free(result->data); break;
    case BT_METHOD_PARSIMONY: bt_parsimony_free(result->data); break;
    case BT_METHOD_SIGNAL_D: bt_signal_free(result->data); break;
    case BT_METHOD_SHIVA: bt_shiva_free(result->data); break;
    case BT_METHOD_COMPOSITION_PIC: bt_composition_pic_free(result->data); break;
    case BT_METHOD_COMPOSITION_TRANSFORM: {
      bt_vector_result *vector = result->data;
      if (vector) free(vector->values);
      free(vector);
      break;
    }
    case BT_METHOD_INSPECT: case BT_METHOD_COMPOSITION_NOISE: free(result->data); break;
    case BT_METHOD_SCOARY: case BT_METHOD_TREEWAS_SIMULTANEOUS: case BT_METHOD_TREEWAS_SUBSEQUENT:
    case BT_METHOD_PHYC: case BT_METHOD_EVOLINK: case BT_METHOD_GOLDFINDER: case BT_METHOD_SIMPHYNI:
    case BT_METHOD_PAGEL_BINARY: case BT_METHOD_BINARY_FIT: case BT_METHOD_SIMPHYNI_FIT:
    case BT_METHOD_SIGNAL_DISPERSION: case BT_METHOD_SIGNAL_SCALE: case BT_METHOD_SIGNAL_SQUARED:
      free(result->data); break;
    case BT_METHOD_PHYLO_LOGISTIC: bt_logistic_free(result->data); break;
    case BT_METHOD_RESAMPLE: bt_resampling_free(result->data); break;
    case BT_METHOD_PARETO_TAIL: free(result->data); break;
    case BT_METHOD_SHRINKAGE: bt_shrinkage_free(result->data); break;
    case BT_METHOD_COUNT: break;
  }
  free(result);
}

static bool has_values(const bt_request *r, size_t rows, size_t columns)
{
  return rows && columns && rows <= SIZE_MAX / columns && r->values && r->value_count >= rows * columns;
}

/* Every kernel uses its original typed out pointer. Copy the pointer into the
 * common result only after that call, avoiding incompatible pointer aliasing. */
#define BT_RUN_TYPED(type, expression) do { \
  type *payload = NULL; \
  status = (expression); \
  result->data = payload; \
} while (0)

static void report_fit_warnings(const bt_context *context, const bt_result *result)
{
  if (!context || !context->log) return;
  unsigned flags;
  switch (result->method) {
    case BT_METHOD_MORLEY_BM: case BT_METHOD_OU: case BT_METHOD_EARLY_BURST:
    case BT_METHOD_EHD: case BT_METHOD_REGIME_OU:
      flags = ((const bt_gaussian_result *)result->data)->flags;
      break;
    case BT_METHOD_PGLS_LAMBDA: case BT_METHOD_PGLS_ASSOCIATION:
      flags = ((const bt_lambda_result *)result->data)->flags; break;
    case BT_METHOD_PAGEL_BINARY: flags = ((const bt_pagel_result *)result->data)->flags; break;
    case BT_METHOD_BINARY_FIT: case BT_METHOD_SIMPHYNI_FIT:
      flags = ((const bt_binary_model *)result->data)->flags; break;
    case BT_METHOD_SHRINKAGE:
      flags = ((const bt_shrinkage_result *)result->data)->converged ? 0 : BT_FIT_LIMIT; break;
    case BT_METHOD_SHIVA: flags = ((const bt_shiva_result *)result->data)->flags; break;
    default: return;
  }

  /* A fit on a boundary can be valid. Warn on unidentified parameters or
   * a search reaching its limit while retaining the result and its flags. */
  if (!(flags & (BT_FIT_NONIDENTIFIABLE | BT_FIT_LIMIT))) return;
  const char *name = bt_method_name(result->method);
  char message[160];
  if (flags & BT_FIT_NONIDENTIFIABLE) {
    snprintf(message, sizeof(message), "%s: one or more fitted parameters are not identifiable", name);
    context->log(BT_LOG_WARNING, message, context->user_data);
  }
  if (flags & BT_FIT_LIMIT) {
    snprintf(message, sizeof(message), "%s: parameter search reached a limit or stalled", name);
    context->log(BT_LOG_WARNING, message, context->user_data);
  }
}

static crpx_status run(const bt_context *context, const bt_request *r, bool *used_d_fallback, bt_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!r || r->size < sizeof(*r) || !bt_method_name(r->method)) return CRPX_ERROR_INVALID_ARGUMENT;
  const crpx_tree *tree = context ? context->tree : NULL;
  size_t nodes = bt_context_node_count(context);
  if (!tree && r->method != BT_METHOD_UPGMA && r->method != BT_METHOD_COMPOSITION_TRANSFORM &&
      r->method != BT_METHOD_COMPOSITION_NOISE && r->method != BT_METHOD_SIGNAL_SCALE &&
      r->method != BT_METHOD_RESAMPLE && r->method != BT_METHOD_PARETO_TAIL &&
      r->method != BT_METHOD_SHRINKAGE) return CRPX_ERROR_INVALID_ARGUMENT;

  bt_result *result = calloc(1, sizeof(*result));
  if (!result) return CRPX_ERROR_ALLOCATION;
  result->method = r->method;
  crpx_status status = CRPX_ERROR_INVALID_ARGUMENT;
  switch (r->method) {
    case BT_METHOD_INSPECT: {
      bt_tree_info *info = malloc(sizeof(*info));
      result->data = info;
      status = info ? bt_tree_inspect(tree, r->tolerance, info) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_MIDPOINT:
      BT_RUN_TYPED(crpx_tree, bt_tree_midpoint_root(tree, &payload));
      break;
    case BT_METHOD_EXTEND_TIPS:
      BT_RUN_TYPED(crpx_tree, bt_tree_extend_tips(tree, &payload, &result->total_added));
      break;
    case BT_METHOD_UPGMA:
      if (has_values(r, r->names_count, r->columns))
        BT_RUN_TYPED(crpx_tree, bt_tree_upgma(r->names, r->names_count, r->columns, r->values, &payload));
      break;
    case BT_METHOD_BROWNIAN:
      if (has_values(r, nodes, 1))
        BT_RUN_TYPED(bt_brownian_result, bt_brownian_fit(tree, r->values, &payload));
      break;
    case BT_METHOD_BROWNIAN_BATCH:
      if (has_values(r, nodes, r->columns))
        BT_RUN_TYPED(bt_brownian_batch_result, bt_brownian_fit_many(tree, r->values, r->columns, &payload));
      break;
    case BT_METHOD_MORLEY_BM: case BT_METHOD_OU: case BT_METHOD_EARLY_BURST:
    case BT_METHOD_EHD: case BT_METHOD_REGIME_OU:
      if (has_values(r, nodes, 1))
        BT_RUN_TYPED(bt_gaussian_result, bt_gaussian_fit(tree, r->values, r->method, &r->gaussian, &payload));
      break;
    case BT_METHOD_PGLS:
      if (has_values(r, nodes, 1))
        BT_RUN_TYPED(bt_pgls_result, bt_pgls(tree, r->values, r->predictors, r->predictor_count, &payload));
      break;
    case BT_METHOD_PGLS_LAMBDA: case BT_METHOD_PGLS_ASSOCIATION:
      if (has_values(r, nodes, 1) && (r->method != BT_METHOD_PGLS_ASSOCIATION || r->predictor_count > 0))
        BT_RUN_TYPED(bt_lambda_result,
          bt_pgls_lambda(tree, r->values, r->predictors, r->predictor_count, r->lambda, &payload));
      break;
    case BT_METHOD_PIC:
      if (has_values(r, nodes, 1)) BT_RUN_TYPED(bt_pic_result, bt_pic(tree, r->values, &payload));
      break;
    case BT_METHOD_DISCRETE:
      if (r->states && r->state_count >= nodes)
        BT_RUN_TYPED(bt_discrete_result,
          bt_discrete_asr(tree, r->states, r->alphabet, r->rate, r->fit_rate, &payload));
      break;
    case BT_METHOD_DISCRETE_LIKELIHOODS:
      if (has_values(r, nodes, r->alphabet))
        BT_RUN_TYPED(bt_discrete_result,
          bt_discrete_asr_likelihoods(tree, r->values, r->alphabet, r->rate, r->fit_rate, &payload));
      break;
    case BT_METHOD_PARSIMONY:
      if (r->states && r->state_count >= nodes)
        BT_RUN_TYPED(bt_parsimony_result, bt_parsimony_asr(tree, r->states, r->alphabet, r->ordered, &payload));
      break;
    case BT_METHOD_SIGNAL_D:
      if (r->states && r->state_count >= nodes)
        BT_RUN_TYPED(bt_signal_result,
          bt_signal_d_run(tree, r->states, r->simulations, r->seed, r->keep_samples,
                          used_d_fallback, &payload));
      break;
    case BT_METHOD_SHIVA:
      if (has_values(r, nodes, 1))
        BT_RUN_TYPED(bt_shiva_result, bt_shiva_fit(tree, r->values, &r->shiva, &payload));
      break;
    case BT_METHOD_COMPOSITION_TRANSFORM: {
      if (!r->values || r->value_count < 2) break;
      if (r->value_count > SIZE_MAX / sizeof(double)) { status = CRPX_ERROR_OVERFLOW; break; }
      bt_vector_result *vector = calloc(1, sizeof(*vector));
      result->data = vector;
      if (!vector) { status = CRPX_ERROR_ALLOCATION; break; }
      vector->count = r->value_count - (r->transform != BT_COMPOSITION_CLR);
      vector->values = malloc(vector->count * sizeof(*vector->values));
      status = vector->values ? bt_composition_transform(r->values, r->value_count, r->transform,
                                                        r->reference, vector->values) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_COMPOSITION_NOISE: {
      if (!r->values || !r->predictors || r->value_count != r->predictor_count) break;
      double *noise = malloc(sizeof(*noise));
      result->data = noise;
      status = noise ? bt_composition_clr_noise(r->values, r->predictors, r->value_count, noise)
                     : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_COMPOSITION_PIC:
      if (has_values(r, nodes, r->columns))
        BT_RUN_TYPED(bt_composition_pic_result,
          bt_composition_pic(tree, r->values, r->columns, r->covariate, r->tip_noise, &payload));
      break;
    case BT_METHOD_SCOARY: case BT_METHOD_TREEWAS_SIMULTANEOUS: case BT_METHOD_TREEWAS_SUBSEQUENT:
    case BT_METHOD_PHYC: case BT_METHOD_EVOLINK: case BT_METHOD_GOLDFINDER: case BT_METHOD_SIMPHYNI: {
      if (!has_values(r, nodes, 1) || !r->predictors || r->predictor_count != 1) break;
      bt_pair_score *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = payload ? bt_association_score(tree, r->values, r->predictors, r->method, &r->association, payload)
                       : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_PHYLO_LOGISTIC:
      if (has_values(r, nodes, 1))
        BT_RUN_TYPED(bt_logistic_result,
          bt_phylo_logistic(tree, r->values, r->predictors, r->predictor_count, &r->association, &payload));
      break;
    case BT_METHOD_PAGEL_BINARY: {
      if (!has_values(r, nodes, 1) || !r->predictors || r->predictor_count != 1) break;
      bt_pagel_result *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = payload ? bt_pagel_binary(tree, r->values, r->predictors, &r->association, payload) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_BINARY_FIT: case BT_METHOD_SIMPHYNI_FIT: {
      if (!has_values(r, nodes, 1)) break;
      bt_binary_model *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = !payload ? CRPX_ERROR_ALLOCATION : r->method == BT_METHOD_BINARY_FIT ?
        bt_binary_fit(tree, r->values, &r->association, payload) : bt_simphyni_fit(tree, r->values, &r->association, payload);
      break;
    }
    case BT_METHOD_SIGNAL_DISPERSION: {
      if (!r->states || r->state_count < nodes) break;
      double *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = payload ? bt_signal_dispersion(tree, r->states, payload) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_SIGNAL_SCALE: {
      if (!r->values || r->value_count != 3) break;
      double *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = payload ? bt_signal_normalise(r->values[0], r->values[1], r->values[2], payload) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_SIGNAL_SQUARED: {
      if (!has_values(r, nodes, 1)) break;
      double *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = payload ? bt_signal_squared(tree, r->values, payload) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_RESAMPLE:
      BT_RUN_TYPED(bt_resampling_result, bt_resample(r->resampling, &payload));
      break;
    case BT_METHOD_PARETO_TAIL: {
      bt_pareto_result *payload = malloc(sizeof(*payload));
      result->data = payload;
      status = payload ? bt_pareto_extrapolate(r->values, r->value_count, &r->tail, payload) : CRPX_ERROR_ALLOCATION;
      break;
    }
    case BT_METHOD_SHRINKAGE:
      if (r->value_count == r->predictor_count)
        BT_RUN_TYPED(bt_shrinkage_result,
          bt_shrinkage(r->values, r->predictors, r->value_count, &r->shrinkage, &payload));
      break;
    case BT_METHOD_COUNT: break;
  }
  if (status != CRPX_OK) { bt_result_free(result); return status; }
  *out = result;
  return CRPX_OK;
}

crpx_status bt_run(const bt_context *context, const bt_request *request, bt_result **out)
{
  bt_log_fn log = context ? context->log : NULL;
  void *user_data = context ? context->user_data : NULL;
  bool used_d_fallback = false;
  upstream_error error = {0};
  capture_begin(&error, log);
  crpx_status status = run(context, request, &used_d_fallback, out);
  capture_end(&error, log);
  /* Deliver diagnostics after restoring the thread's Curupixa handler. A
   * user callback can run another analysis with its own diagnostic scope. */
  if (log && used_d_fallback) {
    char message[128];
    snprintf(message, sizeof(message), "Phylogenetic D: no simulation count supplied, using %u replicates per null",
             BT_D_DEFAULT_SIMULATIONS);
    log(BT_LOG_INFO, message, user_data);
  }
  if (status == CRPX_OK) {
    report_fit_warnings(context, *out);
    return status;
  }
  const char *method = request && request->size >= sizeof(*request) ? bt_method_name(request->method) : NULL;
  return report_error(log, user_data, method ? method : "run analysis", status, &error);
}

static bool comparable(bt_method method)
{
  return method == BT_METHOD_BROWNIAN || (method >= BT_METHOD_MORLEY_BM && method <= BT_METHOD_PGLS_LAMBDA);
}

static bool uses_predictors(bt_method method)
{
  return method == BT_METHOD_PGLS || method == BT_METHOD_PGLS_LAMBDA;
}

static bool retained(const bt_request *r, size_t node)
{
  if (!isfinite(r->values[node])) return false;
  for (size_t j = 0; uses_predictors(r->method) && j < r->predictor_count; ++j)
    if (!isfinite(r->predictors[node * r->predictor_count + j])) return false;
  return true;
}

static bt_comparison_entry comparison_entry(const bt_request *r, const bt_result *result)
{
  bt_comparison_entry entry = { .method = r->method, .aicc = NAN };
  if (r->method == BT_METHOD_BROWNIAN) {
    const bt_brownian_result *fit = result->data;
    entry.tips = fit->tips;
    entry.parameters = 2;
    entry.log_likelihood = fit->log_likelihood;
  } else if (uses_predictors(r->method)) {
    const bt_lambda_result *lambda = r->method == BT_METHOD_PGLS_LAMBDA ? result->data : NULL;
    const bt_pgls_result *fit = lambda ? &lambda->fit : result->data;
    entry.tips = fit->tips;
    entry.log_likelihood = fit->log_likelihood;
    entry.parameters = fit->parameters + 1 + (lambda && isnan(r->lambda));
    if (lambda) entry.flags = lambda->flags;
  } else {
    const bt_gaussian_result *fit = result->data;
    entry.tips = fit->tips;
    entry.parameters = fit->parameters;
    entry.log_likelihood = fit->log_likelihood;
    entry.flags = fit->flags;
  }
  double k = (double)entry.parameters;
  entry.aic = 2 * (k - entry.log_likelihood);
  if (entry.tips > entry.parameters && entry.tips - entry.parameters > 1)
    entry.aicc = entry.aic + 2 * k * (k + 1) / (double)(entry.tips - entry.parameters - 1);
  return entry;
}

static crpx_status validate_comparison(const bt_context *context, const bt_request *requests, size_t count,
                                      bt_comparison_entry *entries)
{
  if (!context || !context->tree || !requests || !count || !entries) return CRPX_ERROR_INVALID_ARGUMENT;
  size_t nodes = bt_context_node_count(context);
  if (!nodes || count > SIZE_MAX / sizeof(*entries)) return CRPX_ERROR_OVERFLOW;

  /* Different predictors may change the complete-case mask, even with identical
   * responses. Check the actual mask and response at every retained tip. */
  for (size_t i = 0; i < count; ++i) {
    const bt_request *r = &requests[i];
    if (r->size != sizeof(*r) || !comparable(r->method) || !has_values(r, nodes, 1) ||
        (uses_predictors(r->method) && r->predictor_count &&
         (!r->predictors || nodes > SIZE_MAX / r->predictor_count))) return CRPX_ERROR_INVALID_ARGUMENT;
    if (i) for (size_t node = 0; node < nodes; ++node) {
      if (crpx_tree_first_child(context->tree, (crpx_node_id)node) != CRPX_NODE_NONE) continue;
      bool keep = retained(r, node), first_keep = retained(requests, node);
      if (keep != first_keep || (keep && r->values[node] != requests->values[node]))
        return CRPX_ERROR_INVALID_ARGUMENT;
    }
  }
  return CRPX_OK;
}

crpx_status bt_compare(const bt_context *context, const bt_request *requests, size_t count,
                       bt_comparison_entry *entries)
{
  bt_log_fn log = context ? context->log : NULL;
  void *user_data = context ? context->user_data : NULL;
  crpx_status status = validate_comparison(context, requests, count, entries);
  if (status != CRPX_OK) return report_error(log, user_data, "compare models", status, NULL);
  /* Stage results so a failed candidate leaves the caller's output untouched. */
  bt_comparison_entry *staged = malloc(count * sizeof(*staged));
  if (!staged) return report_error(log, user_data, "compare models", CRPX_ERROR_ALLOCATION, NULL);
  for (size_t i = 0; i < count; ++i) {
    bt_result *result = NULL;
    status = bt_run(context, &requests[i], &result);
    if (status != CRPX_OK) break;
    staged[i] = comparison_entry(&requests[i], result);
    bt_result_free(result);
  }
  if (status == CRPX_OK) memcpy(entries, staged, count * sizeof(*entries));
  free(staged);
  return status;
}
