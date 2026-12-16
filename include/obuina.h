/* SPDX-License-Identifier: MIT */
#ifndef OBUINA_H
#define OBUINA_H
#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>
#include <curupixa/tree.h>
#include "obuina_version.h"
#ifdef __cplusplus
extern "C" {
#endif

/* All functions return recoverable curupixa statuses. Constructors set *out=NULL
 * on failure. Results own their arrays; free with the matching function (NULL is
 * safe). Inputs are borrowed only during a call. Independent calls are reentrant.
 * Trait arrays are indexed by stable curupixa node ID; internal entries are ignored.
 * Callers supply arrays of at least crpx_tree_node_count(tree) elements. */
const char *bt_version(void);
const char *bt_status_string(crpx_status status);

typedef struct {
  size_t nodes, tips;
  double minimum_tip_depth, maximum_tip_depth;
  bool ultrametric;
} bt_tree_info;
/* Require named, unique tips and complete finite, nonnegative edge lengths.
 * Root stems are ignored. tolerance is relative to max(1, maximum tip depth). */
crpx_status bt_tree_inspect(const crpx_tree *tree, double tolerance, bt_tree_info *out);
/* Rebuild at the midpoint of the weighted tip diameter. All taxon distances are
 * preserved. Node IDs can change: remap traits after this operation. */
crpx_status bt_tree_midpoint_root(const crpx_tree *tree, crpx_tree **out);
/* Extend terminal edges to the maximum current tip depth. This minimises added
 * length with internal edges fixed and terminal edges only allowed to increase.
 * Returns a clone. This numerical transformation does not estimate dated ages. */
crpx_status bt_tree_extend_tips(const crpx_tree *tree, crpx_tree **out, double *total_added);
/* Euclidean distances over complete finite row-major [taxa][features] metadata,
 * followed by curupixa UPGMA. Scale features before calling if units differ.
 * A tree inferred from the response cannot independently establish its signal. */
crpx_status bt_tree_upgma(const char *const *names, size_t taxa, size_t features,
                          const double *metadata, crpx_tree **out);

typedef struct {
  size_t nodes, tips;
  double root_mean, sigma2, log_likelihood;
  double *mean, *variance;
} bt_brownian_result;
/* Single-trait Brownian ML with a fitted root mean and diffusion variance.
 * NAN denotes an unobserved tip; infinities are rejected. Strictly positive
 * edges, >=2 observed tips and nonconstant observed data are required. tips in
 * the result counts observed tips. Fit marginalises missing tips; mean/variance
 * include predictions at all original nodes, without treating predictions as data.
 * Marginals use a flat root prior and plug-in sigma2; parameter uncertainty is
 * excluded. Works on non-ultrametric trees and polytomies. */
crpx_status bt_brownian_fit(const crpx_tree *tree, const double *values, bt_brownian_result **out);
void bt_brownian_free(bt_brownian_result *result);

typedef struct {
  size_t traits;
  bt_brownian_result **results;
} bt_brownian_batch_result;
/* Independent column fits, not a joint correlated-trait model. Input layout is
 * node-major [node][trait], NAN may vary by column. Internal entries ignored.
 * All-or-nothing ownership: any failed column frees earlier results and leaves
 * *out=NULL. Use separate calls when per-column failures need retaining. */
crpx_status bt_brownian_fit_many(const crpx_tree *tree, const double *values, size_t traits,
                                 bt_brownian_batch_result **out);
void bt_brownian_batch_free(bt_brownian_batch_result *result);

typedef struct {
  size_t count;
  crpx_node_id *node;
  double *contrast, *variance;
} bt_pic_result;
/* Standardised independent contrasts; strictly bifurcating tree, positive edges.
 * NAN tips are omitted by contracting their induced unary paths; original tree
 * must be binary and >=2 observations remain. No imputation is used. Sign follows
 * child order; contrast node IDs refer to original branching vertices. */
crpx_status bt_pic(const crpx_tree *tree, const double *values, bt_pic_result **out);
void bt_pic_free(bt_pic_result *result);

typedef struct {
  size_t tips, parameters;
  double *coefficients, *standard_errors;
  double sigma2, log_likelihood;
} bt_pgls_result;
/* Brownian GLS, fixed covariance from the supplied root and branch lengths.
 * predictors is node-major [node][columns], excluding the automatically added
 * intercept. NAN response or predictor entries omit that tip (complete cases);
 * infinities are errors. Result tips counts retained rows. Full-rank predictors,
 * positive edges and retained tips>columns+1 are required.
 * sigma2 is ML SSE/tips; coefficient SEs use SSE/(tips-parameters).
 * Positive residual variance is required (exact fits have a boundary ML estimate).
 * For N nodes, n retained tips and p design columns, tree whitening and QR
 * use O(Np + np^2 + p^3) time and O(Np + p^2) workspace. */
crpx_status bt_pgls(const crpx_tree *tree, const double *response, const double *predictors,
                     size_t columns, bt_pgls_result **out);
void bt_pgls_free(bt_pgls_result *result);

typedef struct {
  size_t nodes, states;
  double rate, log_likelihood;
  double *probabilities; /* node-major [nodes][states], marginal probabilities */
} bt_discrete_result;
/* Equal-rates CTMC, uniform stationary root prior, rate in expected changes per
 * branch-length unit (curupixa normalisation). observations[node] is a state
 * index, SIZE_MAX denotes unknown. >=2 states; finite rate>0. If fit_rate=true,
 * bounded scalar ML searches [1e-8/mean_edge, 100/mean_edge]. Boundary estimates
 * are possible and should be inspected. No ordered likelihood model is implied. */
crpx_status bt_discrete_asr(const crpx_tree *tree, const size_t *observations, size_t states,
                            double rate, bool fit_rate, bt_discrete_result **out);
void bt_discrete_free(bt_discrete_result *result);
/* Uncertain discrete observations: node-major [node][state] likelihood weights,
 * proportional to p(observation | latent state), not necessarily state posteriors.
 * Tip entries finite/nonnegative with at least one positive; internal rows ignored.
 * All ones is unknown, one-hot is exact. Scaling a tip row shifts logL by log(scale)
 * and preserves marginals/fitted rate. The same rate/root conventions apply. */
crpx_status bt_discrete_asr_likelihoods(const crpx_tree *tree, const double *tip_likelihoods,
                                        size_t states, double rate, bool fit_rate,
                                        bt_discrete_result **out);

typedef struct {
  size_t nodes, states;
  double score;
  size_t *assignment; /* one coherent optimal reconstruction, ties choose lowest */
  unsigned char *optimal; /* [nodes][states]: occurs in some global optimum */
} bt_parsimony_result;
/* Hard-polytomy Sankoff reconstruction. Unordered cost is 0/1; ordered cost is
 * abs(i-j), so caller state coding defines distances. Branch lengths are ignored.
 * Unknown tips use SIZE_MAX. optimal is a set indicator, never a probability. */
crpx_status bt_parsimony_asr(const crpx_tree *tree, const size_t *observations, size_t states,
                             bool ordered, bt_parsimony_result **out);
void bt_parsimony_free(bt_parsimony_result *result);

/* Method IDs and names are stable. Append new entries before BT_METHOD_COUNT. */
typedef enum {
  BT_METHOD_INSPECT, BT_METHOD_MIDPOINT, BT_METHOD_EXTEND_TIPS, BT_METHOD_UPGMA,
  BT_METHOD_BROWNIAN, BT_METHOD_BROWNIAN_BATCH, BT_METHOD_MORLEY_BM,
  BT_METHOD_OU, BT_METHOD_EARLY_BURST, BT_METHOD_EHD, BT_METHOD_REGIME_OU,
  BT_METHOD_PGLS, BT_METHOD_PGLS_LAMBDA, BT_METHOD_PIC,
  BT_METHOD_DISCRETE, BT_METHOD_DISCRETE_LIKELIHOODS, BT_METHOD_PARSIMONY,
  BT_METHOD_SIGNAL_D, BT_METHOD_SHIVA, BT_METHOD_COMPOSITION_TRANSFORM,
  BT_METHOD_COMPOSITION_PIC, BT_METHOD_COMPOSITION_NOISE,
  BT_METHOD_COUNT
} bt_method;

enum {
  BT_FIT_BOUNDARY = 1u, BT_FIT_NONIDENTIFIABLE = 2u,
  BT_FIT_COMPATIBILITY = 4u, BT_FIT_LIMIT = 8u
};

typedef struct {
  double alpha, decay, root, optimum;
  bool stationary_root;
  const double *edge_optimum, *edge_rate;
} bt_gaussian_options;
typedef struct {
  size_t nodes, tips, parameters;
  double alpha, decay, root, optimum, sigma2, log_likelihood, peak_time, likelihood_sigma2;
  double *mean, *variance;
  unsigned flags;
} bt_gaussian_result;
/* NAN requests estimation. An optional regime supplies absolute optima and
 * relative diffusion rates by child node, ignoring entries at the root. */
crpx_status bt_gaussian_fit(const crpx_tree *tree, const double *values, bt_method method,
                            const bt_gaussian_options *options, bt_gaussian_result **out);
void bt_gaussian_free(bt_gaussian_result *result);

typedef struct {
  bt_pgls_result fit;
  double lambda;
  double *t_scores, *coefficient_p_values;
  unsigned flags;
} bt_lambda_result;
/* Fit lambda by ML with NAN, or fix it in [0,1]. Coefficient tests are
 * conditional on the covariance, including a plug-in estimated lambda. */
crpx_status bt_pgls_lambda(const crpx_tree *tree, const double *response,
                           const double *predictors, size_t columns, double lambda, bt_lambda_result **out);
void bt_lambda_free(bt_lambda_result *result);

typedef struct {
  size_t tips, ones, simulations;
  uint64_t seed;
  double d, observed, mean_random, mean_brownian, random_p_score, brownian_p_score;
  double *random_scores, *brownian_scores;
} bt_signal_result;
/* Binary states at all tips, with both states present. Zero simulations selects
 * the 1000-replicate fallback. A logged analysis context reports it at INFO.
 * Seed 0 is a valid explicit seed. */
crpx_status bt_signal_d(const crpx_tree *tree, const size_t *states, size_t simulations,
                        uint64_t seed, bool keep_samples, bt_signal_result **out);
void bt_signal_free(bt_signal_result *result);

typedef struct {
  double alpha, optimum_penalty, variance_penalty, tolerance;
  size_t max_iterations;
} bt_shiva_options;
typedef struct {
  size_t nodes, tips, parameters, iterations;
  double alpha, root_mean, sigma2, log_likelihood, bic, optimum_penalty, variance_penalty;
  double *optimum_shift, *variance_shift, *edge_optimum, *edge_variance;
  unsigned flags;
} bt_shiva_result;
/* NAN selects alpha or a penalty automatically. Zero tolerance or iteration
 * limit selects the native default. Output arrays use original child node IDs. */
crpx_status bt_shiva_fit(const crpx_tree *tree, const double *values,
                         const bt_shiva_options *options, bt_shiva_result **out);
void bt_shiva_free(bt_shiva_result *result);

typedef enum { BT_COMPOSITION_CLR, BT_COMPOSITION_ILR, BT_COMPOSITION_ALR } bt_composition_method;
typedef struct {
  size_t count;
  crpx_node_id *node;
  double *variance, *squared_norm, *noise, *covariate, *difference;
} bt_composition_pic_result;
typedef struct { size_t count; double *values; } bt_vector_result;
/* For count positive parts, write count coordinates for CLR or count-1 for
 * ILR/ALR. The ALR denominator is the zero-based reference part. */
crpx_status bt_composition_transform(const double *parts, size_t count, bt_composition_method method,
                                     size_t reference, double *coordinates);
/* weighted_squares contains the sum of squared observation weights times
 * counts for each part, on the same scale as the weighted parts. */
crpx_status bt_composition_clr_noise(const double *parts, const double *weighted_squares,
                                     size_t count, double *noise);
/* Coordinates are node-major. Optional covariate and tip_noise each occupy
 * one column indexed by node. Unary edges pass estimates through without
 * emitting a contrast, and returned contrast node IDs refer to the input tree. */
crpx_status bt_composition_pic(const crpx_tree *tree, const double *coordinates, size_t dimensions,
                               const double *covariate, const double *tip_noise, bt_composition_pic_result **out);
void bt_composition_pic_free(bt_composition_pic_result *result);

typedef struct bt_context bt_context;
typedef struct bt_result bt_result;

typedef enum { BT_LOG_ERROR = 1, BT_LOG_WARNING = 2, BT_LOG_INFO = 3 } bt_log_level;
/* Called synchronously on the calling thread, without an Obuina lock. The
 * message is borrowed until the callback returns. Shared callback data must
 * be thread-safe. The callback must not destroy objects used by the call. */
typedef void (*bt_log_fn)(bt_log_level level, const char *message, void *user_data);

/* Requests borrow all arrays until bt_run returns. Initialise with the sizeof
 * the caller's type, preserving its size field. value_count and state_count
 * count array elements. columns and predictor_count give matrix widths, except
 * that composition-noise uses predictor_count for the weighted-square vector.
 * Node-major matrices use [node][column]; the UPGMA matrix uses [taxon][column].
 * The optional edge, covariate and noise arrays have context node_count entries. */
typedef struct {
  size_t size;
  bt_method method;
  const double *values, *predictors, *covariate, *tip_noise;
  const size_t *states;
  const char *const *names;
  size_t value_count, state_count, predictor_count, columns, names_count, alphabet;
  double tolerance, rate, lambda;
  bool fit_rate, ordered, keep_samples;
  size_t simulations;
  uint64_t seed;
  bt_gaussian_options gaussian;
  bt_shiva_options shiva;
  bt_composition_method transform;
  size_t reference;
} bt_request;

typedef struct {
  bt_method method;
  size_t tips, parameters;
  double log_likelihood, aic, aicc;
  unsigned flags;
} bt_comparison_entry;

const char *bt_method_name(bt_method method);
crpx_status bt_method_lookup(const char *name, bt_method *out);
crpx_status bt_request_init(bt_request *request, size_t size, bt_method method);
/* The context owns an immutable snapshot retaining the input node IDs. Calls
 * may share it with separate outputs and read-only inputs. Free it after all
 * calls have returned. Pass NULL as tree for tree-independent requests. */
crpx_status bt_context_create(const crpx_tree *tree, bt_context **out);
/* Opt in to diagnostics for creation, run and compare. The context borrows
 * user_data for its lifetime. A NULL callback disables messages. The return
 * status remains authoritative. */
crpx_status bt_context_create_with_logger(const crpx_tree *tree, bt_log_fn log, void *user_data, bt_context **out);
size_t bt_context_node_count(const bt_context *context);
void bt_context_free(bt_context *context);
crpx_status bt_run(const bt_context *context, const bt_request *request, bt_result **out);
/* Borrow a method-specific result payload until bt_result_free. Wrong IDs
 * return NULL. The accessor table in docs/index.md names each payload type. */
const void *bt_result_data(const bt_result *result, bt_method method);
/* Transfer a generated tree to the caller, which frees it with crpx_tree_free. */
crpx_tree *bt_result_take_tree(bt_result *result, double *total_added);
void bt_result_free(bt_result *result);
/* Fit Gaussian likelihood requests on the same tip responses and tree.
 * Use NAN AICc when tips <= parameters + 1. Caller owns count entries. */
crpx_status bt_compare(const bt_context *context, const bt_request *requests,
                        size_t count, bt_comparison_entry *entries);

#ifdef __cplusplus
}
#endif
#endif
