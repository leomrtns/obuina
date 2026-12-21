/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <curupixa/continuous_traits.h>
#include <curupixa/prob_distribution.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define BT_LOG_2PI 1.837877066409345483560659472811

typedef struct {
  size_t nodes, tips;
  crpx_node_id root;
  crpx_tree_workspace *workspace;
  double *length;
} continuous_tree;

static void tree_clear(continuous_tree *index)
{
  crpx_tree_workspace_free(index->workspace);
  free(index->length);
}

/* NaN is an unobserved continuous trait. Infinity remains an invalid value. */
static crpx_status tree_prepare(const crpx_tree *tree, const double *values, continuous_tree *index)
{
  if (!tree || !values) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_POSITIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  index->nodes = crpx_tree_node_count(tree);
  index->tips = crpx_tree_leaf_count(tree);
  index->root = crpx_tree_root(tree);
  if (!index->nodes || index->tips < 2) return CRPX_ERROR_TOPOLOGY;
  if (index->nodes > SIZE_MAX / sizeof(double)) return CRPX_ERROR_OVERFLOW;
  index->length = calloc(index->nodes, sizeof(double));
  if (!index->length) return CRPX_ERROR_ALLOCATION;
  for (size_t node = 0; node < index->nodes; ++node) {
    if (node != index->root) {
      status = crpx_tree_branch_length(tree, (crpx_node_id)node, &index->length[node]);
      if (status != CRPX_OK) return status;
    }
    if (crpx_tree_first_child(tree, (crpx_node_id)node) == CRPX_NODE_NONE && isinf(values[node]))
      return CRPX_ERROR_INVALID_ARGUMENT;
  }
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &index->workspace);
  if (status != CRPX_OK) return status;
  return crpx_tree_workspace_refresh(index->workspace, tree);
}

typedef struct {
  const crpx_tree *tree;
  crpx_tree *owned;
  size_t tips;
  crpx_node_id *old_to_new, *new_to_old, *tip_nodes;
  double *values;
} observed_tree;

static void observed_clear(observed_tree *view)
{
  crpx_tree_free(view->owned);
  free(view->old_to_new); free(view->new_to_old); free(view->tip_nodes); free(view->values);
}

/* Missing tips integrate to one in the likelihood. Retain their observed-tip
 * ancestor paths, including the original root for Brownian likelihoods. For PIC
 * contract unary paths and start at the observed MRCA, as contrasts remove the
 * common ancestral state. IDs map results back to the unchanged original tree. */
static crpx_status observed_prepare(const crpx_tree *tree, const double *values,
                                    const continuous_tree *index, bool contract, observed_tree *view)
{
  size_t n = index->nodes;
  if (n > SIZE_MAX / sizeof(crpx_node_id) || n > SIZE_MAX / sizeof(size_t)) return CRPX_ERROR_OVERFLOW;
  view->old_to_new = malloc(n * sizeof(crpx_node_id));
  view->new_to_old = malloc(n * sizeof(crpx_node_id));
  view->tip_nodes = malloc(index->tips * sizeof(crpx_node_id));
  view->values = malloc(index->tips * sizeof(double));
  if (!view->old_to_new || !view->new_to_old || !view->tip_nodes || !view->values)
    return CRPX_ERROR_ALLOCATION;
  for (size_t node = 0; node < n; ++node) {
    view->old_to_new[node] = CRPX_NODE_NONE;
    if (crpx_tree_first_child(tree, (crpx_node_id)node) == CRPX_NODE_NONE && isfinite(values[node]))
      ++view->tips;
  }
  if (view->tips < 2) return CRPX_ERROR_INVALID_ARGUMENT;
  if (view->tips == index->tips) {
    view->tree = tree;
    size_t tip = 0;
    for (size_t node = 0; node < n; ++node) {
      view->old_to_new[node] = view->new_to_old[node] = (crpx_node_id)node;
      if (crpx_tree_first_child(tree, (crpx_node_id)node) == CRPX_NODE_NONE) {
        view->tip_nodes[tip] = (crpx_node_id)node; view->values[tip++] = values[node];
      }
    }
    return CRPX_OK;
  }
  size_t *descendants = calloc(n, sizeof(size_t));
  crpx_node_id *nearest = malloc(n * sizeof(crpx_node_id));
  double *distance = calloc(n, sizeof(double));
  crpx_tree_builder *builder = NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!descendants || !nearest || !distance) goto done;
  const crpx_node_id *postorder = crpx_tree_workspace_postorder(index->workspace);
  const crpx_node_id *preorder = crpx_tree_workspace_preorder(index->workspace);
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id node = postorder[i], child = crpx_tree_first_child(tree, node);
    if (child == CRPX_NODE_NONE) descendants[node] = isfinite(values[node]) ? 1 : 0;
    else for (; child != CRPX_NODE_NONE; child = crpx_tree_next_sibling(tree, child))
      descendants[node] += descendants[child];
  }
  status = crpx_tree_new(&view->owned);
  if (status == CRPX_OK) status = crpx_tree_builder_new(&builder);
  if (status != CRPX_OK) goto done;
  size_t tip = 0;
  /* nearest/distance record the last retained ancestor and path length to it.
   * Preserve the original root for Brownian likelihood; contract paths for PIC. */
  for (size_t i = 0; i < n; ++i) {
    crpx_node_id node = preorder[i], parent = crpx_tree_parent(tree, node);
    if (!descendants[node]) continue;
    crpx_node_id target_parent = parent == CRPX_NODE_NONE ? CRPX_NODE_NONE : nearest[parent];
    double edge = parent == CRPX_NODE_NONE ? 0 : distance[parent] + index->length[node];
    if (!isfinite(edge)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    size_t children = 0;
    for (crpx_node_id child = crpx_tree_first_child(tree, node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling(tree, child)) if (descendants[child]) ++children;
    if (contract && children == 1) {
      nearest[node] = target_parent; distance[node] = edge;
      continue;
    }
    crpx_node_id mapped;
    status = crpx_tree_builder_append(builder, view->owned, target_parent, &mapped);
    if (status != CRPX_OK) goto done;
    if (target_parent != CRPX_NODE_NONE) {
      status = crpx_tree_set_branch_length(view->owned, mapped, edge);
      if (status != CRPX_OK) goto done;
    }
    view->old_to_new[node] = mapped; view->new_to_old[mapped] = node;
    nearest[node] = mapped; distance[node] = 0;
    if (!children) { view->tip_nodes[tip] = mapped; view->values[tip++] = values[node]; }
  }
  view->tree = view->owned;
 done:
  crpx_tree_builder_free(builder);
  free(descendants); free(nearest); free(distance);
  return status;
}

void bt_brownian_free(bt_brownian_result *result)
{
  if (!result) return;
  free(result->mean); free(result->variance); free(result);
}

crpx_status bt_brownian_fit(const crpx_tree *tree, const double *values, bt_brownian_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  continuous_tree index = {0}; observed_tree view = {0};
  crpx_brownian_result *upstream = NULL;
  bt_brownian_result *result = NULL;
  crpx_status status = tree_prepare(tree, values, &index);
  if (status != CRPX_OK) goto done;
  status = observed_prepare(tree, values, &index, false, &view);
  if (status != CRPX_OK) goto done;
  crpx_brownian_options options;
  crpx_brownian_options_init(&options); options.reconstruct = true;
  status = crpx_brownian_fit(view.tree, view.tip_nodes, view.values, view.tips, &options, &upstream);
  if (status != CRPX_OK) goto done;
  result = calloc(1, sizeof(*result));
  if (!result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  result->nodes = index.nodes; result->tips = view.tips;
  result->root_mean = crpx_brownian_result_root_mean(upstream);
  result->sigma2 = crpx_brownian_result_sigma2(upstream);
  result->log_likelihood = crpx_brownian_result_log_likelihood(upstream);
  result->mean = malloc(index.nodes * sizeof(double));
  result->variance = malloc(index.nodes * sizeof(double));
  if (!result->mean || !result->variance) { status = CRPX_ERROR_ALLOCATION; goto done; }
  const double *means = crpx_brownian_result_means(upstream, NULL);
  const double *variances = crpx_brownian_result_variances(upstream, NULL);
  const crpx_node_id *preorder = crpx_tree_workspace_preorder(index.workspace);
  for (size_t i = 0; i < index.nodes; ++i) {
    crpx_node_id node = preorder[i], mapped = view.old_to_new[node];
    if (mapped != CRPX_NODE_NONE) {
      result->mean[node] = means[mapped]; result->variance[node] = variances[mapped];
    } else {
      crpx_node_id parent = crpx_tree_parent(tree, node);
      result->mean[node] = result->mean[parent];
      result->variance[node] = result->variance[parent] + result->sigma2 * index.length[node];
      if (!isfinite(result->variance[node])) { status = CRPX_ERROR_OVERFLOW; goto done; }
    }
  }
  *out = result; result = NULL;
 done:
  crpx_brownian_result_free(upstream); bt_brownian_free(result);
  observed_clear(&view); tree_clear(&index);
  return status;
}

void bt_pic_free(bt_pic_result *result)
{
  if (!result) return;
  free(result->node); free(result->contrast); free(result->variance); free(result);
}

crpx_status bt_pic(const crpx_tree *tree, const double *values, bt_pic_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  continuous_tree index = {0}; observed_tree view = {0};
  crpx_pic_result *upstream = NULL;
  bt_pic_result *result = NULL;
  crpx_status status = tree_prepare(tree, values, &index);
  if (status != CRPX_OK) goto done;
  status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED | CRPX_TREE_REQUIRE_BINARY);
  if (status == CRPX_ERROR_UNSUPPORTED) status = CRPX_ERROR_TOPOLOGY;
  if (status != CRPX_OK) goto done;
  status = observed_prepare(tree, values, &index, true, &view);
  if (status != CRPX_OK) goto done;
  status = crpx_pic_calculate(view.tree, view.tip_nodes, view.values, view.tips, &upstream);
  if (status != CRPX_OK) goto done;
  result = calloc(1, sizeof(*result));
  if (!result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  result->count = crpx_pic_result_count(upstream);
  result->node = malloc(result->count * sizeof(crpx_node_id));
  result->contrast = malloc(result->count * sizeof(double));
  result->variance = malloc(result->count * sizeof(double));
  if (!result->node || !result->contrast || !result->variance) { status = CRPX_ERROR_ALLOCATION; goto done; }
  const crpx_node_id *nodes = crpx_pic_result_nodes(upstream);
  const double *contrasts = crpx_pic_result_contrasts(upstream), *variances = crpx_pic_result_variances(upstream);
  for (size_t i = 0; i < result->count; ++i) {
    result->node[i] = view.new_to_old[nodes[i]];
    result->contrast[i] = contrasts[i]; result->variance[i] = variances[i];
  }
  *out = result; result = NULL;
 done:
  crpx_pic_result_free(upstream); bt_pic_free(result);
  observed_clear(&view); tree_clear(&index);
  return status;
}

void bt_pgls_free(bt_pgls_result *result)
{
  if (!result) return;
  free(result->coefficients); free(result->standard_errors); free(result);
}

typedef struct {
  continuous_tree index;
  const crpx_tree *tree;
  const double *response, *predictors;
  size_t n, p;
  bool shared_history;
  unsigned char *observed;
  double *depth, *variance, *rows;
  double *y, *design, *r, *qty;
} gls_workspace;

static void gls_clear(gls_workspace *gls)
{
  free(gls->observed); free(gls->depth); free(gls->variance); free(gls->rows);
  free(gls->y); free(gls->design); free(gls->r); free(gls->qty);
  tree_clear(&gls->index);
}

static crpx_status gls_prepare(gls_workspace *gls, const crpx_tree *tree, const double *response,
                               const double *predictors, size_t columns)
{
  if (columns && !predictors) return CRPX_ERROR_INVALID_ARGUMENT;
  if (columns > SIZE_MAX - 2) return CRPX_ERROR_OVERFLOW;
  crpx_status status = tree_prepare(tree, response, &gls->index);
  if (status != CRPX_OK) return status;
  gls->tree = tree;
  gls->response = response;
  gls->predictors = predictors;
  gls->p = columns + 1;
  size_t nodes = gls->index.nodes, p = gls->p;
  if (nodes > SIZE_MAX / (p + 1) / sizeof(double) || p > SIZE_MAX / p / sizeof(double))
    return CRPX_ERROR_OVERFLOW;
  gls->observed = calloc(nodes, sizeof(*gls->observed));
  if (!gls->observed) return CRPX_ERROR_ALLOCATION;
  for (size_t node = 0; node < nodes; ++node) {
    if (crpx_tree_first_child(tree, (crpx_node_id)node) != CRPX_NODE_NONE) continue;
    bool observed = isfinite(response[node]);
    for (size_t j = 0; j < columns; ++j) {
      double value = predictors[node * columns + j];
      if (isinf(value)) return CRPX_ERROR_INVALID_ARGUMENT;
      if (isnan(value)) observed = false;
    }
    if (observed) { gls->observed[node] = 1; ++gls->n; }
  }
  size_t n = gls->n;
  if (n <= p) return CRPX_ERROR_INVALID_ARGUMENT;

  gls->depth = calloc(nodes, sizeof(*gls->depth));
  gls->variance = malloc(nodes * sizeof(*gls->variance));
  gls->rows = malloc(nodes * (p + 1) * sizeof(*gls->rows));
  gls->y = malloc(n * sizeof(*gls->y));
  gls->design = malloc(n * p * sizeof(*gls->design));
  gls->r = malloc(p * p * sizeof(*gls->r));
  gls->qty = malloc(p * sizeof(*gls->qty));
  if (!gls->depth || !gls->variance || !gls->rows || !gls->y || !gls->design ||
      !gls->r || !gls->qty) return CRPX_ERROR_ALLOCATION;
  const crpx_node_id *preorder = crpx_tree_workspace_preorder(gls->index.workspace);
  for (size_t i = 0; i < nodes; ++i) {
    crpx_node_id node = preorder[i];
    if (node == gls->index.root) continue;
    gls->depth[node] = gls->depth[crpx_tree_parent(tree, node)] + gls->index.length[node];
    if (!isfinite(gls->depth[node])) return CRPX_ERROR_OVERFLOW;
  }

  /* Capped descendant counts identify whether the complete cases share any
   * positive-length path. With no shared path the off-diagonals are all zero. */
  const crpx_node_id *postorder = crpx_tree_workspace_postorder(gls->index.workspace);
  for (size_t i = 0; i < nodes; ++i) {
    crpx_node_id node = postorder[i];
    for (crpx_node_id child = crpx_tree_first_child(tree, node); child != CRPX_NODE_NONE;
         child = crpx_tree_next_sibling(tree, child)) {
      unsigned count = gls->observed[node] + gls->observed[child];
      gls->observed[node] = count > 2 ? 2 : (unsigned char)count;
    }
    if (node != gls->index.root && gls->observed[node] == 2) gls->shared_history = true;
  }
  return CRPX_OK;
}

/* Under Pagel's transform, scale Brownian edge variances by lambda and give
 * each observed tip the independent remaining variance (1-lambda)*depth.
 * This is a representation of the covariance, not a model of measured error. */
static crpx_status gls_whiten(gls_workspace *gls, double lambda, double *logdet)
{
  size_t p = gls->p, width = p + 1, rows = 0;
  const crpx_node_id *postorder = crpx_tree_workspace_postorder(gls->index.workspace);
  *logdet = 0.0;
  for (size_t i = 0; i < gls->index.nodes; ++i) {
    crpx_node_id node = postorder[i];
    if (!gls->observed[node]) continue;
    double *current = gls->rows + node * width;
    crpx_node_id child = crpx_tree_first_child(gls->tree, node);
    double v;
    if (child == CRPX_NODE_NONE) {
      current[0] = gls->response[node];
      current[1] = 1.0;
      for (size_t j = 1; j < p; ++j) current[j + 1] = gls->predictors[node * (p - 1) + j - 1];
      v = (1.0 - lambda) * gls->depth[node];
    } else {
      while (!gls->observed[child]) child = crpx_tree_next_sibling(gls->tree, child);
      v = gls->variance[child];
      memcpy(current, gls->rows + child * width, width * sizeof(double));
      for (child = crpx_tree_next_sibling(gls->tree, child); child != CRPX_NODE_NONE;
           child = crpx_tree_next_sibling(gls->tree, child)) {
        if (!gls->observed[child]) continue;
        const double *other = gls->rows + child * width;
        double u = gls->variance[child];
        if (!(v > 0.0) || !(u > 0.0) || !isfinite(v) || !isfinite(u))
          return CRPX_ERROR_OVERFLOW;
        double larger = fmax(v, u), smaller = fmin(v, u), ratio = smaller / larger;
        double sd = sqrt(larger) * sqrt(1.0 + ratio);
        *logdet += log(larger) + log1p(ratio);

        /* The difference and the inverse-variance average are independent.
         * The unstandardised pair transform has unit absolute determinant,
         * so the observed covariance determinant accumulates v+u here. */
        double fraction = ratio / (1.0 + ratio);
        for (size_t j = 0; j < width; ++j) {
          double delta = current[j] - other[j];
          double standardised = isfinite(delta) ? delta / sd : current[j] / sd - other[j] / sd;
          if (j == 0) gls->y[rows] = standardised;
          else gls->design[rows * p + j - 1] = standardised;
          if (isfinite(delta))
            current[j] = v <= u ? current[j] - fraction * delta : other[j] + fraction * delta;
          else
            current[j] = v <= u ? (1.0 - fraction) * current[j] + fraction * other[j]
                                : fraction * current[j] + (1.0 - fraction) * other[j];
        }
        ++rows;
        v = smaller / (1.0 + ratio);
      }
    }
    gls->variance[node] = v + lambda * gls->index.length[node];
  }

  /* Unlike PIC, GLS includes the final row. The residual process has a fixed
   * zero root and the intercept is a column in X, so this is an observation
   * of the remaining Gaussian average, with variance v. */
  crpx_node_id root = gls->index.root;
  double v = gls->variance[root];
  if (rows != gls->n - 1 || !(v > 0.0) || !isfinite(v)) return CRPX_ERROR_OVERFLOW;
  *logdet += log(v);
  double sd = sqrt(v);
  const double *root_row = gls->rows + root * width;
  gls->y[rows] = root_row[0] / sd;
  for (size_t j = 0; j < p; ++j) gls->design[rows * p + j] = root_row[j + 1] / sd;
  return CRPX_OK;
}

static crpx_status gls_eval(gls_workspace *gls, double lambda, bt_pgls_result *result)
{
  size_t n = gls->n, p = gls->p;
  double *design = gls->design, *y = gls->y, *r = gls->r, *qty = gls->qty;
  double logdet;
  crpx_status status = gls_whiten(gls, lambda, &logdet);
  if (status != CRPX_OK) return status;
  memset(r, 0, p * p * sizeof(*r));
  memset(qty, 0, p * sizeof(*qty));

  /* Twice-reorthogonalised QR avoids squaring the condition number via
   * normal equations. Check numerical rank relative to each input column. */
  for (size_t j = 0; j < p; ++j) {
    double original_norm = 0.0;
    for (size_t i = 0; i < n; ++i) original_norm = hypot(original_norm, design[i * p + j]);
    for (int pass = 0; pass < 2; ++pass) {
      for (size_t k = 0; k < j; ++k) {
        double product = 0.0;
        for (size_t i = 0; i < n; ++i) product += design[i * p + k] * design[i * p + j];
        r[k * p + j] += product;
        for (size_t i = 0; i < n; ++i) design[i * p + j] -= product * design[i * p + k];
      }
    }
    double norm = 0.0;
    for (size_t i = 0; i < n; ++i) norm = hypot(norm, design[i * p + j]);
    if (!isfinite(norm) || !isfinite(original_norm)) return CRPX_ERROR_OVERFLOW;
    if (!(norm > DBL_EPSILON * (double)n * original_norm)) return CRPX_ERROR_INVALID_ARGUMENT;
    r[j * p + j] = norm;
    for (size_t i = 0; i < n; ++i) {
      design[i * p + j] /= norm;
      qty[j] += design[i * p + j] * y[i];
    }
  }

  double sse = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double residual = y[i];
    for (size_t j = 0; j < p; ++j) residual -= design[i * p + j] * qty[j];
    sse += residual * residual;
  }
  if (!isfinite(sse)) return CRPX_ERROR_OVERFLOW;
  double sigma2 = sse / (double)n;
  if (!(sigma2 > 0.0)) return CRPX_ERROR_INVALID_ARGUMENT;
  result->sigma2 = sigma2;
  result->log_likelihood = -0.5 * ((double)n * (BT_LOG_2PI + log(sigma2) + 1.0) + logdet);
  if (!isfinite(result->log_likelihood)) return CRPX_ERROR_OVERFLOW;

  /* Optimisation only needs the profile likelihood. Invert R by triangular
   * solves for the final fit, using the squared row norms of R^-1 for the
   * diagonal of (R^T R)^-1. */
  if (!result->coefficients) return CRPX_OK;
  for (size_t j = p; j-- > 0;) {
    double value = qty[j];
    for (size_t k = j + 1; k < p; ++k) value -= r[j * p + k] * result->coefficients[k];
    result->coefficients[j] = value / r[j * p + j];
    if (!isfinite(result->coefficients[j])) return CRPX_ERROR_OVERFLOW;
  }
  double *work = qty;
  for (size_t column = 0; column < p; ++column) {
    for (size_t j = 0; j < p; ++j) work[j] = j == column ? 1.0 : 0.0;
    for (size_t j = p; j-- > 0;) {
      for (size_t k = j + 1; k < p; ++k) work[j] -= r[j * p + k] * work[k];
      work[j] /= r[j * p + j];
      result->standard_errors[j] += work[j] * work[j];
    }
  }
  for (size_t j = 0; j < p; ++j) {
    result->standard_errors[j] = sqrt(result->standard_errors[j] * sse / (double)(n - p));
    if (!isfinite(result->standard_errors[j])) return CRPX_ERROR_OVERFLOW;
  }
  return CRPX_OK;
}

static crpx_status gls_profile(gls_workspace *gls, double x, double *ll)
{
  bt_pgls_result profile = {0};
  crpx_status status = gls_eval(gls, x, &profile);
  *ll = profile.log_likelihood;
  return status;
}

static crpx_status gls_estimate_lambda(gls_workspace *gls, double *lambda, unsigned *flags)
{
  if (!gls->shared_history) {
    *lambda = 0.0;
    *flags |= BT_FIT_NONIDENTIFIABLE;
    return CRPX_OK;
  }
  enum { GRID = 24 };
  double values[GRID + 1], best = -INFINITY, worst = INFINITY;
  for (size_t i = 0; i <= GRID; ++i) {
    double x = (double)i / GRID;
    crpx_status status = gls_profile(gls, x, &values[i]);
    if (status != CRPX_OK) return status;
    if (values[i] > best) { best = values[i]; *lambda = x; }
    worst = fmin(worst, values[i]);
  }
  if (best - worst <= 128.0 * DBL_EPSILON * fmax(1.0, fabs(best))) {
    *lambda = 0.0;
    *flags |= BT_FIT_NONIDENTIFIABLE;
    return CRPX_OK;
  }
  /* Refine each local maximum on the grid. Include both end points since the
   * ML estimate often occurs exactly on a boundary. */
  static const double golden = 0.6180339887498948482;
  for (size_t i = 0; i <= GRID; ++i) {
    if ((i && values[i - 1] > values[i]) || (i < GRID && values[i + 1] > values[i])) continue;
    if ((i && values[i - 1] == values[i]) && (i < GRID && values[i + 1] == values[i])) continue;
    double a = i ? (double)(i - 1) / GRID : 0.0;
    double b = i < GRID ? (double)(i + 1) / GRID : 1.0;
    double c = b - golden * (b - a), d = a + golden * (b - a), fc, fd;
    crpx_status status = gls_profile(gls, c, &fc);
    if (status == CRPX_OK) status = gls_profile(gls, d, &fd);
    if (status != CRPX_OK) return status;
    while (b - a > 1.0e-7) {
      if (fc > best) { best = fc; *lambda = c; }
      if (fd > best) { best = fd; *lambda = d; }
      if (fc > fd) {
        b = d; d = c; fd = fc; c = b - golden * (b - a);
        status = gls_profile(gls, c, &fc);
      } else {
        a = c; c = d; fc = fd; d = a + golden * (b - a);
        status = gls_profile(gls, d, &fd);
      }
      if (status != CRPX_OK) return status;
    }
    if (fc > best) { best = fc; *lambda = c; }
    if (fd > best) { best = fd; *lambda = d; }
  }
  if (*lambda == 0.0 || *lambda == 1.0) *flags |= BT_FIT_BOUNDARY;
  return CRPX_OK;
}

static crpx_status gls_fit(gls_workspace *gls, double lambda, bt_pgls_result *result)
{
  result->tips = gls->n;
  result->parameters = gls->p;
  result->coefficients = calloc(gls->p, sizeof(*result->coefficients));
  result->standard_errors = calloc(gls->p, sizeof(*result->standard_errors));
  if (!result->coefficients || !result->standard_errors) return CRPX_ERROR_ALLOCATION;
  return gls_eval(gls, lambda, result);
}

crpx_status bt_pgls(const crpx_tree *tree, const double *response, const double *predictors,
                   size_t columns, bt_pgls_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  gls_workspace gls = {0};
  crpx_status status = gls_prepare(&gls, tree, response, predictors, columns);
  if (status == CRPX_OK) {
    bt_pgls_result *result = calloc(1, sizeof(*result));
    status = result ? gls_fit(&gls, 1.0, result) : CRPX_ERROR_ALLOCATION;
    if (status == CRPX_OK) *out = result;
    else bt_pgls_free(result);
  }
  gls_clear(&gls);
  return status;
}

/* Modified Lentz evaluation of the incomplete beta continued fraction.
 * Student's two-sided tail uses I_{nu/(nu+t^2)}(nu/2, 1/2). */
static double beta_fraction(double a, double b, double x)
{
  const double floor = DBL_MIN / DBL_EPSILON;
  double c = 1.0, d = 1.0 - (a + b) * x / (a + 1.0);
  if (fabs(d) < floor) d = copysign(floor, d);
  d = 1.0 / d;
  double f = d;
  for (int m = 1; m <= 10000; ++m) {
    double k = 2.0 * m;
    double even = m * (b - m) * x / ((a + k - 1.0) * (a + k));
    double odd = -(a + m) * (a + b + m) * x / ((a + k) * (a + k + 1.0));
    d = 1.0 + even * d; c = 1.0 + even / c;
    if (fabs(d) < floor) d = copysign(floor, d);
    if (fabs(c) < floor) c = copysign(floor, c);
    d = 1.0 / d;
    f *= d * c;
    d = 1.0 + odd * d; c = 1.0 + odd / c;
    if (fabs(d) < floor) d = copysign(floor, d);
    if (fabs(c) < floor) c = copysign(floor, c);
    d = 1.0 / d;
    double step = d * c;
    f *= step;
    if (fabs(step - 1.0) <= 8.0 * DBL_EPSILON) return f;
  }
  return NAN;
}

static double student_two_sided(double t, size_t df)
{
  if (t == 0.0) return 1.0;
  if (isinf(t)) return 0.0;
  if (isnan(t)) return NAN;
  double a = 0.5 * (double)df, b = 0.5;
  double z = fabs(t) / sqrt((double)df);
  double x, y;
  if (z <= 1.0) {
    double z2 = z * z;
    y = z2 / (1.0 + z2); x = 1.0 - y;
  } else {
    double reciprocal = 1.0 / z, z2 = reciprocal * reciprocal;
    x = z2 / (1.0 + z2); y = 1.0 - x;
  }
  if (y == 0.0) return 1.0;
  double ratio = a < 10000.0 ? crpx_lgammafn(a + b, NULL) - crpx_lgammafn(a, NULL)
                             : 0.5 * log(a) - 0.125 / a;
  double logx = x == 0.0 ? -2.0 * log(z) : x < 0.5 ? log(x) : log1p(-y);
  double kernel = ratio - crpx_lgammafn(b, NULL) + a * logx + b * (y < 0.5 ? log(y) : log1p(-x));
  bool complement = y < (b + 1.0) / (a + b + 2.0);
  double fraction = complement ? beta_fraction(b, a, y) : beta_fraction(a, b, x);
  if (!(fraction > 0.0) || !isfinite(fraction)) return NAN;
  double tail = kernel + log(fraction) - log(complement ? b : a);
  return complement ? fmax(0.0, -expm1(tail)) : fmin(1.0, exp(tail));
}

void bt_lambda_free(bt_lambda_result *result)
{
  if (!result) return;
  free(result->fit.coefficients); free(result->fit.standard_errors);
  free(result->t_scores); free(result->coefficient_p_values);
  free(result);
}

crpx_status bt_pgls_lambda(const crpx_tree *tree, const double *response, const double *predictors,
                          size_t columns, double lambda, bt_lambda_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!isnan(lambda) && !(lambda >= 0.0 && lambda <= 1.0)) return CRPX_ERROR_INVALID_ARGUMENT;
  gls_workspace gls = {0};
  bt_lambda_result *result = NULL;
  crpx_status status = gls_prepare(&gls, tree, response, predictors, columns);
  if (status != CRPX_OK) goto done;
  result = calloc(1, sizeof(*result));
  if (!result) { status = CRPX_ERROR_ALLOCATION; goto done; }
  if (isnan(lambda)) {
    status = gls_estimate_lambda(&gls, &lambda, &result->flags);
    if (status != CRPX_OK) goto done;
  }
  result->lambda = lambda;
  status = gls_fit(&gls, lambda, &result->fit);
  if (status != CRPX_OK) goto done;
  result->t_scores = malloc(gls.p * sizeof(*result->t_scores));
  result->coefficient_p_values = malloc(gls.p * sizeof(*result->coefficient_p_values));
  if (!result->t_scores || !result->coefficient_p_values) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t j = 0; j < gls.p; ++j) {
    double t = result->fit.coefficients[j] / result->fit.standard_errors[j];
    /* These tests use the original residual degrees of freedom and condition
     * on the fitted or fixed lambda, as in standard GLS coefficient summaries. */
    result->t_scores[j] = t;
    result->coefficient_p_values[j] = student_two_sided(t, gls.n - gls.p);
  }
  *out = result; result = NULL;
done:
  bt_lambda_free(result);
  gls_clear(&gls);
  return status;
}
