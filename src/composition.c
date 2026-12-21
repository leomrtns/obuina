/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

crpx_status bt_composition_transform(const double *parts, size_t count, bt_composition_method method,
                                     size_t reference, double *coordinates)
{
  if (!parts || !coordinates || count < 2 ||
      (method != BT_COMPOSITION_CLR && method != BT_COMPOSITION_ILR && method != BT_COMPOSITION_ALR) ||
      (method == BT_COMPOSITION_ALR && reference >= count)) return CRPX_ERROR_INVALID_ARGUMENT;
  if (count > SIZE_MAX / sizeof(*parts)) return CRPX_ERROR_OVERFLOW;
  for (size_t i = 0; i < count; ++i)
    if (!isfinite(parts[i]) || parts[i] <= 0) return CRPX_ERROR_INVALID_ARGUMENT;

  if (method == BT_COMPOSITION_ALR) {
    long double denominator = logl(parts[reference]);
    size_t j = 0;
    for (size_t i = 0; i < count; ++i)
      if (i != reference) coordinates[j++] = (double)(logl(parts[i]) - denominator);
  } else if (method == BT_COMPOSITION_ILR) {
    long double mean = logl(parts[0]);
    for (size_t i = 1; i < count; ++i) {
      long double value = logl(parts[i]);
      coordinates[i - 1] = (double)(sqrtl((long double)i / (i + 1)) * (mean - value));
      mean += (value - mean) / (i + 1);
    }
  } else {
    long double mean = 0;
    for (size_t i = 0; i < count; ++i) mean += (logl(parts[i]) - mean) / (i + 1);
    for (size_t i = 0; i < count; ++i) coordinates[i] = (double)(logl(parts[i]) - mean);
  }
  return CRPX_OK;
}

crpx_status bt_composition_clr_noise(const double *parts, const double *weighted_squares,
                                     size_t count, double *noise)
{
  if (!parts || !weighted_squares || !noise || count < 2) return CRPX_ERROR_INVALID_ARGUMENT;
  if (count > SIZE_MAX / sizeof(*parts)) return CRPX_ERROR_OVERFLOW;
  long double sum = 0;
  for (size_t i = 0; i < count; ++i) {
    if (!isfinite(parts[i]) || parts[i] <= 0 || !isfinite(weighted_squares[i]) || weighted_squares[i] < 0)
      return CRPX_ERROR_INVALID_ARGUMENT;
    sum += ((long double)weighted_squares[i] / parts[i]) / parts[i];
  }
  sum *= 1 - 1 / (long double)count;
  if (!isfinite(sum) || sum > DBL_MAX) return CRPX_ERROR_OVERFLOW;
  *noise = (double)sum;
  return CRPX_OK;
}

void bt_composition_pic_free(bt_composition_pic_result *result)
{
  if (!result) return;
  free(result->node);
  free(result->variance);
  free(result->squared_norm);
  free(result->noise);
  free(result->covariate);
  free(result->difference);
  free(result);
}

static crpx_status store_number(long double value, double *output)
{
  if (!isfinite(value) || fabsl(value) > DBL_MAX) return CRPX_ERROR_OVERFLOW;
  *output = (double)value;
  return CRPX_OK;
}

static crpx_status combine_vectors(double *current, const double *left, const double *right,
                                   size_t dimensions, double variance, double left_weight,
                                   double right_weight, double *squared_norm)
{
  long double norm = 0, scale = sqrtl(variance);
  for (size_t j = 0; j < dimensions; ++j) {
    long double contrast = ((long double)left[j] - right[j]) / scale;
    norm += contrast * contrast;
    crpx_status status = store_number((long double)left_weight * left[j] +
                                      (long double)right_weight * right[j], &current[j]);
    if (status != CRPX_OK) return status;
  }
  return store_number(norm, squared_norm);
}

crpx_status bt_composition_pic(const crpx_tree *tree, const double *coordinates, size_t dimensions,
                               const double *covariate, const double *tip_noise,
                               bt_composition_pic_result **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  if (!tree || !coordinates || !dimensions) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_status status = crpx_tree_validate_policy(tree, CRPX_TREE_REQUIRE_ROOTED |
    CRPX_TREE_REQUIRE_COMPLETE_LENGTHS | CRPX_TREE_REQUIRE_NONNEGATIVE_LENGTHS);
  if (status != CRPX_OK) return status;
  size_t nodes = crpx_tree_node_count(tree), tips = crpx_tree_leaf_count(tree);
  if (tips < 2) return CRPX_ERROR_TOPOLOGY;
  if (nodes > SIZE_MAX / sizeof(double) / dimensions || nodes > SIZE_MAX / sizeof(crpx_node_id))
    return CRPX_ERROR_OVERFLOW;

  crpx_tree_workspace *workspace = NULL;
  bt_composition_pic_result *result = calloc(1, sizeof(*result));
  double *states = malloc(nodes * dimensions * sizeof(*states));
  double *effective_edge = malloc(nodes * sizeof(*effective_edge));
  double *ancestral_covariate = covariate ? malloc(nodes * sizeof(*ancestral_covariate)) : NULL;
  double *ancestral_noise = tip_noise ? malloc(nodes * sizeof(*ancestral_noise)) : NULL;
  if (!result || !states || !effective_edge || (covariate && !ancestral_covariate) ||
      (tip_noise && !ancestral_noise)) {
    status = CRPX_ERROR_ALLOCATION; goto done;
  }
  size_t count = tips - 1;
  result->node = malloc(count * sizeof(*result->node));
  result->variance = malloc(count * sizeof(*result->variance));
  result->squared_norm = malloc(count * sizeof(*result->squared_norm));
  result->noise = tip_noise ? malloc(count * sizeof(*result->noise)) : NULL;
  result->covariate = covariate ? malloc(count * sizeof(*result->covariate)) : NULL;
  result->difference = covariate ? malloc(count * sizeof(*result->difference)) : NULL;
  if (!result->node || !result->variance || !result->squared_norm || (tip_noise && !result->noise) ||
      (covariate && (!result->covariate || !result->difference))) {
    status = CRPX_ERROR_ALLOCATION; goto done;
  }
  status = crpx_tree_workspace_new(CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh(workspace, tree);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *postorder = crpx_tree_workspace_postorder(workspace);
  crpx_node_id root = crpx_tree_root(tree);

  for (size_t i = 0; i < nodes; ++i) {
    crpx_node_id node = postorder[i], left = crpx_tree_first_child(tree, node);
    double *current = states + (size_t)node * dimensions;
    double inherited_variance = 0, length = 0;
    if (node != root) {
      status = crpx_tree_branch_length(tree, node, &length);
      if (status != CRPX_OK) goto done;
    }
    if (left == CRPX_NODE_NONE) {
      memcpy(current, coordinates + (size_t)node * dimensions, dimensions * sizeof(*current));
      for (size_t j = 0; j < dimensions; ++j)
        if (!isfinite(current[j])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
      if (covariate) {
        if (!isfinite(covariate[node])) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
        ancestral_covariate[node] = covariate[node];
      }
      if (tip_noise) {
        if (!isfinite(tip_noise[node]) || tip_noise[node] < 0) {
          status = CRPX_ERROR_INVALID_ARGUMENT; goto done;
        }
        ancestral_noise[node] = tip_noise[node];
      }
    } else {
      const double *a = states + (size_t)left * dimensions;
      crpx_node_id right = crpx_tree_next_sibling(tree, left);
      if (right == CRPX_NODE_NONE) {
        memcpy(current, a, dimensions * sizeof(*current));
        inherited_variance = effective_edge[left];
        if (covariate) ancestral_covariate[node] = ancestral_covariate[left];
        if (tip_noise) ancestral_noise[node] = ancestral_noise[left];
      } else {
        if (crpx_tree_next_sibling(tree, right) != CRPX_NODE_NONE || result->count >= count) {
          status = CRPX_ERROR_TOPOLOGY; goto done;
        }
        double va = effective_edge[left], vb = effective_edge[right], v = va + vb;
        if (!isfinite(v)) { status = CRPX_ERROR_OVERFLOW; goto done; }
        if (v <= 0) { status = CRPX_ERROR_OUT_OF_RANGE; goto done; }
        double wa = vb / v, wb = va / v;
        size_t k = result->count++;
        status = combine_vectors(current, a, states + (size_t)right * dimensions, dimensions,
                                 v, wa, wb, &result->squared_norm[k]);
        if (status != CRPX_OK) goto done;
        result->node[k] = node;
        result->variance[k] = v;
        inherited_variance = wa * va;
        if (covariate) {
          double ca = ancestral_covariate[left], cb = ancestral_covariate[right];
          status = store_number((long double)wa * ca + (long double)wb * cb, &ancestral_covariate[node]);
          if (status == CRPX_OK) status = store_number(fabsl((long double)ca - cb), &result->difference[k]);
          if (status != CRPX_OK) goto done;
          result->covariate[k] = ancestral_covariate[node];
        }
        if (tip_noise) {
          long double sa = ancestral_noise[left], sb = ancestral_noise[right];
          status = store_number((sa + sb) / v, &result->noise[k]);
          if (status == CRPX_OK)
            status = store_number((long double)wa * wa * sa + (long double)wb * wb * sb,
                                  &ancestral_noise[node]);
          if (status != CRPX_OK) goto done;
        }
      }
    }
    if (node != root) {
      effective_edge[node] = length + inherited_variance;
      if (!isfinite(effective_edge[node])) { status = CRPX_ERROR_OVERFLOW; goto done; }
    }
  }
  *out = result; result = NULL;
 done:
  crpx_tree_workspace_free(workspace);
  bt_composition_pic_free(result);
  free(states);
  free(effective_edge);
  free(ancestral_covariate);
  free(ancestral_noise);
  return status;
}
