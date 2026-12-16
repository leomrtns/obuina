/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double log_2pi = 1.83787706640934548356;

static void near(double actual, double expected, double tolerance)
{
  assert(isfinite(actual) && isfinite(expected));
  assert(fabs(actual - expected) <= tolerance * fmax(1, fabs(expected)));
}

static crpx_tree *parse(const char *newick)
{
  crpx_tree *tree = NULL;
  assert(crpx_tree_from_newick(newick, &tree, NULL) == CRPX_OK);
  return tree;
}

static crpx_node_id find_node(const crpx_tree *tree, const char *label)
{
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i) {
    const char *name = crpx_tree_label(tree, (crpx_node_id)i);
    if (name && !strcmp(name, label)) return (crpx_node_id)i;
  }
  assert(0);
  return CRPX_NODE_NONE;
}

static void brownian_and_morley(void)
{
  crpx_tree *tree = parse("((A:1,B:2)X:2,C:3)R;");
  double values[5] = {NAN, NAN, NAN, NAN, NAN};
  values[find_node(tree, "A")] = 2;
  values[find_node(tree, "B")] = 6;
  values[find_node(tree, "C")] = 1;
  bt_brownian_result *old = NULL;
  bt_gaussian_result *native = NULL, *morley = NULL;
  assert(bt_brownian_fit(tree, values, &old) == CRPX_OK);
  assert(bt_gaussian_fit(tree, values, BT_METHOD_BROWNIAN, NULL, &native) == CRPX_OK);
  assert(bt_gaussian_fit(tree, values, BT_METHOD_MORLEY_BM, NULL, &morley) == CRPX_OK);
  near(native->root, old->root_mean, 1e-12);
  near(native->sigma2, old->sigma2, 1e-12);
  near(native->log_likelihood, old->log_likelihood, 1e-12);
  near(morley->sigma2, native->sigma2 * 3 / 4, 1e-12);
  near(morley->likelihood_sigma2, native->sigma2, 1e-12);
  near(morley->log_likelihood, native->log_likelihood, 1e-12);
  assert(native->parameters == 2 && morley->flags == BT_FIT_COMPATIBILITY);
  double complete_sse = 0;
  for (size_t i = 0; i < native->nodes; ++i) {
    near(native->mean[i], old->mean[i], 1e-12);
    crpx_node_id parent = crpx_tree_parent(tree, (crpx_node_id)i);
    if (parent == CRPX_NODE_NONE) continue;
    double length;
    assert(crpx_tree_branch_length(tree, (crpx_node_id)i, &length) == CRPX_OK);
    double change = morley->mean[i] - morley->mean[parent];
    complete_sse += change * change / length;
  }
  near(morley->sigma2, complete_sse / (double)(native->nodes - 1), 1e-12);
  bt_brownian_free(old);
  bt_gaussian_free(native);
  bt_gaussian_free(morley);
  crpx_tree_free(tree);
}

static double absolute_variance(double time, double alpha, double decay)
{
  if (2 * alpha == decay) return time * exp(-decay * time);
  return (exp(-decay * time) - exp(-2 * alpha * time)) / (2 * alpha - decay);
}

static void covariance_example(double alpha, double decay, bt_method method, bool stationary)
{
  crpx_tree *tree = parse("((A:1,B:2)X:0.75,C:2.1)R;");
  double depths[] = {1.75, 2.75, 2.1};
  double residuals[3], l[3][3] = {{0}};
  const double observations[] = {3.8, 0.9, 2.5};
  double values[5] = {NAN, NAN, NAN, NAN, NAN};
  const double root = 1.3, optimum = stationary ? root : 2.8;
  bt_gaussian_options options = {
    .alpha = alpha, .decay = decay, .root = root, .optimum = optimum, .stationary_root = stationary
  };
  for (size_t i = 0; i < 3; ++i) {
    char label[] = {(char)('A' + i), '\0'};
    values[find_node(tree, label)] = observations[i];
    residuals[i] = observations[i] - (optimum + (root - optimum) * exp(-alpha * depths[i]));
  }
  double logdet = 0, rss = 0;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j <= i; ++j) {
      double shared = i == j ? depths[i] : (i == 1 && j == 0 ? .75 : 0);
      double covariance = absolute_variance(shared, alpha, decay)
        * exp(-alpha * (depths[i] + depths[j] - 2 * shared));
      if (stationary) covariance += exp(-alpha * (depths[i] + depths[j])) / (2 * alpha);
      for (size_t k = 0; k < j; ++k) covariance -= l[i][k] * l[j][k];
      l[i][j] = i == j ? sqrt(covariance) : covariance / l[j][j];
    }
    logdet += 2 * log(l[i][i]);
    for (size_t j = 0; j < i; ++j) residuals[i] -= l[i][j] * residuals[j];
    residuals[i] /= l[i][i];
    rss += residuals[i] * residuals[i];
  }
  bt_gaussian_result *fit = NULL;
  assert(bt_gaussian_fit(tree, values, method, &options, &fit) == CRPX_OK);
  assert(fit->parameters == 1 && fit->tips == 3);
  near(fit->sigma2, rss / 3, 1e-12);
  near(fit->log_likelihood, -.5 * (logdet + 3 * (log_2pi + log(rss / 3) + 1)), 1e-12);
  if (method == BT_METHOD_EHD) {
    double peak = decay == 2 * alpha ? .5 / alpha : log(decay / (2 * alpha)) / (decay - 2 * alpha);
    near(fit->peak_time, peak, 1e-12);
  }
  bt_gaussian_free(fit);
  crpx_tree_free(tree);
}

static void regime_prediction_and_limits(void)
{
  crpx_tree *tree = parse("((A:1,B:2)X:0.75,C:2.1)R;");
  crpx_node_id a = find_node(tree, "A"), b = find_node(tree, "B"), x = find_node(tree, "X"), c = find_node(tree, "C");
  double values[5] = {NAN, NAN, NAN, NAN, NAN}, mean[5] = {0}, rate[5] = {0};
  values[a] = 4.5; values[c] = 1.2;
  mean[a] = 3; mean[b] = 7; mean[x] = 1.8; mean[c] = 3.4;
  rate[a] = 0.5; rate[b] = 2; rate[x] = 1; rate[c] = 0.7;
  bt_gaussian_options options = {.alpha = .6, .decay = NAN, .root = 2, .optimum = NAN,
    .edge_optimum = mean, .edge_rate = rate};
  bt_gaussian_result *fit = NULL;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_REGIME_OU, &options, &fit) == CRPX_OK);
  double mx = mean[x] + exp(-.6 * .75) * (options.root - mean[x]);
  double ma = mean[a] + exp(-.6) * (mx - mean[a]);
  double vx = absolute_variance(.75, .6, 0);
  double va = exp(-1.2) * vx + rate[a] * absolute_variance(1, .6, 0);
  double gain = exp(-.6) * vx / va;
  double expected_x = mx + gain * (values[a] - ma);
  double variance_x = (vx - gain * gain * va) * fit->sigma2;
  near(fit->mean[x], expected_x, 1e-12);
  near(fit->variance[x], variance_x, 1e-12);
  near(fit->mean[b], mean[b] + exp(-1.2) * (expected_x - mean[b]), 1e-12);
  near(fit->variance[b], exp(-2.4) * variance_x + fit->sigma2 * 2 * absolute_variance(2, .6, 0), 1e-12);
  near(fit->mean[a], values[a], 0);
  assert(fit->variance[a] == 0 && fit->tips == 2 && isnan(fit->optimum));
  bt_gaussian_free(fit);

  options = (bt_gaussian_options){.alpha = 1e-10, .decay = 1e-10, .root = 2, .optimum = 2};
  bt_gaussian_result *bm = NULL, *ehd = NULL;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_BROWNIAN, &options, &bm) == CRPX_OK);
  assert(bt_gaussian_fit(tree, values, BT_METHOD_EHD, &options, &ehd) == CRPX_OK);
  near(ehd->sigma2, bm->sigma2, 1e-8);
  near(ehd->log_likelihood, bm->log_likelihood, 1e-8);
  for (size_t i = 0; i < bm->nodes; ++i) {
    near(ehd->mean[i], bm->mean[i], 1e-8);
    near(ehd->variance[i], bm->variance[i], 1e-8);
  }
  bt_gaussian_free(bm);
  bt_gaussian_free(ehd);
  crpx_tree_free(tree);
}

static void estimated_shapes(void)
{
  crpx_tree *tree = parse("((A:0.5,B:0.5):1.5,(C:1.5,D:1.5):0.5)R;");
  double values[7] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN};
  values[find_node(tree, "A")] = 0; values[find_node(tree, "B")] = 8;
  values[find_node(tree, "C")] = 9; values[find_node(tree, "D")] = 0.2;
  bt_gaussian_result *bm = NULL, *ou = NULL, *eb = NULL, *ehd = NULL;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_BROWNIAN, NULL, &bm) == CRPX_OK);
  assert(bt_gaussian_fit(tree, values, BT_METHOD_OU, NULL, &ou) == CRPX_OK);
  assert(bt_gaussian_fit(tree, values, BT_METHOD_EARLY_BURST, NULL, &eb) == CRPX_OK);
  assert(bt_gaussian_fit(tree, values, BT_METHOD_EHD, NULL, &ehd) == CRPX_OK);
  assert(ou->log_likelihood > bm->log_likelihood && ou->alpha > 0);
  assert(ou->flags & BT_FIT_NONIDENTIFIABLE);
  assert(ehd->log_likelihood >= fmax(ou->log_likelihood, eb->log_likelihood) - 1e-7);
  assert(bm->parameters == 2 && ou->parameters == 3 && eb->parameters == 3 && ehd->parameters == 3);
  assert((ehd->flags & BT_FIT_NONIDENTIFIABLE) && isnan(ehd->peak_time));
  bt_gaussian_options options = {.alpha = .3, .decay = .2, .root = 1, .optimum = 1};
  bt_gaussian_result *a = NULL, *b = NULL;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_EHD, &options, &a) == CRPX_OK);
  options.alpha = .7; options.decay = 1;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_EHD, &options, &b) == CRPX_OK);
  near(a->log_likelihood, b->log_likelihood, 1e-12);
  near(b->sigma2, a->sigma2 * exp(2 * (.7 - .3) * 2), 1e-12);
  bt_gaussian_free(a);
  bt_gaussian_free(b);
  bt_gaussian_free(bm);
  bt_gaussian_free(ou);
  bt_gaussian_free(eb);
  bt_gaussian_free(ehd);
  crpx_tree_free(tree);
}

static void fitted_means_and_invalid_options(void)
{
  crpx_tree *tree = parse("(A:1,B:2,C:3,D:4)R;");
  double values[5] = {NAN, NAN, NAN, NAN, NAN};
  double alpha = .2;
  double left = 0, middle = 0, right = 0, u = 0, v = 0;
  for (size_t i = 0; i < 4; ++i) {
    char label[] = {(char)('A' + i), '\0'};
    double time = (double)i + 1;
    double y = (double)(i * i) + 1;
    values[find_node(tree, label)] = y;
    double root = exp(-alpha * time), optimum = 1 - root;
    double weight = 1 / absolute_variance(time, alpha, 0);
    left += weight * root * root;
    middle += weight * optimum * root;
    right += weight * optimum * optimum;
    u += weight * root * y;
    v += weight * optimum * y;
  }
  double determinant = left * right - middle * middle;
  bt_gaussian_options options = {.alpha = alpha, .decay = NAN, .root = NAN, .optimum = NAN};
  bt_gaussian_result *fit = NULL;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_OU, &options, &fit) == CRPX_OK);
  near(fit->root, (u * right - v * middle) / determinant, 1e-12);
  near(fit->optimum, (v * left - u * middle) / determinant, 1e-12);
  assert(fit->parameters == 3 && fit->flags == 0);
  bt_gaussian_free(fit);
  options.stationary_root = true;
  options.alpha = 0;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_OU, &options, &fit) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(!fit);
  options.alpha = alpha; options.root = 1; options.optimum = 2;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_OU, &options, &fit) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(!fit);
  values[find_node(tree, "A")] = INFINITY;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_BROWNIAN, NULL, &fit) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(!fit);
  values[find_node(tree, "A")] = values[find_node(tree, "B")] = NAN;
  assert(bt_gaussian_fit(tree, values, BT_METHOD_OU, NULL, &fit) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(!fit);
  crpx_tree_free(tree);
}

int main(void)
{
  brownian_and_morley();
  covariance_example(.35, 0, BT_METHOD_OU, false);
  covariance_example(.35, 0, BT_METHOD_OU, true);
  covariance_example(0, .9, BT_METHOD_EARLY_BURST, false);
  covariance_example(.35, .9, BT_METHOD_EHD, false);
  covariance_example(.35, .7, BT_METHOD_EHD, false);
  regime_prediction_and_limits();
  estimated_shapes();
  fitted_means_and_invalid_options();
  return 0;
}
