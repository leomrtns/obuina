/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static crpx_tree *parse(const char *text)
{
  crpx_tree *tree = NULL;
  assert(crpx_tree_from_newick(text, &tree, NULL) == CRPX_OK);
  return tree;
}

static crpx_node_id named(const crpx_tree *tree, const char *label)
{
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i) {
    const char *name = crpx_tree_label(tree, (crpx_node_id)i);
    if (name && !strcmp(name, label)) return (crpx_node_id)i;
  }
  abort();
}

static void close_to(double actual, double expected, double tolerance)
{
  if (!(fabs(actual - expected) <= tolerance * fmax(1.0, fabs(expected)))) {
    fprintf(stderr, "Expected %.17g, received %.17g\n", expected, actual);
    abort();
  }
}

static void null_covariance(void)
{
  crpx_tree *tree = parse("((A:1,B:1)L:1,(C:1,D:1)R:1);");
  double y[7] = {0};
  const double alpha = 0.7;
  y[named(tree, "A")] = -3.0;
  y[named(tree, "B")] = -1.0;
  y[named(tree, "C")] = 1.0;
  y[named(tree, "D")] = 3.0;
  const bt_shiva_options options = { .alpha = alpha, .optimum_penalty = 1e6, .variance_penalty = 1e6 };
  bt_shiva_result *fit = NULL;
  assert(bt_shiva_fit(tree, y, &options, &fit) == CRPX_OK);
  assert(fit->nodes == 7 && fit->tips == 4 && fit->parameters == 2 && fit->flags == 0);
  /* The unit diffusion covariance has two independent 2x2 blocks.
   * Diagonals are v, sibling off-diagonals are c, and each pair gives
   * orthogonal sum and difference eigenvectors with eigenvalues v+c, v-c. */
  double v = -expm1(-4.0 * alpha) / (2.0 * alpha);
  double c = exp(-2.0 * alpha) * (-expm1(-2.0 * alpha) / (2.0 * alpha));
  double sigma2 = (16.0 / (v + c) + 4.0 / (v - c)) / 4.0;
  double likelihood = -0.5 * (4.0 * (log(2.0 * acos(-1.0) * sigma2) + 1.0) + 2.0 * log(v * v - c * c));
  close_to(fit->root_mean, 0.0, 2e-12);
  close_to(fit->sigma2, sigma2, 2e-12);
  close_to(fit->log_likelihood, likelihood, 2e-12);
  close_to(fit->bic, -2.0 * likelihood + 2.0 * log(4.0), 2e-12);
  for (size_t b = 0; b < fit->nodes; ++b) {
    assert(fit->optimum_shift[b] == 0.0 && fit->variance_shift[b] == 0.0);
    close_to(fit->edge_variance[b], sigma2, 2e-12);
  }
  bt_shiva_free(fit);

  /* With a missing tip the likelihood still uses the original root and height,
   * and a physically pruned copy gives the same result for the retained tips. */
  y[named(tree, "B")] = NAN;
  fit = NULL;
  assert(bt_shiva_fit(tree, y, &options, &fit) == CRPX_OK && fit->tips == 3);
  crpx_tree *pruned = parse("(A:2,(C:1,D:1)R:1);");
  double short_y[5] = {0};
  short_y[named(pruned, "A")] = -3.0;
  short_y[named(pruned, "C")] = 1.0;
  short_y[named(pruned, "D")] = 3.0;
  bt_shiva_result *without = NULL;
  assert(bt_shiva_fit(pruned, short_y, &options, &without) == CRPX_OK);
  close_to(fit->sigma2, without->sigma2, 2e-12);
  close_to(fit->log_likelihood, without->log_likelihood, 2e-12);
  bt_shiva_free(without);
  bt_shiva_free(fit);
  crpx_tree_free(pruned);
  crpx_tree_free(tree);
}

static void separate_shifts(void)
{
  /* The M clade centres on 6, whereas L and N centre on 0. The N clade
   * has larger within-clade dispersion. Positive lengths and equal tip
   * depths keep the two shifts on distinct, well-supported branches. */
  crpx_tree *tree = parse("((A:0.7,B:0.7,C:0.7,D:0.7,E:0.7,F:0.7,G:0.7,H:0.7)L:1.3,"
                         "(I:0.7,J:0.7,K:0.7,L2:0.7,M2:0.7,N2:0.7,O:0.7,P:0.7)M:1.3,"
                         "(Q:0.7,R:0.7,S:0.7,T:0.7,U:0.7,V:0.7,W:0.7,X:0.7)N:1.3);");
  const char *const tips[] = { "A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L2",
                               "M2", "N2", "O", "P", "Q", "R", "S", "T", "U", "V", "W", "X" };
  const double observations[] = { -0.45,-0.35,-0.25,-0.15,0.15,0.25,0.35,0.45,
                                  5.55,5.65,5.75,5.85,6.15,6.25,6.35,6.45,
                                  -3.9,-2.9,-2.1,-1.4,1.4,2.1,2.9,3.9 };
  double y[28] = {0};
  for (size_t i = 0; i < sizeof(tips) / sizeof(*tips); ++i) y[named(tree, tips[i])] = observations[i];
  const bt_shiva_options options = { .alpha = 0.65, .optimum_penalty = NAN, .variance_penalty = NAN };
  bt_shiva_result *fit = NULL;
  assert(bt_shiva_fit(tree, y, &options, &fit) == CRPX_OK);
  assert(fit->nodes == 28 && fit->tips == 24 && fit->parameters == 4 && fit->flags == 0);
  const crpx_node_id m = named(tree, "M"), n = named(tree, "N");
  assert(fit->optimum_shift[m] > 0.0 && fit->variance_shift[n] > 0.0);
  for (size_t b = 0; b < fit->nodes; ++b) {
    assert(fit->edge_variance[b] > 0.0);
    if (b != m) assert(fit->optimum_shift[b] == 0.0);
    if (b != n) assert(fit->variance_shift[b] == 0.0);
  }

  /* Direct bivariate-mode decomposition for each star clade.
   * Covariance in a clade has eigenvalues v_terminal (seven contrasts)
   * and v_terminal + 8*v_internal (one common direction). This independently
   * checks the heterogeneous variance fit and the mapping from beta to Δθ. */
  double nll = 0.0;
  const double q_leaf = -expm1(-2.0 * options.alpha * 0.7) / (2.0 * options.alpha);
  const double q_clade = exp(-2.0 * options.alpha * 0.7) *
    (-expm1(-2.0 * options.alpha * 1.3) / (2.0 * options.alpha));
  const char *clade[] = {"L", "M", "N"};
  for (size_t group = 0; group < 3; ++group) {
    const crpx_node_id b = named(tree, clade[group]);
    const double rate = fit->edge_variance[b];
    const double tip_variance = rate * q_leaf;
    const double common_variance = tip_variance + 8.0 * rate * q_clade;
    const double mean = fit->root_mean + (-expm1(-options.alpha * 2.0)) * fit->optimum_shift[b];
    double residual_sum = 0.0, centred_sum = 0.0;
    for (size_t i = 0; i < 8; ++i) {
      const double residual = observations[8 * group + i] - mean;
      residual_sum += residual;
      centred_sum += residual * residual;
    }
    const double common_square = residual_sum * residual_sum / 8.0;
    nll += 0.5 * (8.0 * log(2.0 * acos(-1.0)) + 7.0 * log(tip_variance) + log(common_variance) +
                 (centred_sum - common_square) / tip_variance + common_square / common_variance);
  }
  close_to(fit->log_likelihood, -nll, 2e-12);
  bt_shiva_free(fit);
  crpx_tree_free(tree);
}

static void invalid_tree(void)
{
  crpx_tree *tree = parse("(A:1,B:1,C:2);");
  double y[] = {0.0, 1.0, 2.0, 3.0};
  bt_shiva_result sentinel = {0};
  bt_shiva_result *out = &sentinel;
  assert(bt_shiva_fit(tree, y, NULL, &out) == CRPX_ERROR_UNSUPPORTED && out == NULL);
  crpx_tree_free(tree);
}

int main(void)
{
  null_covariance();
  separate_shifts();
  invalid_tree();
  return 0;
}
