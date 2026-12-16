/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void close_to(double actual, double expected, double tolerance)
{
  if (!(fabs(actual - expected) <= tolerance)) {
    fprintf(stderr, "Expected %.16g, received %.16g\n", expected, actual);
    abort();
  }
}

static crpx_tree *parse(const char *newick)
{
  crpx_tree *tree = NULL;
  size_t offset;
  assert(crpx_tree_from_newick(newick, &tree, &offset) == CRPX_OK);
  return tree;
}

static void set_data(const crpx_tree *tree, const double *data, double *response, double *predictor)
{
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i) {
    const char *name = crpx_tree_label(tree, (crpx_node_id)i);
    size_t j = name && name[0] >= 'A' && name[0] <= 'F' ? (size_t)(name[0] - 'A') : 6;
    response[i] = j < 6 ? data[j] : NAN;
    predictor[i] = j < 6 ? (double)j : NAN;
  }
}

static void unequal_tip_depths(void)
{
  crpx_tree *tree = parse("((A:1,B:2,C:3)I:2,(D:1,E:2)J:1,F:2)R;");
  const double middle[] = {-7, -4, -3, 4, 0, -1};
  double y[9], x[9];
  assert(crpx_tree_node_count(tree) == 9);
  set_data(tree, middle, y, x);

  /* Reference from dense normal equations on the following explicit C.
   * Its diagonal is (3,4,5,2,3,2), and it has off-diagonal blocks of 2
   * for tips A-C and 1 for D-E. Apply lambda to the off-diagonals only. */
  bt_lambda_result *result = NULL;
  assert(bt_pgls_lambda(tree, y, x, 1, 0.37, &result) == CRPX_OK);
  assert(result->fit.tips == 6 && result->fit.parameters == 2 && result->flags == 0);
  close_to(result->fit.log_likelihood, -14.98699132345473, 2e-12);
  close_to(result->fit.sigma2, 2.9503239241458474, 2e-12);
  close_to(result->fit.coefficients[0], -4.313861022281425, 2e-12);
  close_to(result->fit.coefficients[1], 1.1340975978477141, 2e-12);
  close_to(result->fit.standard_errors[0], 3.0708823472940674, 2e-12);
  close_to(result->fit.standard_errors[1], 0.8766862427743844, 2e-12);
  close_to(result->t_scores[1], 1.2936185633057489, 2e-12);
  close_to(result->coefficient_p_values[1], 0.2654419577770067, 2e-12);
  bt_lambda_free(result);

  assert(bt_pgls_lambda(tree, y, x, 1, 0.0, &result) == CRPX_OK);
  /* On unequal tip depths lambda=0 is weighted least squares, not OLS. */
  close_to(result->fit.coefficients[1], 1.2640973630831653, 2e-12);
  bt_lambda_free(result);

  assert(bt_pgls_lambda(tree, y, x, 1, NAN, &result) == CRPX_OK);
  assert(result->flags == 0);
  close_to(result->lambda, 0.5806045081754775, 2e-6);
  close_to(result->fit.log_likelihood, -14.980836035939435, 2e-12);
  bt_lambda_free(result);

  const double lower[] = {-6, -3, 6, 7, -4, 7}, upper[] = {-4, -5, 0, -1, -2, 6};
  set_data(tree, lower, y, x);
  assert(bt_pgls_lambda(tree, y, x, 1, NAN, &result) == CRPX_OK);
  assert(result->flags == BT_FIT_BOUNDARY && result->lambda == 0.0);
  bt_lambda_free(result);
  set_data(tree, upper, y, x);
  assert(bt_pgls_lambda(tree, y, x, 1, NAN, &result) == CRPX_OK);
  assert(result->flags == BT_FIT_BOUNDARY && result->lambda == 1.0);

  bt_pgls_result *legacy = NULL;
  assert(bt_pgls(tree, y, x, 1, &legacy) == CRPX_OK);
  assert(legacy->log_likelihood == result->fit.log_likelihood);
  assert(legacy->coefficients[1] == result->fit.coefficients[1]);
  bt_pgls_free(legacy);
  bt_lambda_free(result);
  assert(bt_pgls_lambda(tree, y, x, 1, 1.01, &result) == CRPX_ERROR_INVALID_ARGUMENT && !result);
  crpx_tree_free(tree);
}

static void missing_tips_and_unidentifiable_profile(void)
{
  crpx_tree *tree = parse("((A:1,B:2,C:3)I:2,(D:1,E:2)J:1,F:2)R;");
  const double data[] = {1, NAN, NAN, 4, NAN, 2};
  double y[9], x[9];
  set_data(tree, data, y, x);
  bt_lambda_result *fit = NULL;
  assert(bt_pgls_lambda(tree, y, x, 1, NAN, &fit) == CRPX_OK);
  assert(fit->fit.tips == 3);
  assert(fit->flags == BT_FIT_NONIDENTIFIABLE && fit->lambda == 0.0);
  const double cauchy = 2.0 * atan(1.0 / fabs(fit->t_scores[1])) / 3.14159265358979323846;
  close_to(fit->coefficient_p_values[1], cauchy, 2e-12);
  bt_lambda_free(fit);
  crpx_tree_free(tree);
}

int main(void)
{
  unequal_tip_depths();
  missing_tips_and_unidentifiable_profile();
  return 0;
}
