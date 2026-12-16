/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"
#include <assert.h>
#include <math.h>

static void near(double actual, double expected)
{
  assert(fabs(actual - expected) < 1e-12);
}

static void transforms(void)
{
  double x[] = {2, 8, 16}, y[] = {3, 6, 12}, cx[3], cy[3], ix[2], iy[2], a[2];
  assert(bt_composition_transform(x, 3, BT_COMPOSITION_CLR, 0, cx) == CRPX_OK);
  assert(bt_composition_transform(y, 3, BT_COMPOSITION_CLR, 0, cy) == CRPX_OK);
  near(cx[0] + cx[1] + cx[2], 0);
  near(cx[1] - cx[0], log(4));
  assert(bt_composition_transform(x, 3, BT_COMPOSITION_ILR, 0, ix) == CRPX_OK);
  assert(bt_composition_transform(y, 3, BT_COMPOSITION_ILR, 0, iy) == CRPX_OK);
  double clr_norm = 0, ilr_norm = 0;
  for (size_t i = 0; i < 3; ++i) clr_norm += (cx[i] - cy[i]) * (cx[i] - cy[i]);
  for (size_t i = 0; i < 2; ++i) ilr_norm += (ix[i] - iy[i]) * (ix[i] - iy[i]);
  near(clr_norm, ilr_norm);
  assert(bt_composition_transform(x, 3, BT_COMPOSITION_ALR, 1, a) == CRPX_OK);
  near(a[0], log(0.25));
  near(a[1], log(2));
  assert(bt_composition_clr_noise(x, x, 3, &clr_norm) == CRPX_OK);
  near(clr_norm, (0.5 + 0.125 + 0.0625) * 2 / 3);
  x[1] = 0;
  assert(bt_composition_transform(x, 3, BT_COMPOSITION_CLR, 0, cx) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(bt_composition_clr_noise(x, y, 3, &clr_norm) == CRPX_ERROR_INVALID_ARGUMENT);
}

static void contrasts(void)
{
  crpx_tree *tree = NULL;
  assert(crpx_tree_from_newick("(((A:1):1,B:2):1,(C:1,D:3):2);", &tree, NULL) == CRPX_OK);
  double coordinates[16], covariate[8], noise[8];
  size_t nodes = crpx_tree_node_count(tree);
  assert(nodes == 8);
  const double tip_coordinates[][2] = {{1, 2}, {3, 4}, {4, 0}, {0, 4}};
  const double tip_covariate[] = {2, 4, 8, 0}, tip_noise[] = {0.4, 0.8, 1, 1.4};
  for (size_t node = 0; node < nodes; ++node) {
    const char *label = crpx_tree_label(tree, (crpx_node_id)node);
    if (label && *label) {
      size_t k = (size_t)(*label - 'A');
      coordinates[2 * node] = tip_coordinates[k][0];
      coordinates[2 * node + 1] = tip_coordinates[k][1];
      covariate[node] = tip_covariate[k]; noise[node] = tip_noise[k];
    } else {
      coordinates[2 * node] = coordinates[2 * node + 1] = covariate[node] = noise[node] = NAN;
    }
  }
  bt_composition_pic_result *fit = NULL;
  assert(bt_composition_pic(tree, coordinates, 2, covariate, noise, &fit) == CRPX_OK);
  assert(fit->count == 3);
  near(fit->variance[0], 4); near(fit->squared_norm[0], 2); near(fit->noise[0], 0.3);
  near(fit->covariate[0], 3); near(fit->difference[0], 2);
  near(fit->variance[1], 4); near(fit->squared_norm[1], 8); near(fit->noise[1], 0.6);
  near(fit->covariate[1], 6); near(fit->difference[1], 8);
  assert(fit->node[2] == crpx_tree_root(tree));
  near(fit->variance[2], 4.75); near(fit->squared_norm[2], 5 / 4.75); near(fit->noise[2], 0.2);
  near(fit->covariate[2], 20.25 / 4.75); near(fit->difference[2], 3);
  bt_composition_pic_free(fit);
  assert(bt_composition_pic(tree, coordinates, 2, NULL, NULL, &fit) == CRPX_OK);
  assert(!fit->noise && !fit->covariate && !fit->difference);
  bt_composition_pic_free(fit);
  crpx_tree_free(tree);

  assert(crpx_tree_from_newick("(A:1,B:2,C:1);", &tree, NULL) == CRPX_OK);
  for (size_t i = 0; i < 16; ++i) coordinates[i] = (double)i;
  assert(bt_composition_pic(tree, coordinates, 2, NULL, NULL, &fit) == CRPX_ERROR_TOPOLOGY && !fit);
  crpx_tree_free(tree);
}

int main(void)
{
  transforms();
  contrasts();
  return 0;
}
