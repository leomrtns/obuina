/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"
#include <assert.h>
#include <math.h>
#include <string.h>

int main(void)
{
  for (int i = 0; i < BT_METHOD_COUNT; ++i) {
    bt_method method;
    const char *name = bt_method_name((bt_method)i);
    assert(name && bt_method_lookup(name, &method) == CRPX_OK && method == (bt_method)i);
  }
  assert(!bt_method_name(BT_METHOD_COUNT));

  crpx_tree *tree = NULL;
  bt_context *context = NULL;
  assert(crpx_tree_from_newick("((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL) == CRPX_OK);
  assert(bt_context_create(tree, &context) == CRPX_OK);
  assert(bt_context_node_count(context) == 7);
  double values[7];
  for (size_t i = 0; i < 7; ++i) {
    const char *label = crpx_tree_label(tree, (crpx_node_id)i);
    values[i] = label ? (double)(label[0] - 'A') : NAN;
  }
  crpx_tree_free(tree);

  bt_request candidates[2];
  assert(bt_request_init(&candidates[0], sizeof(candidates[0]), BT_METHOD_BROWNIAN) == CRPX_OK);
  assert(bt_request_init(&candidates[1], sizeof(candidates[1]), BT_METHOD_OU) == CRPX_OK);
  for (size_t i = 0; i < 2; ++i) {
    candidates[i].values = values;
    candidates[i].value_count = 7;
  }
  candidates[1].gaussian.alpha = 0.5;
  bt_comparison_entry comparison[2];
  assert(bt_compare(context, candidates, 2, comparison) == CRPX_OK);
  assert(comparison[0].tips == 4 && comparison[1].tips == 4);
  assert(comparison[0].parameters == 2 && isfinite(comparison[0].aicc));

  double different[7];
  memcpy(different, values, sizeof(values));
  for (size_t i = 0; i < 7; ++i) if (isfinite(different[i])) { different[i] += 1; break; }
  candidates[1].values = different;
  assert(bt_compare(context, candidates, 2, comparison) == CRPX_ERROR_INVALID_ARGUMENT);

  bt_result *result = NULL;
  candidates[0].value_count = 6;
  assert(bt_run(context, &candidates[0], &result) == CRPX_ERROR_INVALID_ARGUMENT && !result);
  candidates[0].value_count = 7;
  assert(bt_run(context, &candidates[0], &result) == CRPX_OK);
  bt_context_free(context);
  assert(!bt_result_data(result, BT_METHOD_OU));
  const bt_brownian_result *fit = bt_result_data(result, BT_METHOD_BROWNIAN);
  assert(fit && fit->nodes == 7 && fit->tips == 4 && isfinite(fit->log_likelihood));
  bt_result_free(result);
  return 0;
}
