/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
  const char *newick = "(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);";
  const double trait[] = {2.4, 5.1, 1.3, 1.8, 5.2, 2.1, 6.4, 3.9};
  const size_t category[] = {0, 0, 1, 0, 1, 1, 0, 1};
  crpx_tree *tree = NULL;
  bt_context *context = NULL;
  bt_result *result = NULL;
  double *values = NULL;
  size_t *states = NULL;
  crpx_status status = crpx_tree_from_newick(newick, &tree, NULL);
  if (status != CRPX_OK) goto done;
  status = bt_context_create(tree, &context);
  if (status != CRPX_OK) goto done;
  size_t nodes = bt_context_node_count(context);
  values = malloc(nodes * sizeof(*values));
  states = malloc(nodes * sizeof(*states));
  if (!values || !states) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t i = 0; i < nodes; ++i) {
    const char *label = crpx_tree_label(tree, (crpx_node_id)i);
    values[i] = NAN;
    states[i] = SIZE_MAX;
    if (label && label[0] >= 'A' && label[0] <= 'H') {
      values[i] = trait[label[0] - 'A'];
      states[i] = category[label[0] - 'A'];
    }
  }

  bt_method methods[] = {BT_METHOD_BROWNIAN, BT_METHOD_OU};
  bt_request requests[2];
  bt_comparison_entry comparison[2];
  for (size_t i = 0; i < 2; ++i) {
    status = bt_request_init(&requests[i], sizeof(requests[i]), methods[i]);
    if (status != CRPX_OK) goto done;
    requests[i].values = values;
    requests[i].value_count = nodes;
  }
  status = bt_compare(context, requests, 2, comparison);
  if (status != CRPX_OK) goto done;
  for (size_t i = 0; i < 2; ++i)
    printf("%s: log likelihood %.6f, AICc %.6f\n",
      bt_method_name(comparison[i].method), comparison[i].log_likelihood, comparison[i].aicc);

  bt_request signal;
  status = bt_request_init(&signal, sizeof(signal), BT_METHOD_SIGNAL_D);
  if (status != CRPX_OK) goto done;
  signal.states = states;
  signal.state_count = nodes;
  signal.simulations = 512;
  signal.seed = 2026;
  status = bt_run(context, &signal, &result);
  if (status != CRPX_OK) goto done;
  const bt_signal_result *fit = bt_result_data(result, BT_METHOD_SIGNAL_D);
  if (!fit) { status = CRPX_ERROR_NOT_FOUND; goto done; }
  printf("D = %.6f from %zu simulations\n", fit->d, fit->simulations);

 done:
  if (status != CRPX_OK) fprintf(stderr, "%s\n", bt_status_string(status));
  bt_result_free(result);
  bt_context_free(context);
  crpx_tree_free(tree);
  free(values);
  free(states);
  return status == CRPX_OK ? 0 : 1;
}
