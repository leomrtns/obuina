/* SPDX-License-Identifier: MIT */
#include "obuina.h"
#include <assert.h>
#include <math.h>
#include <string.h>

typedef struct {
  const bt_context *context;
  unsigned errors, warnings, notices;
  bool upstream_failure;
} diagnostic_counts;

static void capture_log(bt_log_level level, const char *message, void *user_data)
{
  diagnostic_counts *counts = user_data;
  assert(message && *message);
  if (level == BT_LOG_ERROR) {
    ++counts->errors;
    counts->upstream_failure = strstr(message, "Curupixa crpx_tree_validate_policy") != NULL;
    return;
  }
  if (level == BT_LOG_WARNING) { ++counts->warnings; return; }
  assert(level == BT_LOG_INFO && strstr(message, "1000 replicates"));
  ++counts->notices;

  /* A callback can re-enter the same context with a separate request. */
  bt_request inspect;
  bt_result *result = NULL;
  assert(bt_request_init(&inspect, sizeof(inspect), BT_METHOD_INSPECT) == CRPX_OK);
  assert(bt_run(counts->context, &inspect, &result) == CRPX_OK);
  bt_result_free(result);
}

#ifdef CRPX_REPORT_STATUS
static void caller_handler(void *user_data, crpx_status status, const char *file, int line, const char *function)
{
  (void)file;
  (void)line;
  (void)function;
  assert(status != CRPX_OK);
  ++*(unsigned *)user_data;
}
#endif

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
  diagnostic_counts diagnostics = {0};
  assert(crpx_tree_from_newick("((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL) == CRPX_OK);
  assert(bt_context_create_with_logger(tree, capture_log, &diagnostics, NULL) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(diagnostics.errors == 1);
  assert(bt_context_create_with_logger(tree, capture_log, &diagnostics, &context) == CRPX_OK);
  diagnostics.context = context;
  assert(bt_context_node_count(context) == 7);
  double values[7];
  size_t states[7];
  for (size_t i = 0; i < 7; ++i) {
    const char *label = crpx_tree_label(tree, (crpx_node_id)i);
    values[i] = label ? (double)(label[0] - 'A') : NAN;
    states[i] = label && label[0] >= 'C';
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
  assert((comparison[1].flags & BT_FIT_NONIDENTIFIABLE) && diagnostics.warnings > 0);

  double different[7];
  memcpy(different, values, sizeof(values));
  for (size_t i = 0; i < 7; ++i) if (isfinite(different[i])) { different[i] += 1; break; }
  candidates[1].values = different;
  assert(bt_compare(context, candidates, 2, comparison) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(diagnostics.errors == 2);

  bt_result *result = NULL;
  candidates[0].value_count = 6;
  assert(bt_run(context, &candidates[0], &result) == CRPX_ERROR_INVALID_ARGUMENT && !result);
  assert(diagnostics.errors == 3);

  bt_request signal;
  assert(bt_request_init(&signal, sizeof(signal), BT_METHOD_SIGNAL_D) == CRPX_OK);
  signal.states = states;
  signal.state_count = 7;
  assert(bt_run(context, &signal, &result) == CRPX_OK);
  assert(diagnostics.notices == 1 && diagnostics.errors == 3);
  const bt_signal_result *d = bt_result_data(result, BT_METHOD_SIGNAL_D);
  assert(d && d->simulations == 1000);
  bt_result_free(result);

#ifdef CRPX_REPORT_STATUS
  /* A selected Curupixa diagnostic reaches Obuina's callback without replacing
   * the embedding application's thread-local binding. */
  unsigned caller_errors = 0;
  crpx_status_handler previous = crpx_status_set_handler(caller_handler, &caller_errors);
  crpx_tree *bad_tree = NULL;
  bt_context *bad_context = NULL;
  assert(crpx_tree_from_newick("((A:1,B:1):0,(C:1,D:1):1);", &bad_tree, NULL) == CRPX_OK);
  assert(bt_context_create_with_logger(bad_tree, capture_log, &diagnostics, &bad_context) == CRPX_OK);
  assert(bt_run(bad_context, &signal, &result) != CRPX_OK && !result);
  assert(diagnostics.upstream_failure && diagnostics.errors == 4 && caller_errors == 0);
  crpx_tree *malformed = NULL;
  assert(crpx_tree_from_newick("(", &malformed, NULL) != CRPX_OK && !malformed);
  assert(caller_errors > 0);
  crpx_status_set_handler(previous.callback, previous.user_data);
  bt_context_free(bad_context);
  crpx_tree_free(bad_tree);
#endif

  candidates[0].value_count = 7;
  assert(bt_run(context, &candidates[0], &result) == CRPX_OK);
  bt_context_free(context);
  assert(!bt_result_data(result, BT_METHOD_OU));
  const bt_brownian_result *fit = bt_result_data(result, BT_METHOD_BROWNIAN);
  assert(fit && fit->nodes == 7 && fit->tips == 4 && isfinite(fit->log_likelihood));
  bt_result_free(result);
  return 0;
}
