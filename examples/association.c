/* SPDX-License-Identifier: MIT */
/* One permutation per replicate, two statistics, no Python or external software. */
#include "obuina.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct {
  bt_null_generator *generator;
  bt_association_workspace *scorer;
  size_t nodes;
  double *phenotype, *sample;
  bt_method methods[2];
} example_state;

static crpx_status draw(void *user, uint64_t seed, size_t replicate)
{
  example_state *s = user;
  return bt_null_draw(s->generator, seed, replicate, s->sample, s->nodes);
}

static crpx_status evaluate(void *user, double *scores, size_t count)
{
  example_state *s = user;
  if (count != 2) return CRPX_ERROR_INVALID_ARGUMENT;
  bt_pair_score result[2];
  crpx_status status = bt_association_scores(s->scorer, s->phenotype, s->sample,
    s->methods, count, NULL, result);
  if (status == CRPX_OK) for (size_t i = 0; i < count; ++i) scores[i] = result[i].score;
  return status;
}

int main(void)
{
  crpx_tree *tree = NULL;
  bt_result *result = NULL;
  example_state s = { .methods = {BT_METHOD_TREEWAS_SIMULTANEOUS, BT_METHOD_TREEWAS_SUBSEQUENT} };
  crpx_status status = crpx_tree_from_newick("((A:1,B:1):1,(C:1,D:1):1);", &tree, NULL);
  if (status != CRPX_OK) goto done;
  s.nodes = crpx_tree_node_count(tree);
  s.phenotype = calloc(s.nodes, sizeof(double)); s.sample = calloc(s.nodes, sizeof(double));
  if (!s.phenotype || !s.sample) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (size_t i = 0; i < s.nodes; ++i) {
    const char *name = crpx_tree_label(tree, (crpx_node_id)i);
    if (name && *name) {
      s.phenotype[i] = *name == 'B' || *name == 'D';
      s.sample[i] = *name >= 'C';
    }
  }
  status = bt_association_prepare(tree, &s.scorer);
  double observed[2];
  if (status == CRPX_OK) status = evaluate(&s, observed, 2);
  /* The observed scores above are complete results in their own right. This
   * example additionally chooses exchangeable genotype-tip permutations. */
  bt_null_options options = bt_null_options_default(BT_NULL_PERMUTE);
  if (status == CRPX_OK) status = bt_null_create(tree, s.sample, &options, &s.generator);
  if (status != CRPX_OK) goto done;
  bt_tail tails[2] = {BT_TAIL_UPPER, BT_TAIL_UPPER};
  bt_resampling_request sampling = { .observed = observed, .tails = tails, .count = 2,
    .simulations = 1000, .seed = 42, .draw = draw, .evaluate = evaluate, .user_data = &s };
  bt_request request;
  status = bt_request_init(&request, sizeof(request), BT_METHOD_RESAMPLE);
  request.resampling = &sampling;
  if (status == CRPX_OK) status = bt_run(NULL, &request, &result);
  if (status == CRPX_OK) {
    const bt_resampling_result *r = bt_result_data(result, BT_METHOD_RESAMPLE);
    puts("method\tscore\tempirical_p");
    for (size_t i = 0; i < r->count; ++i)
      printf("%s\t%.17g\t%.17g\n", bt_method_name(s.methods[i]), r->observed[i], r->p_values[i]);
  }
done:
  bt_result_free(result); bt_null_free(s.generator); bt_association_workspace_free(s.scorer);
  free(s.phenotype); free(s.sample); crpx_tree_free(tree);
  if (status != CRPX_OK) fprintf(stderr, "%s\n", crpx_status_string(status));
  return status != CRPX_OK;
}
