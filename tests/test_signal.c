/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "obuina.h"
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static crpx_tree *parse(const char *newick)
{
  crpx_tree *tree = NULL;
  size_t offset = 0;
  assert(crpx_tree_from_newick(newick, &tree, &offset) == CRPX_OK);
  return tree;
}

static void set_states(const crpx_tree *tree, const size_t *alphabet, size_t *states)
{
  for (size_t i = 0; i < crpx_tree_node_count(tree); ++i) {
    crpx_node_id node = (crpx_node_id)i;
    states[i] = SIZE_MAX;
    if (crpx_tree_first_child(tree, node) == CRPX_NODE_NONE) {
      const char *label = crpx_tree_label(tree, node);
      assert(label && label[0] >= 'A' && label[0] <= 'P' && !label[1]);
      states[i] = alphabet[label[0] - 'A'];
    }
  }
}

static void test_published_patterns(void)
{
  /* Fritz and Purvis's 16-tip example, also used as a fixture in caper's
   * phylo.d source. The four observed sums are independent of any RNG. */
  const char *newick = "((((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):1,"
                       "(((I:1,J:1):1,(K:1,L:1):1):1,((M:1,N:1):1,(O:1,P:1):1):1):1);";
  const size_t patterns[][16] = {
    { 1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0 },
    { 0,0,1,1,1,0,1,0,0,0,1,1,0,0,1,1 },
    { 1,0,1,1,0,0,1,0,0,0,1,1,1,0,0,1 },
    { 1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0 }
  };
  const double expected[] = { 1, 5, 6.5, 8 };
  crpx_tree *tree = parse(newick);
  size_t states[31];
  double previous = -INFINITY;
  for (size_t i = 0; i < 4; ++i) {
    set_states(tree, patterns[i], states);
    bt_signal_result *result = NULL;
    assert(bt_signal_d(tree, states, 1000, 827, false, &result) == CRPX_OK);
    assert(result->tips == 16 && result->ones == 8);
    assert(fabs(result->observed - expected[i]) < 1e-12);
    assert(result->d > previous);
    assert(!result->random_scores && !result->brownian_scores);
    previous = result->d;
    bt_signal_free(result);
  }
  crpx_tree_free(tree);
}

static void test_simulation(void)
{
  crpx_tree *tree = parse("((A:1,B:1):5,(C:1,D:1):5);");
  size_t states[7];
  const size_t alphabet[] = { 1, 1, 0, 0 };
  set_states(tree, alphabet, states);
  bt_signal_result *fit = NULL, *other = NULL;
  assert(bt_signal_d(tree, states, 20000, 0, true, &fit) == CRPX_OK);
  assert(bt_signal_d(tree, states, 20000, 0, false, &other) == CRPX_OK);
  assert(fit->seed == 0 && fit->simulations == 20000);
  assert(fit->observed == 1);
  assert(fit->d == other->d && fit->mean_random == other->mean_random &&
         fit->mean_brownian == other->mean_brownian);
  /* Two of the six binary arrangements score 1 and four score 2. A
   * Brownian draw clusters tips more often when their shared branches are long. */
  assert(fabs(fit->mean_random - 5.0 / 3) < 0.02);
  assert(fit->mean_brownian < fit->mean_random - 0.15);
  size_t brownian_tail = 0;
  for (size_t i = 0; i < fit->simulations; ++i) {
    assert(fit->random_scores[i] == 1 || fit->random_scores[i] == 2);
    assert(fit->brownian_scores[i] == 1 || fit->brownian_scores[i] == 2);
    brownian_tail += fit->brownian_scores[i] > fit->observed;
  }
  assert(fit->random_p_score == 0);
  assert(fit->brownian_p_score == (double)brownian_tail / (double)fit->simulations);
  bt_signal_free(other);
  bt_signal_free(fit);
  assert(bt_signal_d(tree, states, 0, 0, false, &fit) == CRPX_OK);
  assert(fit->simulations == 1000);
  bt_signal_free(fit);
  crpx_tree_free(tree);
}

static void test_domain(void)
{
  crpx_tree *tree = parse("((A:1,B:3):2,C:2,D:1);");
  size_t states[6];
  const size_t alphabet[] = { 1, 0, 0, 0 };
  set_states(tree, alphabet, states);
  bt_signal_result *fit = NULL;
  assert(bt_signal_d(tree, states, 1000, 73, false, &fit) == CRPX_OK);
  /* Inner estimate is 3/4, and root precision is 4/11 + 1/2 + 1,
   * giving root estimate 6/41 and the following summed edge changes. */
  assert(fabs(fit->observed - (1 + 0.75 + 6.0 / 41)) < 1e-12);
  bt_signal_free(fit);
  for (size_t i = 0; i < 6; ++i) states[i] = 0;
  assert(bt_signal_d(tree, states, 100, 73, false, &fit) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(!fit);
  const size_t incomplete[] = { 1, 0, SIZE_MAX, 0 };
  set_states(tree, incomplete, states);
  assert(bt_signal_d(tree, states, 100, 73, false, &fit) == CRPX_ERROR_INVALID_ARGUMENT);
  assert(!fit);
  crpx_tree_free(tree);

  /* Every permutation and threshold draw on this star has the same score. */
  tree = parse("(A:1,B:1,C:1,D:1);");
  set_states(tree, alphabet, states);
  assert(bt_signal_d(tree, states, 100, 73, false, &fit) == CRPX_ERROR_UNSUPPORTED);
  assert(!fit);
  crpx_tree_free(tree);
  tree = parse("((A:0,B:1):2,C:1,D:1);");
  set_states(tree, alphabet, states);
  assert(bt_signal_d(tree, states, 100, 73, false, &fit) != CRPX_OK);
  assert(!fit);
  crpx_tree_free(tree);
}

int main(void)
{
  test_published_patterns();
  test_simulation();
  test_domain();
  puts("signal tests passed");
  return 0;
}
