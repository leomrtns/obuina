# Phylogenetic signal scores
Raw dispersion describes variation along reconstructed parent–child edges. It can be calculated independently of reference simulation or probability estimation. The [compatibility matrix](association.md#compatibility-matrix) lists available combinations; this page defines the binary and continuous calculations.

| Common selector | Input | Output and C function |
|---|---|---|
| `signal-dispersion` | Binary tip states | Absolute dispersion; `bt_signal_dispersion` |
| `signal-squared` | Finite real tip values | Squared dispersion; `bt_signal_squared`; [continuous definition](#continuous-squared-dispersion) |
| `signal-scale` | Raw binary dispersion and two reference means | Normalised D; `bt_signal_normalise` |
| `signal-d` | Binary tips and simulation settings | Complete D convenience calculation; `bt_signal_d` |
## Binary D
Fritz and Purvis's $D$ describes how clustered a binary trait is on a supplied tree. It calibrates the observed pattern against two reference distributions with the same numbers of zeroes and ones. A value near zero indicates clustering comparable to a Brownian threshold model. A value near one indicates a pattern comparable to random assignment among tips. Values below zero indicate stronger clustering than the Brownian reference mean, and values above one indicate greater dispersion than the random reference mean. [Fritz and Purvis (2010)](https://doi.org/10.1111/j.1523-1739.2010.01455.x)

Obuina accepts a rooted tree with finite, positive branch lengths and one state, encoded as 0 or 1, for every tip. Both states must occur. The root stem is excluded. Internal entries in the state array are ignored. To exclude unknown tips, supply the tree induced by the observed tips, preserving distances along retained paths. For this statistic the input tree should represent evidence independent of the trait being assessed.

### Calculate the observed score
For each internal node $i$ in postorder, reconstruct its value from the states or previously reconstructed values of its children $j$. Write $v_j$ for the effective variance of a child edge and use inverse-variance weighting:
$$
\widehat{x}_i = \frac{\sum_j \widehat{x}_j/v_j}{\sum_j 1/v_j}.
$$
The effective variance of the incoming edge at $i$ is its original length plus $(\sum_j 1/v_j)^{-1}$. At a tip, use its original edge length and observed state. This calculation extends directly to an internal node with more than two children. A unary node passes its child's estimate upward and adds no difference to the score. Sum the absolute differences between adjacent values on every edge to obtain $S_{\mathrm{obs}}$.

The standalone `signal-dispersion` calculation returns this sum without simulations. It also accepts constant binary traits. A single permutation reference is sufficient to test the raw score for unusually low dispersion; neither the second reference nor D normalisation is required for that question.
### Simulate the references
For the random reference, assign the observed counts of zeroes and ones uniformly without replacement. For the Brownian threshold reference, simulate a continuous value from a fixed root by adding independent centred normal increments with variance proportional to each edge length. Label the highest-ranked tips as ones until the number of ones equals the observed count. Multiplying all increment variances by the same positive constant leaves the ranks unchanged. Calculate the same score $S$ for every replicate of each reference.

Write $\bar S_{\rm B}$ and $\bar S_{\rm R}$ for the two simulated means. The statistic scales the observed score using these reference points:
$$
D = \frac{S_{\mathrm{obs}} - \bar S_{\rm B}}{\bar S_{\rm R} - \bar S_{\rm B}}.
$$
If the simulated means coincide within numerical tolerance, the scale is undefined and the call returns `CRPX_ERROR_UNSUPPORTED`. For example, on an equal-length star tree the score depends only on the number of tips in each state. Similar or reversed simulated means warrant close inspection before assigning biological meaning to $D$.

![Schematic reference distributions for phylogenetic D. The Brownian and random means are 5 and 8 and the observed score is 6, giving D equal to one third. Separate colours shade each reference's comparison tail.](figures/phylogenetic-d.svg)

### Interpret and reproduce a run
Report the number of replicates per reference and the seed. Specify both for a reproducible run with a chosen Monte Carlo precision. Passing zero as the replicate count uses 1,000 draws per reference. The CLI reports this at INFO through Curupixa. Library callers can receive the same message with a logged analysis context. Zero is a reproducible seed like any other. Simulations run in two separate local random streams and require no R runtime. [Library diagnostics](library.md#diagnostics-and-concurrent-calls)

Record both Git revisions as well as the platform. Curupixa supplies the [random streams](https://github.com/leomrtns/curupixa/blob/main/docs/random-hashing.md), so changing that dependency can change the simulated draws for a fixed seed. The R reference uses a different random stream, so matching its seed does not pair individual draws. [Coinfinder implementation](https://github.com/fwhelan/coinfinder/blob/9d4fca468a05b6b56eb16312e724e458ca33a1a5/coinfind-code/lineage.R#L95-L125) · [caper reference](https://cran.r-project.org/web/packages/caper/refman/caper.html#phylo.d)

Obuina calls the two empirical tail proportions **p-scores**. The random p-score is the fraction of random scores strictly lower than $S_{\mathrm{obs}}$. The Brownian p-score is the fraction of Brownian threshold scores strictly higher than $S_{\mathrm{obs}}$. This follows the two directed comparisons in `caper::phylo.d`. Each pertains to its own reference distribution. They are neither complementary probabilities nor probabilities that either model generated the trait. A p-score of zero means no draw in that run fell strictly in the relevant tail.

The C entry point `bt_signal_d` takes a node-indexed state array, the replicate count, the seed and a flag to retain individual simulation scores. The result includes the observed sum, both reference means, both p-scores, state counts and the replicate count and seed used. Retain the individual scores when plotting the two empirical distributions or inspecting their dispersion. Leave them off to keep the workspace proportional to the size of the tree. The result owns the retained arrays and `bt_signal_free` releases them. [Public header](../include/obuina.h)

The regression tests recover the four published scores on the 16-tip tree used by Fritz and Purvis and reproduced in `caper`. A separate four-tip tree has six possible permutations with a two-to-one split between scores of two and one, which provides an exact check on the simulated random mean. [Signal regression tests](../tests/test_signal.c)
## Continuous squared dispersion
`signal-squared` extends the raw dispersion calculation to finite real-valued traits. Use the same weighted upward means and effective edge variances defined above, then replace each absolute difference with its square:
$$
S_2 = \sum_{(p,c)\in E}(\widehat{x}_c-\widehat{x}_p)^2.
$$
Every parent–child edge contributes once. The root stem is excluded. Branch lengths determine the internal weighted means; the squared differences are **not divided by branch length**. This is therefore distinct from a sum of squared standardised PIC contrasts. It is an Obuina extension of the raw calculation in Fritz and Purvis (2010), not their published binary D statistic or an established continuous D normalisation.

The result has squared trait units. Adding a constant leaves it unchanged; multiplying every observation by $a$ multiplies it by $a^2$. Multiplying all positive branch lengths by a common constant also leaves it unchanged. Constant traits return zero. The same formula can score binary 0/1 observations as numbers, but its result generally differs from the absolute binary dispersion. Nominal category codes must not be treated as real measurements without a justified geometry.

For `(A:1,B:3);` with values $x_A=2$ and $x_B=6$, the weighted root mean is $(2+6/3)/(1+1/3)=3$. Hence $S_2=(2-3)^2+(6-3)^2=10$. A two-tip tree is useful for this arithmetic check; use a larger tree to explore structure through permutations.

All tips must have finite observations, with positive finite branch lengths and at least one edge. Unary nodes and polytomies are supported; unknown tips are rejected, including with `allow_missing=True`. Supply an explicitly pruned tree if excluding observations. Node-indexed C arrays must cover all nodes, although internal entries are ignored. The implementation centres and scales the input to protect weighted sums and squares. A nonrepresentable result, including a positive score that underflows to zero, returns `CRPX_ERROR_OVERFLOW` without modifying the caller's output.
### Python: score alone or against permutations
```python
from obuina import Tree, resample

with Tree("((A:1,B:1):1,(C:1,D:1):1);") as tree:
  values = dict(A=-2.0, B=0.5, C=3.0, D=7.0)
  def score(draw):
    return tree.analyse("signal-squared", draw)
  observed = score(values)                       # No randomisation occurs here.
  with tree.generator(values, "permutation") as null:
    result = resample(observed, null.draw, score,
      simulations=10000, seed=17, tails="lower", keep_samples=True)
```
The lower tail asks whether the observed dispersion is unusually small under exchangeable tip values. Larger squared changes receive more weight, so outliers and measurement units matter when comparing traits. Inclusive plus-one empirical probabilities follow the shared driver's convention [Phipson and Smyth (2010)](https://doi.org/10.2202/1544-6115.1585). No D reference means or Brownian thresholding enter this example. Any user-supplied continuous generator could replace permutation; a continuous evolutionary generator is not yet exposed by Obuina's shared generator API.
### C and command line
The specialised call is `bt_signal_squared(tree, values, &observed)`. Through the common interface, given a valid `context` and a node-indexed `values` array:
```c
bt_request request;
bt_result *result = NULL;
crpx_status status = bt_request_init(&request, sizeof(request), BT_METHOD_SIGNAL_SQUARED);
if (status == CRPX_OK) {
  request.values = values;
  request.value_count = bt_context_node_count(context);
  status = bt_run(context, &request, &result);
}
if (status == CRPX_OK) {
  double observed = *(const double *)bt_result_data(result, BT_METHOD_SIGNAL_SQUARED);
  /* Use observed here, or copy it to caller-owned storage. */
  (void)observed;
}
bt_result_free(result);
/* Return or handle status; the library does not exit on failure. */
```
The CLI calculates only the observed score and writes `observed_score` in its summary:
```sh
obuina signal-squared --tree tree.nwk --data traits.tsv --trait value --prefix signal
```
Native checks cover weighted means, unequal edges, unary nodes, polytomies, trait and branch rescaling, constants and overflow/underflow. Python checks all 24 permutations of four real values against a closed-form score and verifies the empirical tail count. These are numerical implementation checks; calibration and power comparisons for this continuous statistic remain to be studied.
<!-- SPDX-License-Identifier: MIT -->
