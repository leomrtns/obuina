# Phylogenetic signal in a binary trait
Fritz and Purvis's $D$ describes how clustered a binary trait is on a supplied tree. It calibrates the observed pattern against two reference distributions with the same numbers of zeroes and ones. A value near zero indicates clustering comparable to a Brownian threshold model. A value near one indicates a pattern comparable to random assignment among tips. Values below zero indicate stronger clustering than the Brownian reference mean, and values above one indicate greater dispersion than the random reference mean. [Fritz and Purvis (2010)](https://doi.org/10.1111/j.1523-1739.2010.01455.x)

Obuina accepts a rooted tree with finite, positive branch lengths and one state, encoded as 0 or 1, for every tip. Both states must occur. The root stem is excluded. Internal entries in the state array are ignored. To exclude unknown tips, supply the tree induced by the observed tips, preserving distances along retained paths. For this statistic the input tree should represent evidence independent of the trait being assessed.

## Calculate the observed score
For each internal node $i$ in postorder, reconstruct its value from the states or previously reconstructed values of its children $j$. Write $v_j$ for the effective variance of a child edge and use inverse-variance weighting:
$$
\widehat{x}_i = \frac{\sum_j \widehat{x}_j/v_j}{\sum_j 1/v_j}.
$$
The effective variance of the incoming edge at $i$ is its original length plus $(\sum_j 1/v_j)^{-1}$. At a tip, use its original edge length and observed state. This calculation extends directly to an internal node with more than two children. A unary node passes its child's estimate upward and adds no difference to the score. Sum the absolute differences between adjacent values on every edge to obtain $S_{\mathrm{obs}}$.

## Simulate the references
For the random reference, assign the observed counts of zeroes and ones uniformly without replacement. For the Brownian threshold reference, simulate a continuous value from a fixed root by adding independent centred normal increments with variance proportional to each edge length. Label the highest-ranked tips as ones until the number of ones equals the observed count. Multiplying all increment variances by the same positive constant leaves the ranks unchanged. Calculate the same score $S$ for every replicate of each reference.

Write $\bar S_{\rm B}$ and $\bar S_{\rm R}$ for the two simulated means. The statistic scales the observed score using these reference points:
$$
D = \frac{S_{\mathrm{obs}} - \bar S_{\rm B}}{\bar S_{\rm R} - \bar S_{\rm B}}.
$$
If the simulated means coincide within numerical tolerance, the scale is undefined and the call returns `CRPX_ERROR_UNSUPPORTED`. For example, on an equal-length star tree the score depends only on the number of tips in each state. Similar or reversed simulated means warrant close inspection before assigning biological meaning to $D$.

![Schematic reference distributions for phylogenetic D. The Brownian and random means are 5 and 8 and the observed score is 6, giving D equal to one third. Separate colours shade each reference's comparison tail.](figures/phylogenetic-d.svg)

## Interpret and reproduce a run
Report the number of replicates per reference and the seed. Specify both for a reproducible run with a chosen Monte Carlo precision. Passing zero as the replicate count uses 1,000 draws per reference. The CLI reports this at INFO through Curupixa. Library callers can receive the same message with a logged analysis context. Zero is a reproducible seed like any other. Simulations run in two separate local random streams and require no R runtime. [Library diagnostics](library.md#diagnostics-and-concurrent-calls)

Record both Git revisions as well as the platform. Curupixa supplies the [random streams](https://github.com/leomrtns/curupixa/blob/main/docs/random-hashing.md), so changing that dependency can change the simulated draws for a fixed seed. The R reference uses a different random stream, so matching its seed does not pair individual draws. [Coinfinder implementation](https://github.com/fwhelan/coinfinder/blob/9d4fca468a05b6b56eb16312e724e458ca33a1a5/coinfind-code/lineage.R#L95-L125) · [caper reference](https://cran.r-project.org/web/packages/caper/refman/caper.html#phylo.d)

Obuina calls the two empirical tail proportions **p-scores**. The random p-score is the fraction of random scores strictly lower than $S_{\mathrm{obs}}$. The Brownian p-score is the fraction of Brownian threshold scores strictly higher than $S_{\mathrm{obs}}$. This follows the two directed comparisons in `caper::phylo.d`. Each pertains to its own reference distribution. They are neither complementary probabilities nor probabilities that either model generated the trait. A p-score of zero means no draw in that run fell strictly in the relevant tail.

The C entry point `bt_signal_d` takes a node-indexed state array, the replicate count, the seed and a flag to retain individual simulation scores. The result includes the observed sum, both reference means, both p-scores, state counts and the replicate count and seed used. Retain the individual scores when plotting the two empirical distributions or inspecting their dispersion. Leave them off to keep the workspace proportional to the size of the tree. The result owns the retained arrays and `bt_signal_free` releases them. [Public header](../include/obuina.h)

The regression tests recover the four published scores on the 16-tip tree used by Fritz and Purvis and reproduced in `caper`. A separate four-tip tree has six possible permutations with a two-to-one split between scores of two and one, which provides an exact check on the simulated random mean. [Signal regression tests](../tests/test_signal.c)
<!-- SPDX-License-Identifier: MIT -->
