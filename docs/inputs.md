# Trees, traits and outputs
[Method catalogue](index.md) · [Methods reference](methods.md)
## Trees, rooting and branch lengths
Newick supplies a computational root, including for a nominally unrooted tree. Users must justify its biological interpretation. `--midpoint` roots at the midpoint of the longest weighted tip-to-tip path. It preserves taxon distances and assumes that path lengths provide useful information about root placement. Rate variation, asymmetrical sampling and long branches can undermine that assumption. Outgroup and dated rooting, and minimum-variance alternatives, remain on the [work queue](limitations.md). See [phangorn's midpoint-rooting documentation](https://search.r-project.org/CRAN/refmans/phangorn/html/midpoint.html).

Midpoint rooting suppresses unlabelled degree-two vertices and removes unary stems above the first branching vertex, including their labels. It retains labelled internal vertices elsewhere. A retained labelled vertex may become unary, which PIC rejects. Retained internal labels stay attached to vertices; users should reassess labels that represent rooted-clade support after rerooting. An all-zero tree has no unique informative midpoint and is returned as a clone. A root stem length is ignored by analyses. Trees may contain hard polytomies; PIC requires exactly two children at every internal node.

Ultrametricity means equal summed root-to-tip lengths within a relative numerical tolerance. Positive-length Brownian ASR, PIC and Brownian PGLS permit unequal tip depths; the equal-rates CTMC also permits unequal depths. Interpreting lengths as time requires a defensible temporal scale, particularly for serially sampled or fossil tips. The automatic shift search requires an ultrametric tree. Using branch lengths as time and identifying a peak from an EHD fit require a dated tree and sufficiently different observed tip depths.

`bt_tree_extend_tips` solves a restricted linear minimisation. With fixed internal paths and original tip depths $d_i$, choose terminal increments $a_i\geq0$ and a common depth $H$:
$$
\min \sum_i a_i,\qquad d_i+a_i=H.
$$
The solution is $H=\max_i d_i$ and $a_i=H-d_i$. It changes distances between tips. General branch-length fitting, calibrated dating and rate smoothing need separate solvers. The [phytools ultrametric guidance](https://liamrevell.r-universe.dev/phytools/doc/manual.html) likewise distinguishes simple coercion from formal dating. To prepare new trees without running a trait analysis:

```sh
mkdir -p local/tutorial
build/obuina prepare --tree examples/tree.nwk --midpoint --prefix local/tutorial/rooted
build/obuina prepare --tree examples/tree.nwk --extend-tips --prefix local/tutorial/equal-depth
```
## Trait-derived clustering
UPGMA agglomerates groups by average distance. Obuina calculates Euclidean distances from complete numeric features supplied in row order with their taxon names. For $T$ taxa and $F$ features, computing these distances takes $O(T^2F)$ operations and $O(T^2)$ storage. Choose scale and units before computing distances. Treat the resulting dendrogram as descriptive unless the data and model justify a branching interpretation. A tree derived from a response provides no independent reference for testing the same response's phylogenetic signal. See Sokal and Michener, *A statistical method for evaluating systematic relationships*, University of Kansas Science Bulletin 38, 1409–1438 (1958), and the [Curupixa adoption notes](curupixa-issues.md).
## Trait table
CLI data are UTF-8 tab-separated text with a header. The `taxon` column must match unique Newick tip labels exactly. Row order is arbitrary, and duplicate or extra taxa are errors. Choose a response using `--trait`, which defaults to `value`. Use `--predictors x,z` for multiple regression predictors or additional UPGMA features. `--predictor` is also accepted.

For discrete data, unordered text labels form a lexicographically sorted alphabet. To declare an alphabet that includes unobserved states, supply `--states K` and integer codes `0..K-1`. Ordered parsimony requires that explicit coding. Skipping an unobserved intermediate state still incurs the cost of every step it spans. The [discrete tutorial](tutorial-discrete.md#5-coding-missing-ordered-and-unobserved-states) gives examples.
## Missing input and independent batches
The CLI defaults to strict metadata coverage. `--missing estimate` permits absent tree-tip rows and continuous `?`, `NA` or empty values where the method supports missing data. Explicit discrete unknown markers are accepted with either policy. Python uses `allow_missing=True` for omitted keys and continuous `None`. C uses `NAN` for missing numerical values or `SIZE_MAX` for unknown exact states. An all-ones discrete likelihood vector also represents an unknown observation.

`--traits a,b --prefix local/batch` fits independent traits. Each fit has a numbered prefix, such as `local/batch.trait1`. The `local/batch.traits.tsv` manifest identifies the trait, prefix and current status. The CLI continues after a column fails and returns a nonzero exit code if any fit fails. Check the manifest before using files that could remain from an earlier run. The [missing-data guide](missing-data-and-uncertainty.md) explains what each analysis does with unobserved tips and how to fit batches in C and Python.
## Read CLI outputs
With `--prefix PATH`, the CLI writes files such as `PATH.nodes.tsv`. Create the parent directory before running the program. An existing file with the same name is replaced. Without a prefix, tables go to standard output and summaries share standard error with diagnostic messages. Use a prefix for a separate summary TSV.

| File suffix | Contents |
|---|---|
| `.nodes.tsv` | Node and parent IDs, original labels, incoming lengths, tip and observed/used flags, and any reconstructed estimates |
| `.summary.tsv` | Tree checks, trait, counts of observed and used tips, fitted parameters, and the state alphabet where applicable |
| `.tree.nwk` | The analysed, transformed or clustered tree |
| `.contrasts.tsv` | Independent contrasts and their variance factors |
| `.coefficients.tsv` | PGLS coefficients and standard errors |
| `.comparison.tsv` | Gaussian model likelihoods, information criteria and fit flags |
| `.simulations.tsv` | The two reference samples from D, with `--keep-samples` |
| `.shifts.tsv` | ShiVa changes and fitted regimes by incoming branch |
| `.traits.tsv` | Trait, file prefix and status for a CLI batch |

`estimate` and `variance` hold Gaussian reconstructions when applicable. For discrete likelihood, `state` gives each node's marginal mode and `p_i` gives its marginal probabilities. Individual modes need not form a coherent joint history. In parsimony, `state` comes from one coherent optimum and `optimal_states` lists the states possible across tied optima. The summary maps indices to labels with `state_i`.

Node IDs are specific to the analysed in-memory tree. Rerooting or reparsing Newick can change them. Use the node table's parent IDs and incoming lengths to recover the correspondence. The root's incoming length is blank. With branchless parsimony, unavailable depth statistics are `nan` and ultrametricity is `NA`.
<!-- SPDX-License-Identifier: MIT -->
