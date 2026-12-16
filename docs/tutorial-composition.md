---
tags: [phylogenetics, PCM, composition, PGLS, PIC, tutorial]
---
# Comparative analysis of compositions
[Method catalogue and tutorials](index.md) · [Methods and assumptions](methods.md)

When each observation is a vector of relative abundances, changes in one part can change the reported share of every other part. A regression on a single share answers a question about that share. A distance between log-ratio vectors answers a question about how the whole composition differs. Dippel and Harris use both questions when comparing vertebrate mutation spectra. Their main regressions fit the original shares with Pagel's $\lambda$ covariance, and their distance and contrast analyses use centred log ratios. [Dippel and Harris (2026), pp. 21–22 and 27](https://doi.org/10.64898/2026.12.12.773582)
## Choose the analysis scale
For positive parts $x_1,\ldots,x_D$, the centred log ratio (CLR) is $z_i=\log x_i-D^{-1}\sum_j\log x_j$. Doubling every part leaves the coordinates unchanged. Their sum is zero, so the full $D$ columns are linearly dependent. Euclidean distance in CLR coordinates is the Aitchison distance. The isometric log ratio (ILR) uses an orthonormal basis of the same $D-1$ dimensional space. Obuina's ordered basis compares the geometric mean of the first $j$ parts with part $j+1$:
$$
z_j=\sqrt{\frac{j}{j+1}}\left(\frac{1}{j}\sum_{i=1}^j\log x_i-\log x_{j+1}\right),\qquad j=1,\ldots,D-1.
$$
CLR and ILR therefore give the same distances and squared vector contrasts. An additive log ratio (ALR) instead compares each remaining part with one named denominator. Its Euclidean distance usually differs from the Aitchison distance. Choose a denominator with a defensible interpretation and keep the same part order, denominator and units for every taxon.

Zero and missing parts need an explicit decision. A structural zero and a count below detection imply different observation models. Obuina requires finite, strictly positive input for the three log-ratio transforms. The share regressions accept nonnegative parts with a positive row total. If a part cannot be analysed with your chosen transformation, decide how to combine, replace or exclude values before fitting, and document how the result changes under other reasonable choices.
## Try the synthetic panel
From the repository root with Obuina built, run:
```sh
mkdir -p local
PYTHONPATH=python python3 examples/composition.py --prefix local/composition --distances
```
The program generates a seeded tree and four count columns for 32 fictional taxa. The output gives 31 contrast rows, 496 distances, four share regressions on the entire panel, and the same four regressions in each of four groups. With no prefix, the tables go to standard output.

In `shares.tsv`, each part's proportion is the response of a separate PGLS model with an intercept and the scalar covariate. Pagel's $\lambda$ is estimated by maximum likelihood from $0$ to $1$ in each fit. The two-sided slope tests use the fitted covariance and $n-2$ degrees of freedom. The program adjusts p values with Benjamini–Hochberg within the set of parts tested on the same sample. The within-order sign test summarises how often the slope in each part is negative across qualifying orders. Share effects depend on the parts included in the denominator and their individual fits do not estimate joint evolutionary covariance.
## Supply a prepared panel
Provide a rooted Newick tree and a TSV (or a `.csv` file) with `taxon`, `covariate` and at least two `part:NAME` columns. The covariate is already on the scale for regression. To reproduce a regression on $\log_{10}\theta$, for example, supply $\log_{10}\theta$ as that column. Taxon names must match the original Newick labels, including underscores. Optional `class` and `order` columns give the assignment used by the grouping and regression steps. For rate contrasts, include every tip and use the same parts for all taxa.

Use a separate `--contrast-data` table when the regressions and contrasts should use different inputs. For custom coordinates supply `coord:NAME` columns and select `--transform custom`. If both analyses run in the same call, the primary table still contains `part:NAME` and the custom coordinates go in the separate contrast table. Use `--analysis shares` or `--analysis contrasts` to run just one calculation. `--min-order-size 0` suppresses within-order fits.

You can include a `noise` column containing the expected squared coordinate error for each tip, with independent, zero-mean errors across tips. Alternatively, provide a `weighted_square:NAME` column for every `part:NAME` and let Obuina use the CLR/ILR counting approximation below. Provide noise in the coordinate system you analyse. A noise trace applies to squared Euclidean discrepancies and says nothing about the direction of a tip's error.
## Interpret the contrast calculation
Let $v_a,v_b$ be the lengths of the two daughter edges plus the reconstruction variances carried by their subtrees. Let $z_a,z_b$ be the reconstructed compositions and $c_a,c_b$ the reconstructed scalar covariates. The program outputs $v=v_a+v_b$, the squared contrast norm $\|z_a-z_b\|^2/v$, the reconstructed covariate $(v_b c_a+v_a c_b)/v$ and the absolute sister difference $|c_a-c_b|$. The parent composition uses the same weighted reconstruction. The inherited reconstruction variance is $v_a v_b/v$. Unary branches accumulate length and emit no contrast. A polytomy needs another contrast definition.

If part $i$ collects observed counts $O_j$ with fixed weights $a_j$, write $w_i=\sum_{j\in i}O_j a_j$ and $m_i=\sum_{j\in i}O_j a_j^2$. Under the delta approximation used by Dippel and Harris, the trace of the CLR error covariance is:
$$
s=\left(1-\frac{1}{D}\right)\sum_i\frac{m_i}{w_i^2}.
$$
The expected squared contrast due to counting error alone is $(s_a+s_b)/v$. The parent's noise trace is $(v_b/v)^2s_a+(v_a/v)^2s_b$. The weights come from the usual contrast recurrence; the measurement error is subtracted from the squared norm afterwards. With unit count weights, $m_i=w_i$. With heterogeneous observation weights, the weighted total and weighted square sum are different quantities. The same trace applies to ILR because it preserves the geometry of CLR.

![Aitchison distance and counting noise for a synthetic vector contrast](figures/composition.svg)

The figure uses $A=(0.55,0.25,0.20)$, $B=(0.30,0.40,0.30)$ and $C=(0.24,0.20,0.56)$. The distance from A to B is 0.854 under both CLR and orthonormal ILR. If the effective edge lengths for A and B sum to two, the squared contrast is 0.364. Subtracting a hypothetical noise contribution of 0.120 gives 0.244.

The contrast table retains both the raw and corrected squared norm, including corrected values at or below zero. The rate regression uses positive values only because its response is their base-10 logarithm. It regresses that response on reconstructed covariate, absolute sister difference and $\log_{10}v$. By default it also adds indicators for classes with at least five retained contrasts. A node inherits a group label only if all its tips share it. An order supplies the cluster when present. Otherwise the program uses the class, or that node alone for comparisons spanning classes. The cluster standard errors use the CR1 correction $G(n-1)/[(G-1)(n-k)]$ with $G-1$ reference degrees of freedom for $G$ clusters, $n$ retained rows and $k$ estimated coefficients. A small number of clusters limits inference. To examine sensitivity, select `--raw-rate`, `--subset cherry`, `--subset deeper`, `--fixed-effects class-order` or `--unclustered`. The rate regression differs from the PGLS fits because its observations are contrasts rather than tips.
## Use the study's prepared counts
The example adapter accepts the layout described by the authors: `genomes.tsv`, their dated tree and hg38 target reference, and the `counts_sub` and `counts_full` tables for each selected assembly. It selects the eligible genome with greatest heterozygosity for each species, normalises counts to the reference triplet composition, pools the 96 strand-folded channels into the 52 unpolarised classes, and writes separate tables. The full-count table carries $m_i$ for the contrast noise calculation. The adapter starts from count tables; it does not call variants or reconstruct the tree. [Author source at commit 99be53b](https://github.com/harrispopgen/vertebrate-mutation-spectrum/tree/99be53b52142f489133e302f7c5d3e4c67af1476)

Once the author's data directory is populated, substitute its path in both commands:
```sh
mkdir -p local
PYTHONPATH=python python3 examples/composition_prepare_dippel.py /path/to/study/data --prefix local/dippel
PYTHONPATH=python python3 examples/composition.py \
  --tree /path/to/study/data/tree/dated.nwk --data local/dippel.sub.tsv \
  --contrast-data local/dippel.full.tsv --fold-range -3.096910013 -2.096910013 --prefix local/dippel
```
This targets the ordinary 52-class share fits and the full-count, noise-corrected contrast regression. The two covariate values in `--fold-range` correspond to $\theta=8\times10^{-4}$ and $8\times10^{-3}$ in Figure 2D. To get the subsampled pairwise distances, use the subsampled table with `--analysis contrasts --distances --no-rate-fit`. The distance table gives Euclidean distances. Divergence-time bins and the Mantel test remain separate analyses. The paper's extended 60-part spectra, slippage curve, life-history transfer checks and further sensitivity analyses use other inputs or models.

The pinned repository includes the 529-tip dated tree and genome metadata. Its documentation refers to an external count-table archive using the placeholder `[Zenodo DOI]`. The examples were exercised with synthetic data, including author-format count tables, so the empirical coefficient and significance counts remain unverified here.
<!-- SPDX-License-Identifier: MIT -->
