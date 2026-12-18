# Phylogenetic association and shared randomisation
Obuina separates an **observed score**, a **generator of reference data**, and a **test against those data**. You can stop after the score. You can also evaluate several scores on each generated dataset, change the generator, or supply your own callbacks. Neither R nor third-party Python packages are required to build or use these functions.

The [method catalogue](index.md#method-catalogue) lists every method in the common API. This page gives the bacterial GWAS conventions, examples and limitations in one place. A method's name describes its statistic; the generator and tail rule describe its null hypothesis. Using a published statistic with a different generator produces a different test.

![One observed dataset and one generated replicate feed the same score functions. Optional tail modelling and shrinkage follow the test.](figures/association.svg)
## Available methods
Every selector below works through `bt_request_init` → `bt_run` → `bt_result_data`, and through `Tree.analyse`. Set `request.values` to the phenotype and `request.predictors` to the genotype, with `predictor_count=1`. Arrays have one entry per node ID; ordinary calls read only the tips. Python accepts taxon/value mappings. All pair scores return `bt_pair_score`, including the numerical `score`, a `signed_score`, and method-specific counts. The CLI exposes these scores and fitted models; callback-based simulations and post-processing use C or Python.

| Selector | Observed result; no randomisation | Reference recipe or interpretation |
|---|---|---|
| `scoary` | Maximum edge-disjoint contrasting pairs; minimum/maximum supporting counts and strongest support fraction | `null="scoary"` permutes the phenotype and fixes the observed direction; separate exact binomial helper [1,2] |
| `treewas-simultaneous` | Absolute sum of products of changes across branches; signed sum also returned | `null="treewas"` uses an explicit empirical homoplasy profile and reconstructs simulated tips [3] |
| `treewas-subsequent` | Absolute **mean** agreement integrated across unit branches; signed mean also returned | Same profile and draws can serve both treeWAS scores [3] |
| `phyc` | Number of genotype gains on phenotype-positive branches; eligible gain count in `pairs` | `null="phyc"` redistributes that many gains across eligible branches [4,5] |
| `evolink` | Evolink and prevalence indices from phylogenetic diversity | Choose a reference generator explicitly; original outlier-selection pipelines are outside this implementation [6] |
| `goldfinder` | Signed simultaneous-change score | `null="goldfinder"` scores two independent simulated histories from the empirical profile [7] |
| `simphyni` | GSC-weighted log odds ratio, with configurable pseudocount and weights | `null="simphyni"` performs two fitted, anchored CTMC tests and returns the larger probability [8] |
| `pgls-association` | PGLS coefficient, standard error, signed t score for the first predictor and fitted/fixed λ | Additional predictors adjust for specified covariates; analytic coefficient probabilities are also returned |
| `phylo-logistic` | Binary logistic coefficient for the first predictor, conditional latent effects and fitted probabilities | Penalised quasi-likelihood iteration with **fixed** phylogenetic covariance scale; empirical calibration can use the shared driver [9] |
| `pagel-binary` | Twice the log-likelihood improvement from four independent transition rates to eight dependent rates | No automatic χ² conversion; boundaries and limited information can invalidate that approximation [10] |
| `binary-fit` | Stationary-root gain/loss CTMC ML parameters | Prepare an explicit binary CTMC generator |
| `simphyni-fit` | Marginal-flow gain/loss rates, joint MAP root and underlying CTMC log likelihood | Prepare SimPhyNI's generator; rates differ from `binary-fit` [8] |
| `signal-dispersion`, `signal-scale` | Raw Fritz–Purvis dispersion; normalisation using supplied reference means | Existing `signal-d` remains the complete convenience calculation [11] |
| `resample`, `pareto-tail`, `shrinkage` | Shared empirical test, optional tail model, optional effect shrinkage | These utilities are independent of the tree and of the score's origin [12,13] |

`bt_association_prepare` and `bt_association_scores` prepare a reusable tree workspace and evaluate a vector of pair scores together. Python exposes this as `tree.scorer(methods)`. Internal histories are reconstructed once per vector call. Give each worker its own scorer and generator; independent calls can share the immutable common context. Prepared objects own tree snapshots. Free them only after their calls return. Status codes are recoverable; the common context forwards diagnostics to its caller's logger without exiting.
## Score conventions and assumptions
### Scoary
Tips must be binary; missing observations are omitted pairwise. The input tree must be strictly bifurcating. A contrasting pair differs in both traits, and selected paths must not share an edge. Let $n$ be the maximum number of paths and $s_{min},s_{max}$ the extremes of supporting counts among solutions with $n$ paths. The default score is $\max(s_{max},n-s_{min})/n$, with zero when $n=0$. `scoary_direction=1` selects $s_{max}/n$ and `-1` selects $(n-s_{min})/n$. The sign of `signed_score` records the selected direction; ties choose positive support. [1,2]

The Scoary recipe permutes the **phenotype** while fixing the genotype and the direction selected from the observed pair. The generic `permutation` recipe instead permutes the second trait; it is available as an explicit alternative. Replicates with no contrasting pairs receive score zero. `bt_scoary_binomial` / `scoary_binomial` calculates exact two-sided Binomial($n,1/2$) probabilities at the two extremal support counts. The returned `best` and `worst` follow Scoary's endpoint convention; they do not bound every intermediate optimal pairing. No Fisher screen, automatic gene filtering, confidence-interval stopping or database cache is included.
### treeWAS, Goldfinder and PhyC
For parent/child states $x_p,x_c,y_p,y_c$, the simultaneous signed score is $\sum_e(x_c-x_p)(y_c-y_p)$. Goldfinder retains its sign. treeWAS additionally exposes its absolute value for two-direction association. Its subsequent score is the mean over eligible edges of
$$
\int_0^1 [2\{x_p+t(x_c-x_p)\}-1][2\{y_p+t(y_c-y_p)\}-1]dt.
$$
Obuina averages **unweighted** unit branches, matching treeWAS's original `correct.prop=FALSE` convention. It takes the absolute value after summation. Branch lengths influence simulation, not this score. Supplied histories may be fractional in $[0,1]$ for these two scores; callers must scale continuous phenotypes themselves. PhyC requires binary histories and counts only genotype **gains** whose descendant phenotype is 1. An optional node-indexed `edge_mask` excludes edges, for example after an external reconstruction-confidence assessment. [3–5,7]

Ordinary calls use a coherent, deterministic minimum-cost reconstruction. `ancestral=true` accepts complete node arrays instead. This permits ML histories or alternative tie resolutions without changing the score. Obuina does not reproduce every upstream reconstruction option or its random tie-breaking sequence.

`homoplasy_profile(tree, traits)` streams binary loci and returns their parsimony event counts paired with root probabilities (0, 1 or 0.5 when ambiguous). Choose the loci defining this background explicitly. The branch-event generator selects a profile entry uniformly, samples that many distinct positive-length edges with probabilities proportional to length, and propagates toggles from the sampled root. treeWAS holds the observed phenotype fixed and reconstructs each simulated genotype's tips. Goldfinder draws both traits and uses their simulated histories directly. Native IID profile sampling differs from Goldfinder's rounded allocation of simulation counts and its optional adaptive tail search.

The PhyC generator selects the observed number of gains, without replacement, using eligible branch lengths. It outputs an **edge-event array**, not a coherent binary history. Score it with `genotype_events=true`, independently of any phenotype reconstruction. The same edge mask must be used for counting observed gains, drawing gains and scoring. Zero-length edges cannot receive events; an impossible requested count is an error. These methods condition on a rooted tree and supplied branch lengths, and do not model recombination explicitly.
### Evolink and weighted log odds
For each phenotype subset, Obuina prunes conceptually to its MRCA and measures Faith's phylogenetic diversity of genotype-present and genotype-absent tips within that rooted subtree. Let $d_1=(PD_{11}-PD_{10})/PD_1$ and $d_0=(PD_{01}-PD_{00})/PD_0$. Evolink returns $(d_1-d_0)/2$ and prevalence $(d_1+d_0)/2$. Each phenotype subset needs positive diversity; a singleton subset is unsupported. Missing tips are rejected. The upstream isolation-forest, GESD and plotting pipelines are not included; the index can be calibrated with a chosen shared generator. [6]

SimPhyNI's score is $\log[(w_{00}+a)(w_{11}+a)/(w_{01}+a)(w_{10}+a)]$, where $w_{ij}$ is the sum of tip weights in a cell and $a=1$ by default. GSC weights allocate ancestral length among descendant tips in proportion to their accumulated descendant lengths, then normalise to the total number of tips. A zero-length descendant group uses equal allocation per tip. `bt_phylogenetic_weights` exposes this calculation. Caller-supplied nonnegative `tip_weights` permit alternative weighting; their normalisation changes the pseudocount's influence. Pairwise missing tips are excluded without renormalising the remaining weights. [8,14]

The SimPhyNI convenience recipe caps positive branch lengths at $\exp(Q_3+0.5\,IQR)$ of their log lengths, using linearly interpolated quartiles. The score-only default has no cap, so pass the recipe's reported `branch_cap` to reproduce its score separately. CTMC ML reconstruction uses original lengths. For each edge, marginal flow is $\max(0,p_c-p_p)$ for gains and $\max(0,p_p-p_c)$ for losses; rates divide total flow by the corresponding capped exposure $\sum_e l_e(1-p_p)$ or $\sum_e l_ep_p$. The joint MAP root supplies the simulation root. Flow is not the expected number of every hidden CTMC jump. These parameters are returned by `simphyni-fit`; constant traits cannot identify both rates and are rejected. [8]

The two anchored tests hold A fixed while simulating B, then hold B fixed while simulating A. Each uses twice the smaller inclusive empirical tail, capped at 1, and the final probability is their maximum. The result retains both directions, fitted parameters, seed and simulation count. Optimisation, reconstruction ties and floating-point comparisons can differ from the upstream Python implementation; this is not a claim of bit-for-bit pipeline reproduction.
### Regression and correlated evolution
`pgls-association` uses existing Gaussian PGLS, with the first predictor designated as the candidate feature and further predictors as covariates. `lambda_=None` estimates λ; a supplied value fixes it. Missing rows are removed jointly. A signed t score allows upper, lower or absolute-distance testing; likelihood and information-criterion comparison remain available for compatible Gaussian models.

`phylo-logistic` uses $\operatorname{logit}(p)=X\beta+u$ and a Gaussian penalty with covariance $\tau V_\lambda$ for $u$. The caller fixes `random_variance` ($\tau$, default 1) and `lambda_` (default 1). Iterative working-response fits maximise the conditional penalised objective. The reported `log_penalised_likelihood` is not an integrated likelihood for AIC, and no Wald p-value or coefficient standard error is invented. Complete separation, rank deficiency or nonconvergence can return an error. This is a native fixed-covariance approximation, not a reproduction of `phyloglm`'s full parameter estimation. It currently uses dense covariance storage: $O(n^2)$ memory and factorisation cost. [9]

Pagel's four states are `00,01,10,11`. The rate order is `00→01,00→10,01→00,01→11,10→00,10→11,11→01,11→10`; simultaneous double changes are excluded. The independent transition model constrains the appropriate gain/loss pairs to equality. Both fits use the supplied `root_weights`, uniform by default; choose a product prior when root independence is part of the hypothesis. `bt_pagel_log_likelihood` evaluates supplied rates without fitting or simulation. Missing states are marginalised, but each trait must contain both observed states for fitting. [10]

The rate optimiser uses three simplex starts and bounded dimensionless log rates in $[-16,8]$, with rates scaled by mean edge length. It retains the independent optimum as an admissible dependent fit, preventing a negative LR from a failed local improvement. `BT_FIT_LIMIT` and `BT_FIT_BOUNDARY` flag limitations; small trees need not identify eight rates. Neither a positive LR nor a returned optimum establishes significance. A parametric bootstrap can generate two independent CTMC traits and refit both models through `resample`; its fitted null and treatment of constant replicates must be stated explicitly.
## Use the same draws for several scores
```python
from obuina import Tree, resample, adjust_p_values

with Tree("((A:1,B:1):1,(C:1,D:1):1);") as tree:
  phenotype = dict(A=0, B=1, C=0, D=1)
  genotype = dict(A=0, B=0, C=1, D=1)
  methods = ["treewas-simultaneous", "treewas-subsequent"]
  with tree.scorer(methods) as scores, tree.generator(genotype, "permutation") as null:
    observed = scores(phenotype, genotype)             # Complete score-only analysis.
    result = resample(observed, null.draw,
      lambda draw: scores(phenotype, draw),
      simulations=10000, seed=17, tails="upper", keep_samples=True)
  adjusted = adjust_p_values(result["p_values"], "holm")
```
This example explicitly tests exchangeable genotype labels. It does not silently label that null as treeWAS's homoplasy simulation. To use the published-style recipe, provide a background profile:
```python
from obuina import homoplasy_profile

# tree is an open Tree; background_traits may be a generator of locus mappings.
profile = homoplasy_profile(tree, background_traits)
result = tree.test_association(phenotype, genotype, methods,
  null="treewas", generator_options=profile, simulations=10000, seed=17)
```
Use `null="scoary"`, `"phyc"`, `"goldfinder"` or `"simphyni"` for the corresponding recipes. SimPhyNI requires the single `"simphyni"` score. A generator can also draw from an explicitly fitted `binary-ctmc` model or a prevalence-preserving `brownian-threshold` model. All generators are callable independently of testing. Seed zero is valid. Replicate-indexed Curupixa streams avoid global RNG state; separate worker objects reproduce the same draw irrespective of call order.

For a feature scan, iterate over loci and retain their scores or compact test summaries. For multiple scores on one pair, use a single vector callback as above. For multiple loci sharing the same phenotype null, create a callback which calculates all their scores from one shuffled phenotype. The driver never chooses a feature family or significance threshold for the caller. Holm, Bonferroni, BH and BY corrections are separate; BH needs the usual independence or positive-dependence justification, whereas BY accommodates arbitrary dependence at a power cost.
### C library
[The complete C example](../examples/association.c) prepares a scorer and generator, calculates the observed scores, and sends a `BT_METHOD_RESAMPLE` request through the common dispatcher. Build it as `obuina_association_example`. The callbacks are:
```c
crpx_status draw(void *user_data, uint64_t seed, size_t replicate);
crpx_status evaluate(void *user_data, double *scores, size_t count);
```
`draw` prepares **one** replicate in caller-owned state. `evaluate` fills every score from that replicate. A callback error aborts with no partial result. The driver copies observed scores, updates means and sample standard deviations online, and optionally retains `[replicate][score]` samples. Without retained samples its memory cost is $O(k)$ for $k$ scores, apart from the caller's workspace. Simulation counts must be explicit and positive; only the legacy `signal-d` convenience API retains its logged 1000-draw fallback.

`BT_TAIL_UPPER` and `BT_TAIL_LOWER` use inclusive comparisons. `BT_TAIL_ABSOLUTE` compares distances from a **prespecified** centre, zero by default. `BT_TAIL_TWO_SIDED` doubles the smaller inclusive tail, capped at one; `extreme` then records the smaller count. One-sided probabilities are $(r+1)/(B+1)$, preventing empirical zeros [15]. Comparisons use the represented floating-point scores exactly. The validity of a randomisation test still depends on its null and exchangeability; increasing $B$ only improves Monte Carlo resolution.

The existing D implementation now also exposes its exact raw dispersion and separate normalisation through the common API. Its convenience calculation preserves caper's two reference **p-scores** and strict-tail conventions; those are not replaced with the generic driver's inferential probabilities. See [the D reference](method-signal.md).
## Optional Pareto tails and effect shrinkage
Both are available to any method, including caller-defined scores. They are explicit extra calculations and preserve the empirical result.

`pareto-tail` fits a generalised Pareto distribution to strict excesses above an empirical threshold. The default top fraction is 0.1, with at least 20 nonidentical excesses. Probability-weighted moments estimate shape and scale [12]. Extrapolation is used only when no simulated score reaches the observation; within the sampled range the reported probability remains empirical. Shape can be negative, implying a finite endpoint: the model may then assign zero probability beyond that endpoint, reported with log probability $-\infty$. This is a model statement, not evidence of an exact empirical zero. Insufficient or degenerate tails return a recoverable error; `extrapolate_result` records the failure and preserves the empirical probability.

Obuina uses the standard PWM estimator, including negative shapes, rather than SimPhyNI's rank-offset estimator with shape truncated to $[0,0.9]$. Its minimum tail size is 20 rather than 10. These deliberate conventions are reported here so a run is not mistaken for exact SimPhyNI tail compatibility. Threshold sensitivity and tail fit require scientific assessment; extrapolation does not turn a small simulation into a well-calibrated extreme-tail experiment. For two-sided tests, fit upper and lower tails separately, double the smaller probability and cap at one. The SimPhyNI recipe then takes the larger result across anchored directions.
```python
from obuina import extrapolate_result, analyse

# result must retain its simulated samples. The original result is unchanged.
tail = extrapolate_result(result, tails="upper", fraction=0.1, minimum=20)
# Supply one effect and a positive standard error per feature.
shrunk = analyse("shrinkage", effects, predictors=standard_errors,
                 null_weight=1, max_iterations=2000, tolerance=1e-8)
```
Shrinkage fits a centred normal mixture with a point mass at zero, using a normal observation likelihood with known standard errors [13]. The result reports the scale grid, fitted weights, posterior means/SDs, local false-sign rates, local false-discovery rates and convergence. `null_weight=1` gives unpenalised mixture fitting; `10` adds SimPhyNI's null-biased Dirichlet penalty. Caller-supplied `scales` override the default 32-point grid. `simphyni_shrinkage` provides the upstream square-root-of-two grid and null penalty 10, without implicit feature subsampling or replacing zero errors.

**Shrinkage is an effect calculation, not a p-value adjustment.** A scalar score or p-value alone is insufficient. For a SimPhyNI-style working analysis, an effect can be the observed weighted log odds minus a specified null mean, with null SD used as its working uncertainty; retain the chosen anchored direction and explain that approximation. Null SD is not universally an estimator's standard error. Correlated genomic features, uncertain error estimates and mixture estimation affect interpretation of local error rates. Degenerate zero-SD features need an explicit policy and are rejected rather than silently assigned a positive error. Global frequentist multiplicity corrections remain separate.
## Deliberate scope and validation
We did not add Coinfinder's association/frequency test (its D statistic is already present), a full SEER/pyseer regression suite, graph-search pipelines, burden tests or joint genomic prediction. These were excluded by scope, not hidden behind unsupported selectors. Scoary's prefilters, treeWAS's terminal-only statistic, Evolink's outlier/classification workflows, Goldfinder's graph/report pipeline, SimPhyNI's Snakemake pipeline and full phylogenetic logistic covariance estimation are also outside the native methods described above. Obuina and Itauba remain independent: tree-aware scores belong here, while reusable Pareto and normal-mixture numerics live in Curupixa's portable `core`. [1–10,16–18]

The standard tests use no external software: exhaustive enumeration of all 256 pairs of four-tip binary patterns checks Scoary's maximum paths and support extremes against an independent path-subset search. Other tests cover exact branch scores, Faith/GSC examples, analytic tiny-tree likelihoods, raw-D consistency, shared-draw callback counts, failure retention, missing masks, zero-rate CTMCs, reproducible generators, multiplicity calculations and independent-worker concurrency. Curupixa tests compare exponential/finite-endpoint Pareto probabilities and normal-mixture posteriors against independent formulae. These tests establish implementation checks, not GWAS type-I-error calibration or equivalence to every upstream pipeline. Numerical model recovery and large published bacterial datasets remain necessary before scientific performance claims.
## References
1. Brynildsrud et al. (2016). Rapid scoring of genes in microbial pan-genome-wide association studies with Scoary. *Genome Biology*. doi:[10.1186/s13059-016-1108-8](https://doi.org/10.1186/s13059-016-1108-8).
2. Scoary2 (2024). *Genome Biology*. doi:[10.1186/s13059-024-03233-7](https://doi.org/10.1186/s13059-024-03233-7). Reference implementation: [revision 2c693224](https://github.com/MrTomRod/scoary-2/tree/2c693224b8e8821a5aced8ed4e46a66ef1ff725f).
3. Collins and Didelot (2018). A phylogenetic method to perform genome-wide association studies in microbes that accounts for population structure and recombination. *PLOS Computational Biology*. doi:[10.1371/journal.pcbi.1005958](https://doi.org/10.1371/journal.pcbi.1005958). [treeWAS revision f44fe94e](https://github.com/caitiecollins/treeWAS/tree/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5).
4. Farhat et al. (2013). Genomic analysis identifies targets of convergent positive selection in drug-resistant *Mycobacterium tuberculosis*. *Nature Genetics*. doi:[10.1038/ng.2747](https://doi.org/10.1038/ng.2747).
5. Saund et al. (2021). Hogwash. *Microbial Genomics*. doi:[10.1099/mgen.0.000469](https://doi.org/10.1099/mgen.0.000469). [Reference revision c4d1cc4f](https://github.com/katiesaund/hogwash/tree/c4d1cc4f3f0eb315ca81c5b93aac7279951ad8cf).
6. Evolink (2023). *Bioinformatics*. doi:[10.1093/bioinformatics/btad215](https://doi.org/10.1093/bioinformatics/btad215). [Reference revision eadfd03d](https://github.com/nlm-irp-jianglab/Evolink/tree/eadfd03d0f7037e1f83cee8faa083ed270eb4a2e).
7. Goldfinder (2024), preprint. doi:[10.1101/2024.04.29.591652](https://doi.org/10.1101/2024.04.29.591652). [Reference revision b24da420](https://github.com/fbaumdicker/goldfinder/tree/b24da4208c9d1139c00ab517f446a03f48889728).
8. SimPhyNI (2026). *Microbial Genomics*. doi:[10.1099/mgen.0.001791](https://doi.org/10.1099/mgen.0.001791). [Reference revision 314b0c38](https://github.com/jpeyemi/SimPhyNI/tree/314b0c382f1252d54c2c0a3cfb222795478ddf94).
9. Breslow and Clayton (1993). Approximate inference in generalized linear mixed models. *JASA*. doi:[10.2307/2290687](https://doi.org/10.2307/2290687).
10. Pagel (1994). Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters. *Proceedings of the Royal Society B*. doi:[10.1098/rspb.1994.0006](https://doi.org/10.1098/rspb.1994.0006).
11. Fritz and Purvis (2010). Selectivity in mammalian extinction risk and threat types: a new measure of phylogenetic signal strength in binary traits. *Conservation Biology*. doi:[10.1111/j.1523-1739.2010.01455.x](https://doi.org/10.1111/j.1523-1739.2010.01455.x).
12. Hosking and Wallis (1987). Parameter and quantile estimation for the generalized Pareto distribution. *Technometrics*. doi:[10.2307/1269343](https://doi.org/10.2307/1269343).
13. Stephens (2017). False discovery rates: a new deal. *Biostatistics*. doi:[10.1093/biostatistics/kxw041](https://doi.org/10.1093/biostatistics/kxw041).
14. Gerstein, Sonnhammer and Chothia (1994). Volume changes in protein evolution. *Journal of Molecular Biology* 236:1067–1078. GSC tree-based weighting.
15. Phipson and Smyth (2010). Permutation p-values should never be zero. *Statistical Applications in Genetics and Molecular Biology*. doi:[10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585).
16. Whelan et al. (2020). Coinfinder. *Microbial Genomics*. doi:[10.1099/mgen.0.000338](https://doi.org/10.1099/mgen.0.000338).
17. Lees et al. (2016). Sequence element enrichment analysis to determine the genetic basis of bacterial phenotypes. *Nature Communications*. doi:[10.1038/ncomms12797](https://doi.org/10.1038/ncomms12797).
18. Lees et al. (2018). pyseer: a comprehensive tool for microbial pangenome-wide association studies. *Bioinformatics*. doi:[10.1093/bioinformatics/bty539](https://doi.org/10.1093/bioinformatics/bty539).
<!-- SPDX-License-Identifier: MIT -->
