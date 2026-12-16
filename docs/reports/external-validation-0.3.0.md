# Obuina 0.3.0 external validation report
[Validation protocol](../external-validation.md) · [Runtime provenance](external-validation-runtime.md) · [Release run outputs](../../validation/evidence/0.3.0/release/report.md)

Profile **release**. 2 of 2 external suites passed for this build.

The anc.ML suite compares Brownian joint-rate normalisation, ancestral point estimates and likelihood checks with phytools. The D suite compares the observed sister-clade score and simulations with caper. Both programs receive the same exported tree and data in each case. The reference tools are used only in this maintainer suite.
## Run summary

| Suite | Status | Cases | Checks | Attempt or blocker |
|---|---|---:|---:|---|
| anc_ml | passed | 4 | 24 | anc_ml/attempt-57a8688d5ed2 |
| phylo_d | passed | 6 | 130 | phylo_d/attempt-57a71e79a910 |

This run checks the cases and implementations listed below. It covers the BM compatibility estimator and binary-trait D, with the published trait and topology held fixed. Confidence intervals, other phytools models, and agreement between ShiVa search procedures require separate comparisons.
## Build identity

| Item | Value |
|---|---|
| obuina_version | 0.3.0 |
| obuina_git_head | cf3a682fadcedbdd0fc7a89649b5897bf742096f |
| curupixa_git_head | a1adfc4258fe9c6bc771464934db9d2ef6d5d397 |
| build_configuration | Release |
| system | Linux x86_64 |
| compiler | GNU 14.2.0 |
| cmake | 4.5.1 |
| sanitise | OFF |
| CLI SHA-256 | 75534ba8e2dbc1951070632ed11a01617a618a6538ee0b8c6aa4227b60a90b2e |
| Shared library SHA-256 | 9f86d7de881e326da4ebfd7993927664b870a73102a643f568d81b3d23bea16c |
| Source manifest SHA-256 | e49d770ad5935a6c142e66e10093941ae82b38f18f202ed20477dc46e7808baa |

Git HEAD identifies the base revision. The source manifest identifies the compiled and validation inputs, including working-tree edits. Every verified attempt contains a copy of that manifest and a SHA-256 inventory of its own inputs and outputs.
## Reproduce the comparisons
Prepare a dedicated R library with the versions below and an existing Curupixa source checkout. Run these commands from the Obuina source directory. Replace the Curupixa path and select the same profile as this report.

```sh
cmake -S . -B build-validation -DCMAKE_BUILD_TYPE=Release -DBT_VALIDATE_EXTERNAL=ON -DBT_EXTERNAL_PROFILE=release \
  -DBT_CURUPIXA_SOURCE_DIR=/path/to/curupixa
cmake --build build-validation
ctest --test-dir build-validation -L external --output-on-failure
cmake --build build-validation --target bt_external_report
```

| Package | Version | Source |
|---|---|---|
| ape | 5.8-1 | https://github.com/cran/ape/tree/82676497f56768c119ce5ba600e7c8db9f4ca486 |
| MASS | 7.3-65 | https://cran.r-project.org/package=MASS |
| mvtnorm | 1.3-3 | https://cran.r-project.org/package=mvtnorm |
| phytools | 2.4-4 | https://github.com/cran/phytools/tree/3c420d75f5d2f72aec19d9028233f0475e44f93b |
| caper | 1.0.4 | https://github.com/cran/caper/tree/34d437ccdafce09f759006290666d67c93e1a725 |

The per-case artefacts contain the exact Newick and trait inputs, Obuina command arguments, standard output and errors, both implementations' results, and the thresholds used for that comparison. The run-level record includes R session details, seeds and checksums. Brownian rate and point-estimate comparisons use absolute tolerances on the recorded metrics. The two D simulations use separate random streams from their counterparts. Their tolerances account for Monte Carlo variation.

## anc_ml
Attempt directory `anc_ml/attempt-57a8688d5ed2`
Started 2026-12-15T23:46:38Z and finished 2026-12-15T23:46:44Z. R 4.5.0 on x86_64-pc-linux-gnu.

| Case | Dataset | Tips | Recorded seed | Replicates per reference | Source | Design |
|---|---|---:|---:|---:|---|---|
| anc-ml-synthetic | Unequal-depth six-tip tree | 6 | NA | NA | Fixed Newick tree and exact measurements defined in anc_ml.R. | Complete univariate traits on a rooted bifurcating tree, with six tips at unequal depths. |
| anc-ml-sunfish | Centrarchidae gape width | 28 | NA | NA | Revell & Collar (2009), Evolution 63(4):1090–1100. Data: phytools 2.4-4 (CRAN source at 3c420d75f5d2f72aec19d9028233f0475e44f93b), sunfish.tree and the gape.width column of sunfish.data. | All 28 matched taxa, using the packaged gape width values and branch lengths as supplied. |
| anc-ml-balanced-32 | Balanced 32-tip Brownian simulation | 32 | 1985308 | NA | Obuina oracle fixture. Topology from ape::stree, independent Gaussian changes along edges. | Balanced bifurcating topology with uniformly sampled edge lengths and unequal observation depths. |
| anc-ml-irregular-64 | Irregular 64-tip Brownian simulation | 64 | 20260925 | NA | Obuina oracle fixture. Topology from ape::rtree, independent Gaussian changes along edges. | Random bifurcating topology with log-uniform edge lengths and unequal observation depths. |

| Case | Check | Obuina or diagnostic | Reference or target | Absolute difference | Tolerance | Pass |
|---|---|---:|---:|---:|---:|---|
| anc-ml-synthetic | anc.ML convergence code | 0 | 0 | 0 | 0 | TRUE |
| anc-ml-synthetic | joint ML diffusion variance | 0.333714285714286 | 0.333714295081303 | 9.3670173839655e-09 | 1e-06 | TRUE |
| anc-ml-synthetic | root state | 1.04285714285714 | 1.04285714285714 | 2.22044604925031e-16 | 1e-06 | TRUE |
| anc-ml-synthetic | maximum absolute error across ancestral states | 4.44089209850063e-16 | 0 | 4.44089209850063e-16 | 1e-06 | TRUE |
| anc-ml-synthetic | reconstructed joint log likelihood | -10.8403679711081 | -10.8403679711081 | 1.77635683940025e-15 | 1e-06 | TRUE |
| anc-ml-synthetic | marginal variance implied by joint residual sum of squares | 0.556190476190476 | 0.556190491802172 | 1.56116956029351e-08 | 2e-06 | TRUE |
| anc-ml-sunfish | anc.ML convergence code | 0 | 0 | 0 | 0 | TRUE |
| anc-ml-sunfish | joint ML diffusion variance | 0.0591036371281753 | 0.0591036371801034 | 5.19280798916277e-11 | 1e-06 | TRUE |
| anc-ml-sunfish | root state | 0.0352028376004584 | 0.0352028376004584 | 4.85722573273506e-17 | 1e-06 | TRUE |
| anc-ml-sunfish | maximum absolute error across ancestral states | 8.32667268468867e-17 | 0 | 8.32667268468867e-17 | 1e-06 | TRUE |
| anc-ml-sunfish | reconstructed joint log likelihood | 102.806957219629 | 102.806957219629 | 1.4210854715202e-14 | 1e-06 | TRUE |
| anc-ml-sunfish | marginal variance implied by joint residual sum of squares | 0.113985585890052 | 0.113985585990199 | 1.00147015680285e-10 | 2e-06 | TRUE |
| anc-ml-balanced-32 | anc.ML convergence code | 0 | 0 | 0 | 0 | TRUE |
| anc-ml-balanced-32 | joint ML diffusion variance | 0.328673130610938 | 0.328673132288372 | 1.67743408052701e-09 | 1e-06 | TRUE |
| anc-ml-balanced-32 | root state | 0.944323944536304 | 0.944323944536304 | 2.22044604925031e-16 | 1e-06 | TRUE |
| anc-ml-balanced-32 | maximum absolute error across ancestral states | 4.9960036108132e-16 | 0 | 4.9960036108132e-16 | 1e-06 | TRUE |
| anc-ml-balanced-32 | reconstructed joint log likelihood | -45.3636651309013 | -45.3636651309013 | 7.105427357601e-15 | 1e-06 | TRUE |
| anc-ml-balanced-32 | marginal variance implied by joint residual sum of squares | 0.636804190558692 | 0.63680419380872 | 3.25002846857103e-09 | 2e-06 | TRUE |
| anc-ml-irregular-64 | anc.ML convergence code | 0 | 0 | 0 | 0 | TRUE |
| anc-ml-irregular-64 | joint ML diffusion variance | 0.360631769382479 | 0.360631769396662 | 1.41827105615278e-11 | 1e-06 | TRUE |
| anc-ml-irregular-64 | root state | 1.19034822059895 | 1.19034822059895 | 0 | 1e-06 | TRUE |
| anc-ml-irregular-64 | maximum absolute error across ancestral states | 1.77635683940025e-15 | 0 | 1.77635683940025e-15 | 1e-06 | TRUE |
| anc-ml-irregular-64 | reconstructed joint log likelihood | -96.7725239330092 | -96.7725239330093 | 8.5265128291212e-14 | 1e-06 | TRUE |
| anc-ml-irregular-64 | marginal variance implied by joint residual sum of squares | 0.709993795971755 | 0.709993795999677 | 2.79222200916251e-11 | 2e-06 | TRUE |

### R session
```text
R version 4.5.0 (2025-04-11)
Platform: x86_64-pc-linux-gnu
Running under: Debian GNU/Linux 13 (trixie)

Matrix products: default
BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0

locale:
 [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
 [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
 [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
[10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   

time zone: Etc/UTC
tzcode source: system (glibc)

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

loaded via a namespace (and not attached):
 [1] doParallel_1.0.17       cli_3.6.4               nlme_3.1-168           
 [4] caper_1.0.4             rlang_1.1.5             generics_0.1.3         
 [7] clusterGeneration_1.3.8 scatterplot3d_0.3-44    quadprog_1.5-8         
[10] grid_4.5.0              expm_1.0-0              MASS_7.3-65            
[13] lifecycle_1.0.4         ape_5.8-1               foreach_1.5.2          
[16] mvtnorm_1.3-3           numDeriv_2016.8-1.1     compiler_4.5.0         
[19] igraph_2.1.4            codetools_0.2-20        coda_0.19-4.1          
[22] pkgconfig_2.0.3         Rcpp_1.0.14             DEoptim_2.2-8          
[25] fastmatch_1.1-6         optimParallel_1.0-2     maps_3.4.2.1           
[28] phangorn_2.12.1         lattice_0.22-7          digest_0.6.37          
[31] mnormt_2.1.1            parallel_4.5.0          magrittr_2.0.3         
[34] Matrix_1.7-3            tools_4.5.0             iterators_1.0.14       
[37] combinat_0.0-8          phytools_2.4-4         
```

## phylo_d
Attempt directory `phylo_d/attempt-57a71e79a910`
Started 2026-12-15T23:46:37Z and finished 2026-12-15T23:46:59Z. R 4.5.0 on x86_64-pc-linux-gnu.

| Case | Dataset | Tips | Recorded seed | Replicates per reference | Source | Design |
|---|---|---:|---:|---:|---|---|
| d-fritz-purvis-clumped | Fritz and Purvis 16-tip example: clumped | 16 | 7101 | 10000 | Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R | independent caper R seed 391; exact score and two simulated nulls |
| d-fritz-purvis-brownian | Fritz and Purvis 16-tip example: brownian | 16 | 7102 | 10000 | Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R | independent caper R seed 392; exact score and two simulated nulls |
| d-fritz-purvis-random | Fritz and Purvis 16-tip example: random | 16 | 7103 | 10000 | Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R | independent caper R seed 393; exact score and two simulated nulls |
| d-fritz-purvis-dispersed | Fritz and Purvis 16-tip example: dispersed | 16 | 7104 | 10000 | Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R | independent caper R seed 394; exact score and two simulated nulls |
| d-unequal-depth-skew | Seeded 96-tip tree with nine positive states | 96 | 7481 | 10000 | Synthetic; ape::rtree with exponential branch lengths and ape::rTraitCont; generation seed 8015 | independent caper R seed 483; exact score and two simulated nulls |
| d-british-birds-red-list | Thomas (2008) BritishBirds, Red_list | 181 | 7482 | 10000 | caper bundled BritishBirds; Thomas (2008), Proc. R. Soc. B 275:2077–2083 | independent caper R seed 493; exact score and two simulated nulls |

| Case | Check | Obuina or diagnostic | Reference or target | Absolute difference | Tolerance | Pass |
|---|---|---:|---:|---:|---:|---|
| d-fritz-purvis-clumped | tips | 16 | 16 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | ones | 8 | 8 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | replicate_count | 10000 | 10000 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | seed | 7101 | 7101 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | observed_score | 1 | 1 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-clumped | caper_published_score | 1 | 1 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-clumped | random_reported_mean | 6.586 | 6.586 | 0 | 3.293e-10 | TRUE |
| d-fritz-purvis-clumped | brownian_reported_mean | 4.907625 | 4.907625 | 0 | 2.4538125e-10 | TRUE |
| d-fritz-purvis-clumped | random_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | brownian_p_score_strict | 0.9461 | 0.9461 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | caper_random_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | caper_brownian_p_score_strict | 0.9488 | 0.9488 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | d_from_reported_means | -2.3282192597006 | -2.3282192597006 | 0 | 1.1641096298503e-10 | TRUE |
| d-fritz-purvis-clumped | caper_d_from_means | -2.35558435296245 | -2.35558435296245 | 0 | 1.17779217648123e-10 | TRUE |
| d-fritz-purvis-clumped | random_mean | 6.586 | 6.56725 | 0.0187500000000007 | 0.079484023540544 | TRUE |
| d-fritz-purvis-clumped | random_cdf_max_gap | 0.0127 | 0 | 0.0127 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-clumped | random_stable_tail | 0 | 0 | 0 | 0.000799955004312074 | TRUE |
| d-fritz-purvis-clumped | brownian_mean | 4.907625 | 4.90815 | 0.000524999999999665 | 0.120312549814055 | TRUE |
| d-fritz-purvis-clumped | brownian_cdf_max_gap | 0.0069999999999999 | 0 | 0.0069999999999999 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-clumped | brownian_stable_tail | 0.9461 | 0.9488 | 0.00269999999999992 | 0.0191411045961866 | TRUE |
| d-fritz-purvis-clumped | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | d_cross_reference_envelope | 0 | 0 | 0 | 1.722898219109e-10 | TRUE |
| d-fritz-purvis-brownian | tips | 16 | 16 | 0 | 0 | TRUE |
| d-fritz-purvis-brownian | ones | 8 | 8 | 0 | 0 | TRUE |
| d-fritz-purvis-brownian | replicate_count | 10000 | 10000 | 0 | 0 | TRUE |
| d-fritz-purvis-brownian | seed | 7102 | 7102 | 0 | 0 | TRUE |
| d-fritz-purvis-brownian | observed_score | 5 | 5 | 0 | 2.5e-10 | TRUE |
| d-fritz-purvis-brownian | caper_published_score | 5 | 5 | 0 | 2.5e-10 | TRUE |
| d-fritz-purvis-brownian | random_reported_mean | 6.579125 | 6.579125 | 0 | 3.2895625e-10 | TRUE |
| d-fritz-purvis-brownian | brownian_reported_mean | 4.912475 | 4.912475 | 0 | 2.4562375e-10 | TRUE |
| d-fritz-purvis-brownian | random_p_score_strict | 0.05 | 0.05 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-brownian | brownian_p_score_strict | 0.449 | 0.449 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-brownian | caper_random_p_score_strict | 0.0528 | 0.0528 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-brownian | caper_brownian_p_score_strict | 0.4555 | 0.4555 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-brownian | d_from_reported_means | 0.0525155251552517 | 0.0525155251552517 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-brownian | caper_d_from_means | 0.039448481347481 | 0.039448481347481 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-brownian | random_mean | 6.579125 | 6.579675 | 0.000549999999999606 | 0.0794431824494058 | TRUE |
| d-fritz-purvis-brownian | random_cdf_max_gap | 0.00380000000000003 | 0 | 0.00380000000000003 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-brownian | random_stable_tail | 0.05 | 0.0528 | 0.0028 | 0.0189442693365181 | TRUE |
| d-fritz-purvis-brownian | brownian_mean | 4.912475 | 4.935125 | 0.0226500000000005 | 0.122018437547863 | TRUE |
| d-fritz-purvis-brownian | brownian_cdf_max_gap | 0.0129 | 0 | 0.0129 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-brownian | brownian_stable_tail | 0.449 | 0.4555 | 0.00650000000000001 | 0.0424325328721541 | TRUE |
| d-fritz-purvis-brownian | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-fritz-purvis-brownian | d_cross_reference_envelope | 0 | 0 | 0 | 2.23239562776832e-10 | TRUE |
| d-fritz-purvis-random | tips | 16 | 16 | 0 | 0 | TRUE |
| d-fritz-purvis-random | ones | 8 | 8 | 0 | 0 | TRUE |
| d-fritz-purvis-random | replicate_count | 10000 | 10000 | 0 | 0 | TRUE |
| d-fritz-purvis-random | seed | 7103 | 7103 | 0 | 0 | TRUE |
| d-fritz-purvis-random | observed_score | 6.5 | 6.5 | 0 | 3.25e-10 | TRUE |
| d-fritz-purvis-random | caper_published_score | 6.5 | 6.5 | 0 | 3.25e-10 | TRUE |
| d-fritz-purvis-random | random_reported_mean | 6.576225 | 6.576225 | 0 | 3.2881125e-10 | TRUE |
| d-fritz-purvis-random | brownian_reported_mean | 4.93045 | 4.93045 | 0 | 2.465225e-10 | TRUE |
| d-fritz-purvis-random | random_p_score_strict | 0.3488 | 0.3488 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-random | brownian_p_score_strict | 0.1046 | 0.1046 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-random | caper_random_p_score_strict | 0.344 | 0.344 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-random | caper_brownian_p_score_strict | 0.1052 | 0.1052 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-random | d_from_reported_means | 0.953684434385016 | 0.953684434385016 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-random | caper_d_from_means | 0.954509275699504 | 0.954509275699504 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-random | random_mean | 6.576225 | 6.5743 | 0.00192499999999995 | 0.0786185408979861 | TRUE |
| d-fritz-purvis-random | random_cdf_max_gap | 0.00679999999999997 | 0 | 0.00679999999999997 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-random | random_stable_tail | 0.3488 | 0.344 | 0.00480000000000003 | 0.0405752976059248 | TRUE |
| d-fritz-purvis-random | brownian_mean | 4.93045 | 4.941 | 0.0105499999999994 | 0.119784261725467 | TRUE |
| d-fritz-purvis-random | brownian_cdf_max_gap | 0.00640000000000002 | 0 | 0.00640000000000002 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-random | brownian_stable_tail | 0.1046 | 0.1052 | 0.000600000000000003 | 0.0262053049215046 | TRUE |
| d-fritz-purvis-random | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-fritz-purvis-random | d_cross_reference_envelope | 0 | 0 | 0 | 2.76647544952697e-10 | TRUE |
| d-fritz-purvis-dispersed | tips | 16 | 16 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | ones | 8 | 8 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | replicate_count | 10000 | 10000 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | seed | 7104 | 7104 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | observed_score | 8 | 8 | 0 | 4e-10 | TRUE |
| d-fritz-purvis-dispersed | caper_published_score | 8 | 8 | 0 | 4e-10 | TRUE |
| d-fritz-purvis-dispersed | random_reported_mean | 6.578225 | 6.578225 | 0 | 3.2891125e-10 | TRUE |
| d-fritz-purvis-dispersed | brownian_reported_mean | 4.948275 | 4.948275 | 0 | 2.4741375e-10 | TRUE |
| d-fritz-purvis-dispersed | random_p_score_strict | 0.9805 | 0.9805 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | brownian_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | caper_random_p_score_strict | 0.9779 | 0.9779 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | caper_brownian_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | d_from_reported_means | 1.87228135832388 | 1.87228135832388 | 0 | 9.36140679161938e-11 | TRUE |
| d-fritz-purvis-dispersed | caper_d_from_means | 1.86685982130668 | 1.86685982130668 | 0 | 9.33429910653338e-11 | TRUE |
| d-fritz-purvis-dispersed | random_mean | 6.578225 | 6.57135 | 0.00687499999999996 | 0.0800786357785772 | TRUE |
| d-fritz-purvis-dispersed | random_cdf_max_gap | 0.00790000000000002 | 0 | 0.00790000000000002 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-dispersed | random_stable_tail | 0.9805 | 0.9779 | 0.00260000000000005 | 0.012323349925147 | TRUE |
| d-fritz-purvis-dispersed | brownian_mean | 4.948275 | 4.923275 | 0.0249999999999995 | 0.121729404583358 | TRUE |
| d-fritz-purvis-dispersed | brownian_cdf_max_gap | 0.0148 | 0 | 0.0148 | 0.0551394684760094 | TRUE |
| d-fritz-purvis-dispersed | brownian_stable_tail | 0 | 0 | 0 | 0.000799955004312074 | TRUE |
| d-fritz-purvis-dispersed | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | d_cross_reference_envelope | 0 | 0 | 0 | 3.78733522273031e-10 | TRUE |
| d-unequal-depth-skew | tips | 96 | 96 | 0 | 0 | TRUE |
| d-unequal-depth-skew | ones | 9 | 9 | 0 | 0 | TRUE |
| d-unequal-depth-skew | replicate_count | 10000 | 10000 | 0 | 0 | TRUE |
| d-unequal-depth-skew | seed | 7481 | 7481 | 0 | 0 | TRUE |
| d-unequal-depth-skew | observed_score | 8.41910480644024 | 8.41910480644024 | 0 | 4.20955240322012e-10 | TRUE |
| d-unequal-depth-skew | random_reported_mean | 15.9476170365273 | 15.9476170365273 | 0 | 7.97380851826365e-10 | TRUE |
| d-unequal-depth-skew | brownian_reported_mean | 8.61358137568504 | 8.61358137568504 | 0 | 4.30679068784252e-10 | TRUE |
| d-unequal-depth-skew | random_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-unequal-depth-skew | brownian_p_score_strict | 0.5311 | 0.5311 | 0 | 1e-14 | TRUE |
| d-unequal-depth-skew | caper_random_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-unequal-depth-skew | caper_brownian_p_score_strict | 0.524 | 0.524 | 0 | 1e-14 | TRUE |
| d-unequal-depth-skew | d_from_reported_means | -0.0265169925861068 | -0.0265169925861068 | 0 | 5e-11 | TRUE |
| d-unequal-depth-skew | caper_d_from_means | -0.0241766290849375 | -0.0241766290849375 | 0 | 5e-11 | TRUE |
| d-unequal-depth-skew | random_mean | 15.9476170365273 | 15.9350726899892 | 0.0125443465381405 | 0.16289643528022 | TRUE |
| d-unequal-depth-skew | random_cdf_max_gap | 0.00740000000000002 | 0 | 0.00740000000000002 | 0.0551394684760094 | TRUE |
| d-unequal-depth-skew | random_stable_tail | 0 | 0 | 0 | 0.000799955004312074 | TRUE |
| d-unequal-depth-skew | brownian_mean | 8.61358137568504 | 8.59652612477009 | 0.0170552509149537 | 0.209702924566255 | TRUE |
| d-unequal-depth-skew | brownian_cdf_max_gap | 0.0106 | 0 | 0.0106 | 0.0551394684760094 | TRUE |
| d-unequal-depth-skew | brownian_stable_tail | 0.5311 | 0.524 | 0.0071 | 0.0425619673150301 | TRUE |
| d-unequal-depth-skew | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-unequal-depth-skew | d_cross_reference_envelope | 0 | 0 | 0 | 1.10430437944942e-10 | TRUE |
| d-british-birds-red-list | tips | 181 | 181 | 0 | 0 | TRUE |
| d-british-birds-red-list | ones | 32 | 32 | 0 | 0 | TRUE |
| d-british-birds-red-list | replicate_count | 10000 | 10000 | 0 | 0 | TRUE |
| d-british-birds-red-list | seed | 7482 | 7482 | 0 | 0 | TRUE |
| d-british-birds-red-list | observed_score | 39.6795625228686 | 39.6795625228686 | 0 | 1.98397812614343e-09 | TRUE |
| d-british-birds-red-list | random_reported_mean | 47.9117533171324 | 47.9117533171324 | 0 | 2.39558766585662e-09 | TRUE |
| d-british-birds-red-list | brownian_reported_mean | 29.25912797308 | 29.25912797308 | 0 | 1.462956398654e-09 | TRUE |
| d-british-birds-red-list | random_p_score_strict | 0.0017 | 0.0017 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | brownian_p_score_strict | 0.0208 | 0.0208 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | caper_random_p_score_strict | 0.001 | 0.001 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | caper_brownian_p_score_strict | 0.0201 | 0.0201 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | d_from_reported_means | 0.558657795220837 | 0.558657795220837 | 0 | 5e-11 | TRUE |
| d-british-birds-red-list | caper_d_from_means | 0.556736106208183 | 0.556736106208183 | 0 | 5e-11 | TRUE |
| d-british-birds-red-list | random_mean | 47.9117533171324 | 47.894920909467 | 0.0168324076654329 | 0.20603293843907 | TRUE |
| d-british-birds-red-list | random_cdf_max_gap | 0.0091 | 0 | 0.0091 | 0.0551394684760094 | TRUE |
| d-british-birds-red-list | random_stable_tail | 0.0017 | 0.001 | 7e-04 | 0.0033725199641242 | TRUE |
| d-british-birds-red-list | brownian_mean | 29.25912797308 | 29.3611343735919 | 0.102006400511858 | 0.500927943280961 | TRUE |
| d-british-birds-red-list | brownian_cdf_max_gap | 0.0122 | 0 | 0.0122 | 0.0551394684760094 | TRUE |
| d-british-birds-red-list | brownian_stable_tail | 0.0208 | 0.0201 | 0.000699999999999999 | 0.0122233126277699 | TRUE |
| d-british-birds-red-list | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-british-birds-red-list | d_cross_reference_envelope | 0 | 0 | 0 | 1.61291722072853e-10 | TRUE |

### D estimates

| Case | Obuina D | caper D | Envelope lower | Envelope upper |
|---|---:|---:|---:|---:|
| d-fritz-purvis-clumped | -2.3282192597006 | -2.35558435296245 | -2.76053799111166 | -2.0376805813087 |
| d-fritz-purvis-brownian | 0.0525155251552517 | 0.039448481347481 | -0.0395980165454285 | 0.110776266897241 |
| d-fritz-purvis-random | 0.953684434385016 | 0.954509275699504 | 0.903953741277738 | 1.00300965177567 |
| d-fritz-purvis-dispersed | 1.87228135832388 | 1.86685982130668 | 1.72900358281979 | 2.04318820652319 |
| d-unequal-depth-skew | -0.0265169925861068 | -0.0241766290849375 | -0.0555738123592901 | 0.00437103087667821 |
| d-british-birds-red-list | 0.558657795220837 | 0.556736106208183 | 0.538272854427116 | 0.57462101470891 |

The envelope propagates the simulation allowances on both null means. It is a comparison criterion for this run, rather than an interval for the biological trait.

### R session
```text
R version 4.5.0 (2025-04-11)
Platform: x86_64-pc-linux-gnu
Running under: Debian GNU/Linux 13 (trixie)

Matrix products: default
BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0

locale:
 [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
 [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
 [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
[10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   

time zone: Etc/UTC
tzcode source: system (glibc)

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

loaded via a namespace (and not attached):
 [1] doParallel_1.0.17       cli_3.6.4               nlme_3.1-168           
 [4] caper_1.0.4             rlang_1.1.5             generics_0.1.3         
 [7] clusterGeneration_1.3.8 scatterplot3d_0.3-44    quadprog_1.5-8         
[10] grid_4.5.0              expm_1.0-0              MASS_7.3-65            
[13] lifecycle_1.0.4         ape_5.8-1               foreach_1.5.2          
[16] mvtnorm_1.3-3           numDeriv_2016.8-1.1     compiler_4.5.0         
[19] igraph_2.1.4            codetools_0.2-20        coda_0.19-4.1          
[22] pkgconfig_2.0.3         Rcpp_1.0.14             DEoptim_2.2-8          
[25] fastmatch_1.1-6         optimParallel_1.0-2     maps_3.4.2.1           
[28] phangorn_2.12.1         lattice_0.22-7          digest_0.6.37          
[31] mnormt_2.1.1            parallel_4.5.0          magrittr_2.0.3         
[34] Matrix_1.7-3            tools_4.5.0             iterators_1.0.14       
[37] combinat_0.0-8          phytools_2.4-4         
```

