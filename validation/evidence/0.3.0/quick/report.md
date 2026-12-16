# Obuina external validation report
Profile **quick**. 2 of 2 external suites passed for this build.

The anc.ML suite compares Brownian joint-rate normalisation, ancestral point estimates and likelihood checks with phytools. The D suite compares the observed sister-clade score and simulations with caper. Both programs receive the same exported tree and data in each case. The reference tools are used only in this maintainer suite.
## Run summary

| Suite | Status | Cases | Checks | Attempt or blocker |
|---|---|---:|---:|---|
| anc_ml | passed | 2 | 12 | anc_ml/attempt-588826266b7c |
| phylo_d | passed | 3 | 65 | phylo_d/attempt-588728b5935c |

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
cmake -S . -B build-validation -DCMAKE_BUILD_TYPE=Release -DBT_VALIDATE_EXTERNAL=ON -DBT_EXTERNAL_PROFILE=quick \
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
Attempt directory `anc_ml/attempt-588826266b7c`
Started 2026-12-15T23:47:51Z and finished 2026-12-15T23:47:54Z. R 4.5.0 on x86_64-pc-linux-gnu.

| Case | Dataset | Tips | Recorded seed | Replicates per reference | Source | Design |
|---|---|---:|---:|---:|---|---|
| anc-ml-synthetic | Unequal-depth six-tip tree | 6 | NA | NA | Fixed Newick tree and exact measurements defined in anc_ml.R. | Complete univariate traits on a rooted bifurcating tree, with six tips at unequal depths. |
| anc-ml-sunfish | Centrarchidae gape width | 28 | NA | NA | Revell & Collar (2009), Evolution 63(4):1090–1100. Data: phytools 2.4-4 (CRAN source at 3c420d75f5d2f72aec19d9028233f0475e44f93b), sunfish.tree and the gape.width column of sunfish.data. | All 28 matched taxa, using the packaged gape width values and branch lengths as supplied. |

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
Attempt directory `phylo_d/attempt-588728b5935c`
Started 2026-12-15T23:47:51Z and finished 2026-12-15T23:47:57Z. R 4.5.0 on x86_64-pc-linux-gnu.

| Case | Dataset | Tips | Recorded seed | Replicates per reference | Source | Design |
|---|---|---:|---:|---:|---|---|
| d-fritz-purvis-clumped | Fritz and Purvis 16-tip example: clumped | 16 | 7101 | 2000 | Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R | independent caper R seed 391; exact score and two simulated nulls |
| d-fritz-purvis-dispersed | Fritz and Purvis 16-tip example: dispersed | 16 | 7104 | 2000 | Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R | independent caper R seed 394; exact score and two simulated nulls |
| d-british-birds-red-list | Thomas (2008) BritishBirds, Red_list | 181 | 7482 | 2000 | caper bundled BritishBirds; Thomas (2008), Proc. R. Soc. B 275:2077–2083 | independent caper R seed 493; exact score and two simulated nulls |

| Case | Check | Obuina or diagnostic | Reference or target | Absolute difference | Tolerance | Pass |
|---|---|---:|---:|---:|---:|---|
| d-fritz-purvis-clumped | tips | 16 | 16 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | ones | 8 | 8 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | replicate_count | 2000 | 2000 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | seed | 7101 | 7101 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | observed_score | 1 | 1 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-clumped | caper_published_score | 1 | 1 | 0 | 5e-11 | TRUE |
| d-fritz-purvis-clumped | random_reported_mean | 6.557875 | 6.557875 | 0 | 3.2789375e-10 | TRUE |
| d-fritz-purvis-clumped | brownian_reported_mean | 4.99625 | 4.99625 | 0 | 2.498125e-10 | TRUE |
| d-fritz-purvis-clumped | random_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | brownian_p_score_strict | 0.9555 | 0.9555 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | caper_random_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | caper_brownian_p_score_strict | 0.939 | 0.939 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-clumped | d_from_reported_means | -2.55903305851277 | -2.55903305851277 | 0 | 1.27951652925638e-10 | TRUE |
| d-fritz-purvis-clumped | caper_d_from_means | -2.40240355174525 | -2.40240355174525 | 0 | 1.20120177587263e-10 | TRUE |
| d-fritz-purvis-clumped | random_mean | 6.557875 | 6.556125 | 0.00175000000000036 | 0.177482417602647 | TRUE |
| d-fritz-purvis-clumped | random_cdf_max_gap | 0.00950000000000001 | 0 | 0.00950000000000001 | 0.123295599755564 | TRUE |
| d-fritz-purvis-clumped | random_stable_tail | 0 | 0 | 0 | 0.00399887553879603 | TRUE |
| d-fritz-purvis-clumped | brownian_mean | 4.99625 | 4.923125 | 0.0731250000000001 | 0.269324064004688 | TRUE |
| d-fritz-purvis-clumped | brownian_cdf_max_gap | 0.025 | 0 | 0.025 | 0.123295599755564 | TRUE |
| d-fritz-purvis-clumped | brownian_stable_tail | 0.9555 | 0.939 | 0.0165000000000001 | 0.0434973355043484 | TRUE |
| d-fritz-purvis-clumped | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-fritz-purvis-clumped | d_cross_reference_envelope | 0 | 0 | 0 | 2.18870234219482e-10 | TRUE |
| d-fritz-purvis-dispersed | tips | 16 | 16 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | ones | 8 | 8 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | replicate_count | 2000 | 2000 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | seed | 7104 | 7104 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | observed_score | 8 | 8 | 0 | 4e-10 | TRUE |
| d-fritz-purvis-dispersed | caper_published_score | 8 | 8 | 0 | 4e-10 | TRUE |
| d-fritz-purvis-dispersed | random_reported_mean | 6.55175 | 6.55175 | 0 | 3.275875e-10 | TRUE |
| d-fritz-purvis-dispersed | brownian_reported_mean | 4.926375 | 4.926375 | 0 | 2.4631875e-10 | TRUE |
| d-fritz-purvis-dispersed | random_p_score_strict | 0.982 | 0.982 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | brownian_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | caper_random_p_score_strict | 0.974 | 0.974 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | caper_brownian_p_score_strict | 0 | 0 | 0 | 1e-14 | TRUE |
| d-fritz-purvis-dispersed | d_from_reported_means | 1.89102514804276 | 1.89102514804276 | 0 | 9.4551257402138e-11 | TRUE |
| d-fritz-purvis-dispersed | caper_d_from_means | 1.9129951575772 | 1.9129951575772 | 0 | 9.564975787886e-11 | TRUE |
| d-fritz-purvis-dispersed | random_mean | 6.55175 | 6.562375 | 0.0106250000000001 | 0.183105406142828 | TRUE |
| d-fritz-purvis-dispersed | random_cdf_max_gap | 0.0155 | 0 | 0.0155 | 0.123295599755564 | TRUE |
| d-fritz-purvis-dispersed | random_stable_tail | 0.982 | 0.974 | 0.00800000000000001 | 0.0289784784976264 | TRUE |
| d-fritz-purvis-dispersed | brownian_mean | 4.926375 | 4.98775 | 0.061375 | 0.274253573343572 | TRUE |
| d-fritz-purvis-dispersed | brownian_cdf_max_gap | 0.023 | 0 | 0.023 | 0.123295599755564 | TRUE |
| d-fritz-purvis-dispersed | brownian_stable_tail | 0 | 0 | 0 | 0.00399887553879603 | TRUE |
| d-fritz-purvis-dispersed | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-fritz-purvis-dispersed | d_cross_reference_envelope | 0 | 0 | 0 | 4.80547883382341e-10 | TRUE |
| d-british-birds-red-list | tips | 181 | 181 | 0 | 0 | TRUE |
| d-british-birds-red-list | ones | 32 | 32 | 0 | 0 | TRUE |
| d-british-birds-red-list | replicate_count | 2000 | 2000 | 0 | 0 | TRUE |
| d-british-birds-red-list | seed | 7482 | 7482 | 0 | 0 | TRUE |
| d-british-birds-red-list | observed_score | 39.6795625228686 | 39.6795625228686 | 0 | 1.98397812614343e-09 | TRUE |
| d-british-birds-red-list | random_reported_mean | 47.8365913625502 | 47.8365913625502 | 0 | 2.39182956812751e-09 | TRUE |
| d-british-birds-red-list | brownian_reported_mean | 29.4270052560429 | 29.4270052560429 | 0 | 1.47135026280215e-09 | TRUE |
| d-british-birds-red-list | random_p_score_strict | 0.0025 | 0.0025 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | brownian_p_score_strict | 0.0225 | 0.0225 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | caper_random_p_score_strict | 5e-04 | 5e-04 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | caper_brownian_p_score_strict | 0.0245 | 0.0245 | 0 | 1e-14 | TRUE |
| d-british-birds-red-list | d_from_reported_means | 0.556914055944023 | 0.556914055944023 | 0 | 5e-11 | TRUE |
| d-british-birds-red-list | caper_d_from_means | 0.554753407096563 | 0.554753407096563 | 0 | 5e-11 | TRUE |
| d-british-birds-red-list | random_mean | 47.8365913625502 | 47.8837861920874 | 0.0471948295372471 | 0.464953568545001 | TRUE |
| d-british-birds-red-list | random_cdf_max_gap | 0.0159999999999999 | 0 | 0.0159999999999999 | 0.123295599755564 | TRUE |
| d-british-birds-red-list | random_stable_tail | 0.0025 | 5e-04 | 0.002 | 0.00892832743455368 | TRUE |
| d-british-birds-red-list | brownian_mean | 29.4270052560429 | 29.4575392539146 | 0.0305339978717214 | 1.1278095160204 | TRUE |
| d-british-birds-red-list | brownian_cdf_max_gap | 0.018 | 0 | 0.018 | 0.123295599755564 | TRUE |
| d-british-birds-red-list | brownian_stable_tail | 0.0225 | 0.0245 | 0.002 | 0.0298840224808394 | TRUE |
| d-british-birds-red-list | reference_scale_separated | 1 | 1 | 0 | 0 | TRUE |
| d-british-birds-red-list | d_cross_reference_envelope | 0 | 0 | 0 | 1.67859032829872e-10 | TRUE |

### D estimates

| Case | Obuina D | caper D | Envelope lower | Envelope upper |
|---|---:|---:|---:|---:|
| d-fritz-purvis-clumped | -2.55903305851277 | -2.40240355174525 | -3.53437192076855 | -1.75679851385574 |
| d-fritz-purvis-dispersed | 1.89102514804276 | 1.9129951575772 | 1.6173865574345 | 2.4506217645443 |
| d-british-birds-red-list | 0.556914055944023 | 0.554753407096563 | 0.511963833802688 | 0.594571303479513 |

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

