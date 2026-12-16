# Obuina validation report
[Published results](#published-results) · [Reproduce](#reproduce-the-report) · [Detailed checks](#all-release-checks)
## Published results
On **28 Centrarchidae species**, the Brownian compatibility estimator returned a diffusion variance of **0.05910363713** for gape width. `phytools::anc.ML` returned **0.05910363718**. The largest error among matched ancestral point estimates was $8.33 \times 10^{-17}$.

On **181 BritishBirds species**, 32 of which were red-listed, Obuina gave **D = 0.55866** and `caper::phylo.d` gave **D = 0.55674**. The observed score agreed to numerical precision. Both sets of simulated reference scores passed the distribution checks.

The release run passed 154 checks across 10 cases. The quick run passed 77 checks across five cases. The comparisons cover the Brownian compatibility estimator and binary D. They do not establish agreement for confidence intervals, other evolutionary models or other fitting procedures.
## Brownian motion
Both programs fitted the same rooted tree and complete tip values. Internal nodes were matched by their descendant taxa. The comparison uses the compatibility rate from the joint density with fitted ancestral states. Obuina's model comparison uses a separate marginal tip likelihood.

| Dataset | Tips | Seed | Obuina rate | phytools rate | Largest ancestral error | Joint log likelihood error |
| --- | --- | --- | --- | --- | --- | --- |
| Centrarchidae gape width | 28 | — | 0.0591036371282 | 0.0591036371801 | 8.32667e-17 | 1.42109e-14 |
| Unequal-depth six-tip tree | 6 | — | 0.333714285714 | 0.333714295081 | 4.44089e-16 | 1.77636e-15 |
| Balanced 32-tip Brownian simulation | 32 | 1985308 | 0.328673130611 | 0.328673132288 | 4.996e-16 | 7.10543e-15 |
| Irregular 64-tip Brownian simulation | 64 | 20260925 | 0.360631769382 | 0.360631769397 | 1.77636e-15 | 8.52651e-14 |

The Centrarchidae case uses the `gape.width` column from `sunfish.data` and the corresponding `sunfish.tree` distributed with phytools. The synthetic cases use known Brownian simulations on balanced and irregular trees, plus a fixed six-tip example. The gate allows an absolute error of $10^{-6}$ for the rate, ancestral estimates and joint log likelihood, and $2 \times 10^{-6}$ for the marginal rate derived from the joint sum of squares. These tolerances cover numerical optimisation and arithmetic differences. See Revell and Collar (2009), *Evolution* 63(4), 1090–1100, and [Revell (2024)](https://doi.org/10.7717/peerj.16505).
## Binary phylogenetic signal
Both implementations scored the same observed states and tested them against random assignment and a Brownian threshold process. The release run used 10,000 independent draws per reference and implementation. The two **p-scores** are proportions in separate directed tails. They are not complementary probabilities.

| Dataset | Tips | Observed score | D | Random p-score | Brownian p-score | Random / Brownian CDF gap |
| --- | --- | --- | --- | --- | --- | --- |
| Thomas (2008) BritishBirds, Red_list | 181 | 39.6796 | 0.558658 / 0.556736 | 0.0017 / 0.001 | 0.0208 / 0.0201 | 0.0091 / 0.0122 |
| Fritz and Purvis 16-tip example: clumped | 16 | 1 | -2.32822 / -2.35558 | 0 / 0 | 0.9461 / 0.9488 | 0.0127 / 0.007 |
| Fritz and Purvis 16-tip example: brownian | 16 | 5 | 0.0525155 / 0.0394485 | 0.05 / 0.0528 | 0.449 / 0.4555 | 0.0038 / 0.0129 |
| Fritz and Purvis 16-tip example: random | 16 | 6.5 | 0.953684 / 0.954509 | 0.3488 / 0.344 | 0.1046 / 0.1052 | 0.0068 / 0.0064 |
| Fritz and Purvis 16-tip example: dispersed | 16 | 8 | 1.87228 / 1.86686 | 0.9805 / 0.9779 | 0 / 0 | 0.0079 / 0.0148 |
| Seeded 96-tip tree with nine positive states | 96 | 8.4191 | -0.026517 / -0.0241766 | 0 / 0 | 0.5311 / 0.524 | 0.0074 / 0.0106 |

Paired estimates above are Obuina / caper. Different random streams explain why the D estimates differ even when the observed score agrees. For BritishBirds, the reference means and their Monte Carlo allowances give a D comparison envelope of 0.53827 to 0.57462. This envelope is a comparison criterion, not a biological confidence interval.

The suite checks the observed score, the mean and empirical cumulative distribution (CDF) of each reference, and the proportion in each tail. Mean and tail tolerances use six pooled Monte Carlo standard errors, with allowances for rounding or finite draws. The CDF criterion combines two Dvoretzky–Kiefer–Wolfowitz bounds. The D envelope propagates the two mean tolerances. BritishBirds uses Thomas's `Red_list` data as distributed with caper. The synthetic cases include the four published 16-tip patterns and a 96-tip unequal-depth tree with nine positive states. See Thomas (2008), *Proceedings of the Royal Society B* 275(1647), 2077–2083, and [Fritz and Purvis (2010)](https://doi.org/10.1111/j.1523-1739.2010.01455.x).
## Reproduce the report
The results above were measured with the source now in [Obuina commit `7e9c346`](https://github.com/leomrtns/obuina/commit/7e9c346f5d2037087e79b83a651ae019015aa92f) and Curupixa commit `a1adfc4258fe9c6bc771464934db9d2ef6d5d397`. The [original evidence at that revision](https://github.com/leomrtns/obuina/tree/7e9c346f5d2037087e79b83a651ae019015aa92f/validation/evidence/0.3.0) remains available for inspecting individual estimates or draws.

The run used R 4.5.0 on x86-64 Debian 13, GCC 14.2.0 and CMake 4.5.1. The reference packages were phytools 2.4-4, caper 1.0.4, ape 5.8-1, MASS 7.3-65 and mvtnorm 1.3-3. The two published datasets come from those package versions. The synthetic inputs and seeds are defined in the [Brownian comparison](anc_ml.R) and [D comparison](phylo_d.R). Prepare a separate R library containing the reference packages. Use `R_LIBS_USER` to point R at it if needed. R is only needed for external validation.

Run from the Obuina checkout. Set `BT_RSCRIPT` to an absolute executable path if the reference installation is not in `PATH`.

```sh
cmake -S . -B build-validation -DCMAKE_BUILD_TYPE=Release \
  -DBT_CURUPIXA_SOURCE_DIR=/path/to/curupixa \
  -DBT_VALIDATE_EXTERNAL=ON -DBT_EXTERNAL_PROFILE=release
cmake --build build-validation
ctest --test-dir build-validation -L external --output-on-failure
```

Read `build-validation/external-validation.md` for the new run. For a shorter check, use the `quick` profile. It keeps both published cases, the six-tip Brownian case and the clumped and dispersed 16-tip D patterns, with 2,000 draws per D reference.
## Local tests
The normal build needs no R. Run `ctest --test-dir build --output-on-failure` after building. The suite checks the shared-library and command-line interfaces alongside known numerical results. These include small-tree enumeration for discrete reconstruction, independent dense Gaussian calculations and seeded tests of variance and optimum shift recovery. Configure with `-DBT_SANITISE=ON` to build the native tests with address and undefined-behaviour sanitizers.

For a descriptive timing run on simulated trees, run `PYTHONPATH=python python3 tests/benchmark.py --tips 1000 10000 100000` from the repository root with the Release library built. Record the machine, compiler, input sizes and number of runs when citing timings.
## All release checks
The tables below give the recorded numerical comparisons. A reference of zero denotes a discrepancy or a diagnostic measured against zero. For D, check names ending in `strict` compare the reported tail proportion with its own draws. The cross-reference envelope records how far the D estimate lies outside the simulation allowance, which is zero when the estimate is inside it.

<details>
<summary>Brownian motion · 24 checks</summary>

| Case | Check | Obuina or diagnostic | Reference or target | Absolute difference | Tolerance | Pass |
| --- | --- | --- | --- | --- | --- | --- |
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

</details>

<details>
<summary>Binary D · 130 checks</summary>

| Case | Check | Obuina or diagnostic | Reference or target | Absolute difference | Tolerance | Pass |
| --- | --- | --- | --- | --- | --- | --- |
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

</details>
