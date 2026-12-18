# Obuina documentation
Obuina implements ancestral state reconstruction and phylogenetic comparative methods through a common request interface. The [README](../readme.md) shows how to build it and run a first analysis.
## Choose a guide
| What you need | Where to start |
|---|---|
| Start with a tree and trait table | [ASR and PCM tutorial](asr-pcm-tutorial.md) · [Input and output formats](inputs.md) |
| Install and call the library | [C and Python guide](library.md) · [Public header](../include/obuina.h) |
| Look up model equations, assumptions or citations | [Methods reference](methods.md) · [Limitations and work queue](limitations.md) |
| Work through numerical or categorical examples | [Continuous traits](tutorial-continuous.md) · [Discrete traits](tutorial-discrete.md) |
| Fit and compare continuous models | [Model comparison](tutorial-model-comparison.md) · [Root, covariance and model extensions](tutorial-extensions.md) |
| Handle missing or uncertain observations | [Missing and uncertain data](missing-data-and-uncertainty.md) |
| Work with a specialist method | [Binary D and continuous dispersion](method-signal.md) · [ShiVa shifts](method-shiva.md) · [Composition analysis](tutorial-composition.md) |
| Check published validation | [Validation report](../validation/README.md) |
| Combine scores, replicate generators and tail estimates | [Compatibility matrix](association.md#compatibility-matrix) · [Examples and conventions](association.md) · [Current status and open decisions](association.md#current-status-and-open-decisions) |
## Method catalogue
The stable method name can be passed to `bt_method_lookup` in C or to `Tree.analyse` in Python. Run `obuina methods` or call `obuina.methods()` in Python to list the methods in an installed library. The returned method ID selects the request and its result payload. `bt_result_data` borrows the result until `bt_result_free`. See the [public header](../include/obuina.h) for complete parameter and ownership contracts.

| Method name | What it supplies | Input or main restriction | C result payload | CLI or example |
|---|---|---|---|---|
| `brownian` | Brownian tip ML and conditional ancestral mean and variance | Scalar trait, positive branches | `bt_brownian_result` | `brownian` |
| `brownian-batch` | Independent Brownian fits | Numeric matrix with one trait per column | `bt_brownian_batch_result` | `brownian --traits` |
| `morley-bm` | Brownian tip likelihood with an additional compatibility rate | Scalar trait, positive branches | `bt_gaussian_result` | `morley-bm` |
| `ou` | Homogeneous OU fit and reconstruction | Scalar trait, positive branches | `bt_gaussian_result` | `ou` |
| `early-burst` | Declining diffusion rate without attraction | Scalar trait, positive branches | `bt_gaussian_result` | `early-burst` |
| `ehd` | Declining diffusion with attraction and a potential variance peak | Scalar trait, positive branches; observed tip ages constrain rate identifiability | `bt_gaussian_result` | `ehd` |
| `regime-ou` | OU conditional on supplied edge regimes | Scalar trait and node-indexed arrays for supplied regime fields; root entries ignored | `bt_gaussian_result` | `regime-ou` |
| `shiva` | Sparse search for optimum and diffusion shifts | Scalar trait, ultrametric tree | `bt_shiva_result` | `shiva` |
| `pgls` | Gaussian regression with Brownian residual covariance | Complete response/predictor rows, positive branches | `bt_pgls_result` | `pgls` |
| `pgls-lambda` | PGLS with fixed or estimated Pagel's λ | Same as PGLS | `bt_lambda_result` | `pgls-lambda` |
| `pic` | Standardised phylogenetic independent contrasts | Scalar trait, strictly bifurcating tree with positive branches | `bt_pic_result` | `pic` |
| `discrete` | Equal-rates CTMC likelihood and marginal states | Finite state alphabet, nonnegative branches | `bt_discrete_result` | `discrete` |
| `discrete-likelihoods` | Equal-rates CTMC with uncertain tip observations | Node × state observation-likelihood matrix | `bt_discrete_result` | [C and Python example](missing-data-and-uncertainty.md) |
| `parsimony` | Ordered or unordered minimum-cost states | Finite alphabet; branch lengths optional | `bt_parsimony_result` | `parsimony` |
| `signal-d` | Fritz and Purvis's D and two reference tail scores | Binary trait with both states present and positive branches | `bt_signal_result` | `signal-d` |
| `signal-dispersion` | D's raw dispersion without simulations | Binary tips, positive branches | `double` | `signal-dispersion` |
| `signal-squared` | Sum of squared parent–child differences after weighted upward reconstruction | Finite real tips, positive branches; no simulations or D normalisation | `double` | `signal-squared` |
| `signal-scale` | D from observed dispersion and supplied BM/random means | Three numbers; no tree | `double` | [Association guide](association.md) |
| `scoary` | Maximum contrasting edge-disjoint tip pairs and support extremes | Two binary traits, bifurcating tree; pairwise missing allowed | `bt_pair_score` | `scoary --predictor` |
| `treewas-simultaneous` | Coincident-change association | Two traits; supplied histories optional | `bt_pair_score` | `treewas-simultaneous --predictor` |
| `treewas-subsequent` | Mean integrated branch agreement | Two traits; supplied histories optional | `bt_pair_score` | `treewas-subsequent --predictor` |
| `phyc` | Genotype gains on phenotype-positive branches | Binary traits/histories; optional edge mask | `bt_pair_score` | `phyc --predictor` |
| `evolink` | Diversity-based association and prevalence indices | Binary traits, positive phenotype-subset diversity | `bt_pair_score` | `evolink --predictor` |
| `goldfinder` | Signed simultaneous-change score | Binary traits or supplied histories | `bt_pair_score` | `goldfinder --predictor` |
| `simphyni` | Weighted log odds ratio | Binary traits, GSC or supplied weights; pairwise missing allowed | `bt_pair_score` | `simphyni --predictor` |
| `pgls-association` | Continuous-response regression; first predictor's t score | Complete rows; extra covariates permitted | `bt_lambda_result` | `pgls-association --predictors` |
| `phylo-logistic` | Binary regression with a fixed phylogenetic covariance penalty | Complete rows; dense covariance; caller fixes variance scale | `bt_logistic_result` | `phylo-logistic --predictors` |
| `pagel-binary` | Independent/dependent binary CTMC fits and LR score | Two binary traits; both states observed in each | `bt_pagel_result` | `pagel-binary --predictor` |
| `binary-fit` | Stationary-root gain/loss CTMC ML | Binary tips, nonnegative lengths | `bt_binary_model` | `binary-fit` |
| `simphyni-fit` | Marginal-flow simulation rates and joint MAP root | Binary tips; optional branch cap | `bt_binary_model` | `simphyni-fit` |
| `resample` | Shared-replicate empirical test for any score vector | Explicit count, draw and score callbacks; no tree needed | `bt_resampling_result` | [C/Python examples](association.md#use-the-same-draws-for-several-scores) |
| `pareto-tail` | Optional fitted tail extrapolation | Retained numerical null samples; no tree | `bt_pareto_result` | [Statistical conventions](association.md#optional-pareto-tails-and-effect-shrinkage) |
| `shrinkage` | Normal-mixture effect shrinkage and local error rates | Effects and positive standard errors across features; no tree | `bt_shrinkage_result` | [Statistical conventions](association.md#optional-pareto-tails-and-effect-shrinkage) |
| `composition-transform` | CLR, ILR or ALR coordinates | Positive parts; no tree required | `bt_vector_result` | [Compositional example](tutorial-composition.md) |
| `composition-pic` | Vector independent contrasts and optional noise correction | Coordinate matrix on a bifurcating tree with positive branches | `bt_composition_pic_result` | [Compositional example](tutorial-composition.md) |
| `composition-noise` | Counting-noise term for CLR distances | Parts and weighted count squares; no tree required | `double` | [Compositional example](tutorial-composition.md) |
| `inspect` | Tree validation, depth ranges and ultrametricity | Complete nonnegative branch lengths and unique tip labels | `bt_tree_info` | `inspect` |
| `midpoint` | Midpoint rooting | Complete nonnegative branch lengths | Tree via `bt_result_take_tree` | `prepare --midpoint` |
| `extend-tips` | Extend terminal edges to the maximum depth | Complete nonnegative branch lengths | Tree via `bt_result_take_tree` | `prepare --extend-tips` |
| `upgma` | UPGMA from Euclidean trait distances | Complete numeric features and taxon names; no tree required | Tree via `bt_result_take_tree` | `upgma` |

The [model comparison tutorial](tutorial-model-comparison.md) uses comparable likelihoods on the same observations. D, contrasts and parsimony have their own outputs and objectives.
<!-- SPDX-License-Identifier: MIT -->
