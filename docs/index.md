# Obuina documentation
Obuina is a C library and command-line program for ancestral state reconstruction and phylogenetic comparative methods. All the methods below use the common request interface. The native library needs a C toolchain and Curupixa at build time. R, numerical add-ons and external comparison programs are not required to install or use it.

Start with the [ASR and PCM tutorial](asr-pcm-tutorial.md) for tree and trait conventions, or the [dynamic C library guide](library.md) for a program that fits and compares several models through one context. The [methods reference](methods.md) gives equations and citations. [Trees and observations](inputs.md) covers preparation, missing data and independent batches.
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
| `composition-transform` | CLR, ILR or ALR coordinates | Positive parts; no tree required | `bt_vector_result` | [Compositional example](tutorial-composition.md) |
| `composition-pic` | Vector independent contrasts and optional noise correction | Coordinate matrix on a bifurcating tree with positive branches | `bt_composition_pic_result` | [Compositional example](tutorial-composition.md) |
| `composition-noise` | Counting-noise term for CLR distances | Parts and weighted count squares; no tree required | `double` | [Compositional example](tutorial-composition.md) |
| `inspect` | Tree validation, depth ranges and ultrametricity | Complete nonnegative branch lengths and unique tip labels | `bt_tree_info` | `inspect` |
| `midpoint` | Midpoint rooting | Complete nonnegative branch lengths | Tree via `bt_result_take_tree` | `prepare --midpoint` |
| `extend-tips` | Extend terminal edges to the maximum depth | Complete nonnegative branch lengths | Tree via `bt_result_take_tree` | `prepare --extend-tips` |
| `upgma` | UPGMA from Euclidean trait distances | Complete numeric features and taxon names; no tree required | Tree via `bt_result_take_tree` | `upgma` |

Use [model comparison](tutorial-model-comparison.md) only for comparable likelihoods on the same observations. D, contrasts and parsimony have their own outputs and objectives. The [limitations and work queue](limitations.md) notes unsupported combinations, and [validation](validation.md) describes the reference calculations used to check the shipped methods.
