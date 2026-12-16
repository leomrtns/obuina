# Comparing continuous evolutionary models
[Method catalogue](index.md) · [Methods reference](methods.md) · [Run the C example](library.md#prepare-one-trait-and-compare-candidate-models)
## What changes between models?
Brownian motion assumes constant diffusion with no directional tendency. Its fixed-root marginal variance grows linearly. In an Ornstein–Uhlenbeck process, attraction to an optimum limits the long-term variance while diffusion remains constant. Early burst reduces diffusion as time passes but retains previous differences between lineages. Early High Disparity combines reduced diffusion with attraction, so the process variance can rise and then decline.

![Marginal variance against elapsed time for Brownian motion, OU, early burst and EHD](figures/continuous-variance.svg)

*Original analytic illustration.* The root is fixed and diffusion variance at the root is one in every model. Attraction is $0.45$ for OU and EHD, and diffusion decay is $0.35$ for early burst and EHD, in inverse time units. The point marks the EHD variance peak. These curves represent theoretical marginal process variance. They are not curves fitted to the fossil data. See [Ely and Machado](https://doi.org/10.64898/2026.09.25.753454) for the EHD model and [Harmon et al.](https://doi.org/10.1111/j.1558-5646.2010.01025.x) for early burst.
## Hold the data and tree fixed
The [runnable C example](library.md#prepare-one-trait-and-compare-candidate-models) fits BM, OU, early burst and EHD to one response on an eight-tip tree. Unequal tip depths are deliberate. On a strictly ultrametric tree, a fixed-root EHD fit cannot distinguish attraction from diffusion decay by estimating both rates from tips alone. If a peak time is reported, compare it with the age range of the tips and examine the model's boundary and identifiability diagnostics. On an unequal-depth tree, weak attraction can also trade off against an extreme fitted optimum while the tree spans only a small part of the implied trajectory.

Leave unknown observations missing when comparing fitted models. Each likelihood candidate must use the same observed tips and the same response scale. Using filled-in values as if measured can favour a model resembling the imputation step. When comparing regressions, use a common data subset across predictors as well.

Rank candidates by AICc when the sample size permits the correction. The log likelihood alone does not account for how many parameters were fitted. Report the difference in AICc alongside model assumptions and fitted values. When the best model has a parameter on a limit shared by a simpler model, examine both rather than interpreting a tiny numerical difference as evidence for a distinct process. The [methods reference](methods.md#comparing-gaussian-fits) gives the formula and parameter-count convention.
## Run the same comparison from the command line
Run from the project root after building Obuina. These values are illustrative and correspond to the C example.
```sh
mkdir -p local/tutorial
printf '%s\n' '(((A:1,B:2):1,(C:2,D:3):1):1,((E:1,F:2):2,(G:3,H:2):1):1);' > local/tutorial/models.nwk
printf 'taxon\tvalue\nA\t6.7\nB\t5.7\nC\t3.3\nD\t4.1\nE\t3.2\nF\t1.7\nG\t2.8\nH\t3.6\n' > local/tutorial/models.tsv
build/obuina compare --models brownian,ou,early-burst,ehd \
  --tree local/tutorial/models.nwk --data local/tutorial/models.tsv --trait value \
  --prefix local/tutorial/models
cat local/tutorial/models.comparison.tsv
```
For these invented observations, OU has the smallest AIC (29.33). Brownian motion has the smallest AICc (34.29). EHD has the highest fitted likelihood but estimates five parameters from eight tips, giving it an AICc of 61.20. Different rankings are expected here because the correction penalises the more flexible fits more strongly for this sample size.

Use `build/obuina methods` to list registered names. To inspect a single reconstruction, replace the comparison and its model list with the method name, such as `ou`. Report the trait scale and branch-length units alongside fitted rates. An OU attraction value per million years and one per substitution express different assumptions even when their numerical values agree.
## Interpret the result in the context of the tree
Morley and colleagues found that OU sometimes outperformed BM in model selection even though traits were simulated from BM, especially when the underlying history was reticulate. Fit rankings can reflect the way the tree approximates trait dependence. A fitted optimum or variance peak does not by itself demonstrate selection or locate an ecological event. See [Morley et al., Table 4](https://arxiv.org/abs/2603.25986v1) and [Cooper et al. (2016)](https://doi.org/10.1111/bij.12701).

A separate question is whether known clades or branches change the mean optimum or diffusion. Fit specified regimes when the changes are motivated independently. The [shift detection guide](method-shiva.md) illustrates the conditional mean and variance under separate shifts and describes the automatic search.
<!-- SPDX-License-Identifier: MIT -->
