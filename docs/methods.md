# Methods and assumptions
For bacterial GWAS scores, phylogenetic regression, correlated binary evolution and shared randomisation tests, see the [association reference](association.md). The [complete selector table](index.md#method-catalogue) maps every method to the common C/Python interface.
[Method catalogue](index.md) · [Practical tutorial](asr-pcm-tutorial.md) · [Trees and observations](inputs.md)

This reference describes the effective models and their output conventions. The [dynamic C library guide](library.md) specifies the application interface and the [continuous model tutorial](tutorial-model-comparison.md) develops a worked comparison.
## Continuous traits
### Brownian motion and ancestral states
On an edge of length $t$, Brownian change is normally distributed with mean zero and variance $\sigma^2t$. Let $C_{ij}$ be the shared root-to-MRCA length, with $C_{ii}$ equal to the root-to-tip depth. The tip model is
$$
\mathbf y\sim\mathcal N(\mu\mathbf1,\sigma^2 C).
$$
For the observed tips, let $T$ be their count, $\mathbf y$ their data and $C$ their covariance-factor submatrix relative to the original tree root. The fitted root mean and diffusion variance are
$$
\hat\mu=\frac{\mathbf1^TC^{-1}\mathbf y}{\mathbf1^TC^{-1}\mathbf1},\qquad
\hat\sigma^2=\frac{(\mathbf y-\hat\mu\mathbf1)^TC^{-1}(\mathbf y-\hat\mu\mathbf1)}{T}.
$$
The reported profile log likelihood includes $\log|C|$ and all Gaussian constants. Curupixa's Gaussian pruning evaluates it in $O(N)$ time without constructing $C$. Obuina maps missing observations (`NAN` in C) to an observed-descendant tree, retaining the original root and relevant lengths, then delegates fitting/reconstruction upstream. It maps results back to original IDs and predicts entirely unobserved subtrees by propagating the parent's conditional mean and adding $\hat\sigma^2t$ per edge to its variance. The fit's denominator counts observed tips only.

A downward and an upward pass compute every retained node's conditional mean and variance using a flat root prior and the fitted $\hat\sigma^2$. Thus internal estimates use all observed tips, including observations outside the node's descendant subtree. Exactly observed tip variances are zero; missing tip predictions have conditional process uncertainty.

Conditional ASR variances include uncertainty in the ancestral root state under its flat prior. They exclude uncertainty from estimating the diffusion variance, the tree, measurement and the evolutionary model. A normal interval `mean ± 1.96*sqrt(variance)` is conditional on those assumptions. Positive edge lengths, at least two observed tips with distinct finite values and positive fitted variance are required. All-missing, one-observation and constant-observation fits return an error. Infinities are invalid, distinct from missing `NAN`. The C result's `tips` counts observed tips and `nodes` counts original nodes. This BM fit assumes zero drift, no continuous measurement error and one trait. For other Gaussian processes see below. The Gaussian and contrast calculations follow the Brownian comparative framework described by [Felsenstein (1985)](https://doi.org/10.1086/284325).
### Morley's Brownian rate convention
Morley and colleagues choose BM or OU by fitting tip data and then use [phytools `anc.ML`](https://github.com/liamrevell/phytools/blob/master/R/anc.ML.R) to reconstruct states and report a rate. For BM the compatibility estimator maximises the joint Gaussian density over latent internal states for its rate calculation. An edge in the fitted tree contributes a Gaussian density even if its child is an internal fitted state. The compatibility scale divides the profiled Brownian quadratic by the number of non-root vertices in the original tree. With missing tips, Obuina still profiles the observed data and includes original vertices in this joint-rate normalisation. Exact agreement with an external program requires the same tree and missing-tip convention. The default Obuina estimator divides by the number of observed tips in the marginal tip likelihood. This difference changes the rate even on the same tree with the same observed data.

Use the comparable **tip likelihood** to choose a process. Use the compatibility rate to reproduce the separate rate estimation step. It is stored as `sigma2`, while `likelihood_sigma2` retains the tip-likelihood rate. Ancestral variances in the compatibility result are conditional on the fitted mean and use the compatibility rate. They need not match phytools confidence intervals. The article calls its criterion AIC and the companion script compares AICc. Its network simulations test how methods that assume a tree behave under reticulation. The Obuina comparison fits models on a supplied tree. See [Morley et al.](https://arxiv.org/abs/2603.25986v1) and the [analysis script](https://github.com/lydMor/NetworksPhyloCompMethods/blob/023f6ced4e2dd79ad39640eb4fcfdd3e47424422/4-ACE_NETS.R#L38-L47).
### Gaussian evolution on a branch
Let a branch start at elapsed time $s$ from the root and have length $t$. Its conditional transition is
$$
X_{\mathrm{child}}=a X_{\mathrm{parent}}+b+\varepsilon,\qquad \varepsilon\sim\mathcal N(0,q).
$$
The independent innovations propagate over the tree. The marginal tip likelihood integrates latent internal states. A reconstruction conditions on the observed values and uses the fitted process and root convention. In the table, $\sigma_0^2$ is the diffusion variance per unit time at the root, $\theta$ is the optimum, $\alpha$ is the attraction strength and $\rho$ is the decay rate of diffusion. Both $\alpha$ and $\rho$ have units of inverse branch time.

| Model | $a$ | $b$ | Innovation variance $q$ |
|---|---|---|---|
| Brownian motion | $1$ | $0$ | $\sigma_0^2t$ |
| OU | $e^{-\alpha t}$ | $(1-a)\theta$ | $\sigma_0^2(1-e^{-2\alpha t})/(2\alpha)$ |
| Early burst | $1$ | $0$ | $\sigma_0^2e^{-\rho s}(1-e^{-\rho t})/\rho$ |
| Early High Disparity | $e^{-\alpha t}$ | $(1-a)\theta$ | $\sigma_0^2 e^{-\rho s}(e^{-\rho t}-e^{-2\alpha t})/(2\alpha-\rho)$ |

The continuous limit is used when a denominator is zero. In particular EHD at $\rho=2\alpha$ gives $q=\sigma_0^2 e^{-\rho s}t e^{-\rho t}$. EHD reduces to OU at $\rho=0$, to early burst at $\alpha=0$ and to BM when both are zero. Early burst here denotes a declining rate. Some software uses the signed coefficient $-\rho$ instead.

Homogeneous OU has a constant optimum and diffusion variance. With a deterministic root state, marginal variance starts at zero and approaches $\sigma_0^2/(2\alpha)$. A stationary random root instead contributes $\sigma_0^2/(2\alpha)$ at the root, attenuated by the paths to each tip. Root treatment therefore changes the covariance. The shared Gaussian API allows stationary roots where the root process has constant diffusion and positive attraction, as in OU and the starting regime of regime OU. With equal tip depths and a deterministic root, tip means identify one intercept combining the root state and optimum. Different tip depths can separate the two effects. See [Hansen (1997)](https://doi.org/10.1111/j.1558-5646.1997.tb01457.x), [Butler and King (2004)](https://doi.org/10.1086/426002) and [Ho and Ané (2014)](https://doi.org/10.1111/2041-210X.12285).

Early burst varies diffusion over elapsed time while retaining mean-zero increments. It can produce high early rates and a flattening marginal variance curve. See [Harmon et al. (2010)](https://doi.org/10.1111/j.1558-5646.2010.01025.x).
### Early High Disparity
EHD combines attraction to a constant optimum with declining diffusion. For a fixed root its marginal process variance at time $t$ is obtained by taking $s=0$ in its branch innovation formula. When $\alpha>0$ and $\rho>0$, the variance peaks at
$$
t_{\mathrm{peak}}=\frac{\log\left[\rho/(2\alpha)\right]}{\rho-2\alpha},
$$
with limit $1/\rho$ at $\rho=2\alpha$. This is time elapsed from the root. It may lie beyond the observed duration and describes the fitted process variance rather than a change point or the sample variance at a particular time slice.

On a strictly ultrametric tree with fixed root and common tip depth $T$, write $\delta=2\alpha-\rho$. The covariance between tips sharing ancestry to depth $u$ is proportional to $e^{-2\alpha T}(e^{\delta u}-1)/\delta$. The data can identify the covariance shape $\delta$ and one overall scale. They cannot separately identify both rates without additional information. If both rates are otherwise free, Obuina fits the identifiable shape, marks the result as non-identifiable, and reports representative rates with `peak_time` undefined. The corresponding ancestral trajectory is conditional on that representative. One way to supply such information is to set different, externally justified values for the root state and optimum. The mean then depends on attraction even when all tips have the same depth. Serially sampled tips can supply that information, although a particular dataset can still yield a weakly identified fit. See [Ely and Machado, pp. 7–8](https://doi.org/10.64898/2026.09.25.753454).
### Regimes and evolutionary shifts
With a known regime, apply the OU transition branch by branch. Regimes can change the optimum, diffusion variance or both. A change in the optimum affects the conditional mean. A change in diffusion affects uncertainty and covariance among descendants. The shared-process distinction is described by [Beaulieu et al. (2012)](https://doi.org/10.1111/j.1558-5646.2012.01619.x). For the automatic sparse search with a common attraction parameter and an ultrametric tree, see [ShiVa](method-shiva.md) and [Zhang, Ho and Kenney](https://doi.org/10.1093/sysbio/syag086).
### Phylogenetic independent contrasts
At a bifurcation, with descendant estimates $x_a,x_b$ and their accumulated variances $v_a,v_b$, PIC reports $(x_a-x_b)/\sqrt{v_a+v_b}$. The propagated estimate uses inverse-variance weights and propagated variance $v_av_b/(v_a+v_b)$; the incoming edge is then added. The output `variance` is $v_a+v_b$ before standardisation. The sign follows child order and can reverse after equivalent Newick reordering. Regression of contrasts conventionally uses the origin because the transformation removes an intercept.

Curupixa's contrast kernel works in linear time and space in the number of nodes, including analysis of the observed subtree. Missing tips are omitted and retained unary paths are contracted. Contrasts map back to original branching-node IDs. The original tree must be binary with positive lengths. The CLI exports contrasts for downstream analysis. See [Felsenstein (1985)](https://doi.org/10.1086/284325) and the [PIC documentation in ape](https://search.r-project.org/CRAN/refmans/ape/html/pic.html).
### Brownian and Pagel's lambda PGLS
PGLS fits $\mathbf y=X\boldsymbol\beta+\boldsymbol\varepsilon$, with $\boldsymbol\varepsilon\sim\mathcal N(0,\sigma^2C)$ and the same rooted covariance definition. An intercept is added automatically. A tip with missing (`NAN`) response or any selected predictor is omitted. $T$ here counts complete cases and $C$ is their submatrix relative to the original root. Tree-based whitening followed by reorthogonalised QR gives the coefficients. The reported variance is ML residual SSE/$T$; coefficient standard errors use SSE/$(T-p)$, where $p$ includes the intercept. Use the coefficient uncertainty conditional on the fitted covariance model. Optimising a covariance parameter adds a fitted parameter when counting parameters for a likelihood criterion.

The implementation avoids building the dense tip covariance. It whitens the response and design together using independent contrasts and retains the final Gaussian average at the root. For $N$ nodes, $T$ retained tips and $p$ design columns, each likelihood evaluation takes $O(Np+Tp^2)$ time and $O(Np+p^2)$ memory. Full-rank predictors, $T>p$, finite retained data and positive residual variance are required. Numerically exact zero-residual fits return an error; round-off can leave tiny positive residuals in almost exact fits. No single imputation is performed. The C result's `tips` counts used cases. Continuous measurement error and joint missing-predictor inference remain future work.

Pagel's $\lambda$ multiplies the off-diagonal terms of Brownian covariance and preserves the diagonal:
$$
C_{\lambda}=\lambda C + (1-\lambda)\operatorname{diag}(C),\qquad 0\leq\lambda\leq 1.
$$
Obuina accepts a fixed $\lambda$ or estimates it by profiling the Gaussian log likelihood, refitting the coefficients and residual scale for each candidate. For stable evaluation on the tree, it scales each edge variance by $\lambda$ and adds independent tip variance $(1-\lambda)t_i$ at a tip with depth $t_i$. This is a representation of the transformed covariance. $\lambda=1$ reproduces the Brownian fit. $\lambda=0$ gives independent residuals whose variances remain proportional to their tip depths. This is ordinary least squares up to a common scale for equal depths and weighted least squares for unequal depths. See [Pagel (1999)](https://doi.org/10.1038/44766), the [corPagel definition](https://search.r-project.org/CRAN/refmans/ape/html/corPagel.html) and [Dippel and Harris, pp. 21–22](https://doi.org/10.64898/2026.12.12.773582).
## Discrete traits
### Equal-rates discrete likelihood and ASR
For $K\geq2$ states and multiplier $r$, the generator has $Q_{ij}=r/(K-1)$ for $i\ne j$ and $Q_{ii}=-r$. This uses curupixa's unit expected exit-rate normalisation. For an edge of length $t$:
$$
P_{ij}(t)=\frac1K+\left(\mathbb1_{i=j}-\frac1K\right)\exp\left(-\frac{Krt}{K-1}\right).
$$
The root prior is uniform. The equal-rates generator is the unordered Mk form described by [Lewis (2001)](https://doi.org/10.1080/106351501753462876). Curupixa's reconstruction API computes log-space likelihoods and full all-tip marginal probabilities. Obuina wraps those owned results and supplies the equal-rates fitting policy. This is marginal reconstruction with plug-in parameters. Maximising each node's marginal independently can give a different scenario from maximising the joint probability of all ancestral states. [PastML](https://pastml.pasteur.fr/help) explains the distinction between marginal, joint and MPPA reconstructions; this version returns full marginals and their individual modes.

Unknown observations permit every state. Nonnegative lengths, zero-length transitions and polytomies are accepted. Contradictory observations linked only by zero-length paths have likelihood zero; conditioning then has undefined marginals and returns an error. A completely unknown trait has uniform marginals and does not identify a rate. All-zero edge lengths likewise cannot identify a rate.

Optional rate fitting evaluates a 65-point logarithmic grid and refines the best neighbouring interval with golden-section search. Bounds are $10^{-8}/\bar t$ and $100/\bar t$, where $\bar t$ is the arithmetic mean over all non-root edges, including zero edges. One prepared curupixa likelihood binding avoids repeated mapping/traversal setup during the search. Estimates on a boundary or likelihood plateaux require interpretation; a scalar grid/refinement does not guarantee discovery of every narrow global optimum. The fixed-rate API avoids the repeated evaluations. The reported probabilities exclude fitted-rate uncertainty. Natural-number labels do not impose an ordered CTMC; that generator remains deferred.
#### Uncertain discrete observations
`bt_discrete_asr_likelihoods` supplies finite nonnegative weights $w_i(s)=p(d_i\mid Z_i=s)$ in node-major `[node][state]` layout. Internal rows are ignored and each tip requires at least one positive weight. Pruning starts from that vector. One-hot vectors represent exact observations, all ones represent unknown data, and several positive entries can represent ambiguity or a specified noisy observation model. These are observation likelihoods rather than automatically calibrated classifier posteriors. Scaling a whole vector by a positive constant preserves marginals and rate estimates but changes the log-likelihood offset. The Python equivalent is `discrete_likelihoods`; the TSV interface currently exposes exact/unknown states only. See the [uncertainty guide](missing-data-and-uncertainty.md#6-discrete-observation-uncertainty-is-available-through-the-api).
### Ordered and unordered parsimony
Sankoff's dynamic programme (*Minimal mutation trees of sequences*, SIAM Journal on Applied Mathematics 28, 35–42, 1975) minimises the summed transition costs over all edges. Unordered transitions cost zero when equal and one otherwise. Ordered transitions cost $|i-j|$ using the declared state indices. An observed tip restricts its allowed state; an unknown tip allows every state. The implementation supports hard polytomies, unary nodes and a one-state alphabet.

Curupixa's reconstruction API supplies linear min-plus transforms, making both the unordered and ordered passes $O(NK)$ rather than using a dense $K\times K$ cost matrix. An upward pass marks every state occurring at a node in at least one global optimum. These sets may include choices that cannot all occur together. A separate traceback returns one globally coherent optimum, resolving ties by the lowest allowed index. Obuina maps these results to its public arrays. The state sets indicate possibilities without weighting optimal histories. Branch lengths, including absent lengths, do not enter the cost.

The [phangorn reconstruction documentation](https://klausvigo.github.io/phangorn/reference/ancestral.pml.html) discusses non-uniqueness of parsimony reconstructions. The [castor reference manual](https://cran.r-project.org/web/packages/castor/castor.pdf) describes a broader range of reconstruction and transition-cost models. Custom costs, ACCTRAN/DELTRAN and scenario counting are deferred here.
## Signal and compositional traits
See [Fritz and Purvis's D](method-signal.md) for comparison of binary trait clustering against simulated Brownian threshold and random-assignment references. For log-ratio coordinates, vector PIC and an analysis of prepared mutation counts, see [Compositional traits](tutorial-composition.md).
## Comparing Gaussian fits
Use the same tree, response definition, tip mask and comparable probability density for all candidates. The CLI uses the common complete-case subset when a comparison includes predictors. At the C interface, pass requests with identical retained responses and masks. The number of fitted parameters $k$ includes the residual scale and other estimated quantities. A fixed option does not add a fitted parameter. With $n$ observed tips and maximised log likelihood $\ell$:
$$
\mathrm{AIC}=2k-2\ell,\qquad
\mathrm{AICc}=\mathrm{AIC}+\frac{2k(k+1)}{n-k-1}.
$$
AICc requires $n>k+1$. A boundary or a weakly identified fit can make regular asymptotic interpretations unreliable. Lower AICc describes relative support among the supplied candidates. It does not test whether an evolutionary mechanism is true. The comparison tutorial applies these ideas to a dated tree and documents the conditions under which an observed difference is informative. See [Akaike (1974)](https://doi.org/10.1109/TAC.1974.1100705) and [Hurvich and Tsai (1989)](https://doi.org/10.1093/biomet/76.2.297).
<!-- SPDX-License-Identifier: MIT -->
