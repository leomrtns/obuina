# Detect shifts in the OU optimum and diffusion
Use `shiva` to distinguish a change in the expected trait from a change in the rate of random evolution. Both types of shift can occur on the same branch. The input is a rooted ultrametric tree with positive edge lengths and one continuous trait. Missing tip values may be marked `NAN`; the likelihood then uses the remaining tips on their original paths. The reconstructed regimes describe the fitted process on the supplied tree, so their locations depend on the topology, branch lengths and observations. [Zhang, Ho and Kenney (2026), equations 1–4](https://doi.org/10.1093/sysbio/syag086)
## Model
A trait $Y$ follows an Ornstein–Uhlenbeck process on each branch $b$. The attraction strength $\alpha$ is shared by the tree. The optimum $\theta_b$ and diffusion variance $\sigma_b^2$ may change at the start of a branch and persist in its descendants until the next shift of their respective type.
$$
dY = \alpha(\theta_b-Y)\,dt + \sigma_b\,dB_t.
$$
![Expected trait and marginal variance along a lineage after either an optimum shift or a diffusion-variance shift.](figures/ou-shifts.svg)

On an ultrametric tree of height $T$, a branch starting at depth $t_b$ that changes the optimum by $\Delta\theta_b$ changes every descendant tip mean by $\beta_b=(1-e^{-\alpha(T-t_b)})\Delta\theta_b$. We fit an intercept and these tip effects. We report the intercept as `root_mean` and use it as the baseline optimum, corresponding to the convention that the deterministic root and baseline optimum agree. Tip means at equal depths cannot identify those two values separately. A reported branch optimum adds the inherited shifts in $\theta$ to that baseline.

For fixed root, multiply stochastic deviations at depth $t$ by $e^{-\alpha(T-t)}$. In this scale, edge deviations are additive, tip values are unchanged, and edge $b$ of length $\ell_b$ contributes independent variance
$$
q_b = \sigma_b^2 e^{-2\alpha(T-t_b-\ell_b)}
      \frac{1-e^{-2\alpha\ell_b}}{2\alpha}.
$$
The covariance of two tips is the sum of these contributions along their shared path. Obuina prunes the resulting Gaussian likelihood on the tree. Each likelihood and derivative evaluation uses work and storage proportional to the number of nodes, without constructing a dense covariance matrix. The total fit also depends on the number of line-search trials, iterations and penalty candidates. [Zhang, Ho and Kenney (2026), equations 2–3 and algorithm 1](https://doi.org/10.1093/sysbio/syag086) · [Mitov et al. (2020), Gaussian likelihood pruning](https://doi.org/10.1016/j.tpb.2019.11.005)
## Fitting and model selection
Obuina jointly estimates the shifts by adding $\lambda_1\sum_b|\beta_b|+\lambda_2\sum_b|\Delta\sigma_b^2|$ to the negative log likelihood. Each block uses a soft threshold and a backtracking step. The baseline diffusion variance is optimised on a logarithmic scale. The inherited diffusion variance stays between $10^{-4}$ and $10^4$ times the homogeneous fit's diffusion variance. This bound limits near-zero variance solutions and also gives a diagnostic when the likelihood favours an extreme regime. Edges with no observed descendants receive no new shift of their own.

Supply a positive $\alpha$ in inverse units of branch length, or let Obuina select it once by profiling the homogeneous fixed-root model over $10^{-6}\le\alpha T\le32$. The same value is used then throughout shift fitting. Pass a finite non-negative penalty to fix either threshold. With an automatic penalty, Obuina tries a grid relative to the largest absolute score at the homogeneous fit. It refits the selected shifts without shrinkage and compares supports by BIC, counting the intercept, baseline diffusion variance, selected shifts and $\alpha$ when it was estimated. A short score-based search can add a shift of a missing type if its refit improves BIC. The returned penalties describe the sparse fit that seeded the selected support.

The original paper proposes cross-validation of the whitened mean regression inside a variance penalty grid. Obuina uses BIC across its native grid and refits, with explicit penalty selection available for controlled comparisons. This difference and different optimiser paths can change the selected branches. The implementation requires no R runtime. [Zhang, Ho and Kenney (2026), Model Selection](https://doi.org/10.1093/sysbio/syag086) · [Parikh and Boyd (2014), proximal algorithms](https://doi.org/10.1561/2400000003)
## Run and interpret
In the common C interface, initialise a `bt_request` with `BT_METHOD_SHIVA`, supply the node-indexed trait, and pass its context and request to `bt_run`. The typed result describes the fit and provides `optimum_shift`, `variance_shift`, `edge_optimum` and `edge_variance` arrays indexed by the child node of each edge. Entries at the root report the baseline regime, with zero incoming shifts. `BT_FIT_BOUNDARY` and `BT_FIT_LIMIT` flag a parameter near a bound or a search that stalled or exhausted its iteration budget. `BT_FIT_NONIDENTIFIABLE` flags particular support ambiguities encountered by the fitter, including redundant mean columns or interchangeable shifts near the root. It does not certify that an unflagged support is unique. [Public header](../include/obuina.h) · [Method catalogue](index.md)

For a command-line run, use the same tree and metadata conventions as the other continuous methods. Fixing $\alpha$ here leaves both penalties automatic.
```sh
obuina shiva --tree dated.nwk --data traits.tsv --trait body_size --alpha 0.65 --prefix shifts
```
Study changes in the fitted regimes alongside the penalty choice, likelihood and branch lengths. A large mean shift may stand in for accumulated changes across several branches. A short branch with few observations provides little information for separating an optimum change from a diffusion change. Simulate traits on the specific tree before interpreting a weak shift as evidence for a change in evolutionary mechanism. [Zhang, Ho and Kenney (2026), identifiability discussion](https://doi.org/10.1093/sysbio/syag086)

The regression tests compare the fitted likelihood with an independently calculated four-tip OU covariance and with a heterogeneous model on three simulated-pattern clades, where an optimum shift and a diffusion shift occur on different branches. They also verify marginalisation of an unobserved tip and rejection of an unequal-depth tree. [Numerical tests](../tests/test_shiva.c)
<!-- SPDX-License-Identifier: MIT -->
