---
tags: [phylogenetics, ASR, PCM, obuina, tutorial]
aliases: [Obuina tutorial]
---
# ASR and PCM with Obuina
[Method catalogue and tutorials](index.md) · [Trees, traits and outputs](inputs.md)
## 1. ASR and PCM ask related questions
**Ancestral state reconstruction** estimates unobserved states at ancestral nodes from observed tip traits, a tree and an evolutionary model. A result can include conditional means and variances for numerical values, marginal probabilities for categorical states, or sets of states that occur across minimum-cost parsimony reconstructions.

**Phylogenetic comparative methods** use the tree to account for dependence when studying trait evolution or the association between traits. Estimating an evolutionary rate, comparing processes and fitting a regression with phylogenetic covariance are examples. Estimation of ancestral states is one comparative task among these.

For a probabilistic model with evolutionary parameters $\boldsymbol\eta$, observed tip data $\mathbf y$ and unobserved ancestral states $\mathbf z$, the likelihood is
$$
L(\boldsymbol\eta;\mathbf y,\mathcal T)
=\int p(\mathbf y,\mathbf z\mid\boldsymbol\eta,\mathcal T)\,d\mathbf z.
$$
Replace the integral by a sum for discrete ancestral states. A specified root state can instead be a fitted parameter. After fitting the process, probabilistic ASR evaluates a conditional distribution such as $p(z_v\mid\mathbf y,\widehat{\boldsymbol\eta},\mathcal T)$. A concentrated distribution describes how tightly the model and tip values constrain that state. [Comparing fitted models](tutorial-model-comparison.md) addresses a separate question about the relative support for evolutionary processes.

```mermaid
flowchart TD
  A[Tree and observed tip traits] --> B[Specify evolutionary process and root treatment]
  B --> C[Calculate tip likelihood]
  C --> D[Estimate evolutionary parameters]
  D --> E[ASR: conditional ancestral states]
  B --> F[PCM: specify predictors and residual covariance]
  F --> G[Estimate regression coefficients]
```

Parsimony instead minimises specified transition costs. The set of states across its tied optima gives possible assignments without a probability for each one.
## 2. Define the trait before choosing the method
A real measurement supplies differences on a numerical scale. A category describes a state, and coding it with an integer need not impose an order. In ordered parsimony the positions in the declared alphabet set the costs. For example, Python's `[0, 2, 5]` gives three levels at unit spacing. Use the full alphabet `[0, 1, 2, 3, 4, 5]` if the numerical gaps are to count as several steps. The [discrete tutorial](tutorial-discrete.md#5-coding-missing-ordered-and-unobserved-states) shows how coding affects the calculation.

Brownian evolution can generate any real value. For positive measurements, a log transformation may be appropriate when proportional changes are plausible. Exponentiating a conditional mean on the log scale gives a conditional median on the original scale. If the log-state distribution is Gaussian with mean $m$ and variance $v$, the corresponding original-scale mean is $\exp(m+v/2)$.
## 3. Define the tree and its units
Let $t_i$ be the summed root-to-tip length of tip $i$ and $s_{ij}$ the depth of the most recent common ancestor of $i$ and $j$. The path between those tips has length $d_{ij}=t_i+t_j-2s_{ij}$. Shared depth matters for covariance, and unequal tip depths change how much independent Brownian variation each tip has accumulated. A stationary discrete CTMC can have equal marginal state frequencies at tips of different depths, with dependence that still varies by path.

Branch lengths need units consistent with the model. Time gives diffusion variance or state changes per unit time. Substitution lengths can serve as an evolutionary exposure scale if the trait process is plausibly proportional to that scale. Rescaling every branch by $c$ rescales the fitted Brownian variance rate to $\hat\sigma^2/c$ and the fitted discrete rate to $\hat r/c$. Absolute rates therefore depend on the declared branch units.

In an equal-rates CTMC with stationary uniform frequencies, moving an artificial root preserves the tip likelihood if it preserves the weighted paths. The model's ancestral interpretations still concern the nodes of a chosen rooted tree. See [tree preparation](inputs.md#trees-rooting-and-branch-lengths) for midpoint rooting and terminal extension, and the [catalogue](index.md#method-catalogue) for restrictions such as ultrametricity or bifurcation.
## 4. Set up the worked examples
Run the examples from the Obuina project root after [building the CLI](../readme.md#build-and-test). Create an output directory and inspect the supplied tree.

```sh
mkdir -p local/tutorial
build/obuina inspect --tree examples/tree.nwk --prefix local/tutorial/inspection
```

The [tree](../examples/tree.nwk) has four tips with depths $2$, $3$, $2.3$ and $2.9$. The inspection summary reports that it is not ultrametric. The [trait table](../examples/traits.tsv) gives their numerical measurements, predictor, unordered class and ordered state. The [output guide](inputs.md#read-cli-outputs) explains the file and node conventions.
<!-- SPDX-License-Identifier: MIT -->
