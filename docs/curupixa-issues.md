# How Obuina uses Curupixa
Use the [build instructions](../readme.md#build-and-test) to follow Curupixa’s `main` branch or supply a local checkout. The [validation report](../validation/README.md) records the two commits tested together. The following distinctions help developers decide where a change belongs.
## Trees
Curupixa stores the tree, validates its structure and provides [tree operations](https://github.com/leomrtns/curupixa/blob/main/docs/tree-extensions.md). Obuina uses `crpx_tree_validate_policy` to require unique tip names and complete, non-negative branch lengths for tree inspection. Parsimony ignores branch lengths.

Obuina retains its own midpoint search and reconstruction. It contracts unlabelled vertices of degree two and removes unary root stems. Curupixa’s `crpx_tree_reroot_edge` preserves these vertices, so substituting it would change the tree returned to callers. Midpoint rooting can change node IDs. Remap traits by tip label afterwards.

Obuina uses `crpx_tree_builder` to append children in constant amortised time even at a broad polytomy. The midpoint traversal and reconstruction take linear time in the number of nodes. Checking tip names also requires sorting the labels. The 4,096-tip star test checks distances, depths, labels and preservation of the input tree.
## Trait calculations
Curupixa supplies [Brownian reconstruction and independent contrasts](https://github.com/leomrtns/curupixa/blob/main/docs/continuous-traits.md) for complete observations. For missing continuous observations Obuina constructs the observed subtree and maps estimates back to the original node IDs. Obuina also handles the trait tables, model selection and PGLS.

Curupixa supplies [discrete reconstruction](https://github.com/leomrtns/curupixa/blob/main/docs/reconstruction.md), including marginal state probabilities and the sets of globally admissible parsimony states. For the equal-rates model Obuina prepares a likelihood binding once, searches over rates and reconstructs ancestral states at the selected rate. The binding owns a snapshot. Later edits to the original tree do not change that snapshot.
<!-- SPDX-License-Identifier: MIT -->
## Association and reusable statistics
Obuina uses Curupixa's contrasting-pair dynamic programme, coherent parsimony reconstruction, binary-pair CTMC, marginal/joint likelihood reconstruction, logistic regression solver and explicit RNG streams. Obuina defines the score conventions, fitted-model searches, null recipes and common resampling callbacks. Pareto tail fitting and centred normal-mixture shrinkage were added to Curupixa's `empirical_statistics.h` in the portable `core`; they have no tree or external-runtime dependency and can be reused by Itauba independently. See the [association reference](association.md) for equations, ownership contracts and compatibility limits.
