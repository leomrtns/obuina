# SPDX-License-Identifier: GPL-3.0-or-later
# Compare the complete-data BM joint-density estimator used by Morley et al.
# Internal node IDs differ across Newick parsers. Match nodes by descendant tips.
anc_ml_clades <- function(parent, child, tip_label, nodes) {
  children <- split(child, parent)
  descendants <- function(node) {
    key <- as.character(node)
    if (key %in% names(tip_label)) return(tip_label[[key]])
    below <- children[[key]]
    if (!length(below)) stop("Ancestral node has no children: ", node)
    unlist(lapply(below, descendants), use.names = FALSE)
  }
  vapply(nodes, function(node) paste(sort(descendants(node), method = "radix"), collapse = "|"),
    character(1))
}

anc_ml_case <- function(id, dataset, tree, trait, source, design, seed = NA_integer_) {
  if (anyDuplicated(tree$tip.label) || anyDuplicated(names(trait)) ||
      !setequal(tree$tip.label, names(trait)) || any(!is.finite(trait)))
    stop("anc.ML fixtures require exactly one finite observation per tip")
  n <- length(tree$tip.label)
  directory <- bt_case(id, dataset, n, seed = seed, source = source, design = design)
  tree_file <- file.path(directory, "tree.nwk")
  trait_file <- file.path(directory, "trait.tsv")
  class(tree) <- "phylo"
  ape::write.tree(tree, file = tree_file, digits = 17)
  # Both implementations receive the same serialized topology and edge lengths.
  tree <- ape::read.tree(tree_file)
  trait <- trait[tree$tip.label]
  writeLines(c("taxon\tvalue", paste(names(trait), sprintf("%.17g", trait), sep = "\t")), trait_file)
  reference <- phytools::anc.ML(tree, trait, model = "BM", CI = TRUE)
  saveRDS(reference, file.path(directory, "reference.rds"))
  bt_metric(id, "anc.ML convergence code", reference$convergence, 0, 0)

  prefix <- bt_cli(directory, "morley-bm", c("--tree", tree_file, "--data", trait_file))
  summary <- bt_summary(prefix)
  native <- read.delim(paste0(prefix, ".nodes.tsv"), stringsAsFactors = FALSE)
  is_tip <- native$is_tip == 1
  r_nodes <- as.integer(names(reference$ace))
  if (anyNA(r_nodes) || anyDuplicated(r_nodes) || !setequal(r_nodes, seq.int(n + 1L, n + tree$Nnode)))
    stop("Unexpected ancestral node identifiers from phytools::anc.ML")
  r_clades <- anc_ml_clades(tree$edge[, 1], tree$edge[, 2], setNames(tree$tip.label, seq_len(n)), r_nodes)
  c_nodes <- native$node_id[!is_tip]
  c_clades <- anc_ml_clades(native$parent_id[!is.na(native$parent_id)], native$node_id[!is.na(native$parent_id)],
    setNames(native$label[is_tip], native$node_id[is_tip]), c_nodes)
  if (anyDuplicated(r_clades) || anyDuplicated(c_clades) || !setequal(r_clades, c_clades))
    stop("Cannot match the two sets of ancestral nodes by descendant tips")
  matched <- match(r_clades, c_clades)
  root <- !r_nodes %in% tree$edge[, 2]
  estimates <- data.frame(
    phytools_node = r_nodes, obuina_node = c_nodes[matched], root = root, descendant_tips = r_clades,
    reference_estimate = unname(reference$ace), obuina_estimate = native$estimate[!is_tip][matched],
    reference_CI_lower = reference$CI95[, 1], reference_CI_upper = reference$CI95[, 2]
  )
  estimates$absolute_error <- abs(estimates$obuina_estimate - estimates$reference_estimate)
  write.table(estimates, file.path(directory, "ancestral-estimates.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  sigma2 <- as.numeric(summary[["sigma2"]])
  non_root <- which(!is.na(native$parent_id))
  parent <- match(native$parent_id[non_root], native$node_id)
  # anc.ML's objective is the joint density with ancestral traits set to their
  # fitted values. Obuina reports a separately profiled marginal tip likelihood.
  joint_log_likelihood <- sum(dnorm(native$estimate[non_root], native$estimate[parent],
    sqrt(sigma2 * native$branch_length[non_root]), log = TRUE))
  write.table(data.frame(
    reference_joint_log_likelihood = reference$logLik, obuina_joint_log_likelihood = joint_log_likelihood,
    obuina_marginal_tip_log_likelihood = as.numeric(summary[["log_likelihood"]]),
    reference_joint_sigma2 = as.numeric(reference$sig2), obuina_joint_sigma2 = sigma2,
    obuina_marginal_tip_sigma2 = as.numeric(summary[["likelihood_sigma2"]])
  ), file.path(directory, "objective-values.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  bt_metric(id, "joint ML diffusion variance", sigma2, as.numeric(reference$sig2), 1e-6)
  bt_metric(id, "root state", estimates$obuina_estimate[root], estimates$reference_estimate[root], 1e-6)
  bt_metric(id, "maximum absolute error across ancestral states", max(estimates$absolute_error), 0, 1e-6)
  bt_metric(id, "reconstructed joint log likelihood", joint_log_likelihood, reference$logLik, 1e-6)
  bt_metric(id, "marginal variance implied by joint residual sum of squares",
    as.numeric(summary[["likelihood_sigma2"]]), as.numeric(reference$sig2) * length(non_root) / n, 2e-6)
}

anc_ml_simulate <- function(n, seed, balanced) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  if (balanced) {
    tree <- ape::stree(n, type = "balanced")
    tree$edge.length <- runif(nrow(tree$edge), .2, 1.5)
  } else {
    tree <- ape::rtree(n, rooted = TRUE)
    tree$edge.length <- exp(runif(nrow(tree$edge), -2, 1.5))
  }
  tree <- ape::reorder.phylo(tree, "cladewise")
  states <- rep(NA_real_, n + tree$Nnode)
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  states[root] <- 0.8
  change <- rnorm(nrow(tree$edge), sd = sqrt(.65 * tree$edge.length))
  for (i in seq_len(nrow(tree$edge))) {
    parent <- tree$edge[i, 1]
    child <- tree$edge[i, 2]
    states[child] <- states[parent] + change[i]
  }
  list(tree = tree, trait = setNames(states[seq_len(n)], tree$tip.label))
}

validate_anc_ml <- function(profile) {
  synthetic_tree <- ape::read.tree(text = "(((A:1,B:3):1,C:2):2,((D:3,E:1):2,F:1):1);")
  synthetic_trait <- c(A = 1.3, B = 2.8, C = 0.5, D = 3.9, E = 2.75, F = 0.25)
  anc_ml_case("anc-ml-synthetic", "Unequal-depth six-tip tree", synthetic_tree, synthetic_trait,
    "Fixed Newick tree and exact measurements defined in anc_ml.R.",
    "Complete univariate traits on a rooted bifurcating tree, with six tips at unequal depths.")

  data <- new.env(parent = emptyenv())
  utils::data(list = c("sunfish.tree", "sunfish.data"), package = "phytools", envir = data)
  sunfish <- setNames(data$sunfish.data[["gape.width"]], rownames(data$sunfish.data))
  anc_ml_case("anc-ml-sunfish", "Centrarchidae gape width", data$sunfish.tree, sunfish,
    paste("Revell & Collar (2009), Evolution 63(4):1090–1100.",
      "Data: phytools 2.4-4 (CRAN source at 3c420d75f5d2f72aec19d9028233f0475e44f93b),",
      "sunfish.tree and the gape.width column of sunfish.data."),
    "All 28 matched taxa, using the packaged gape width values and branch lengths as supplied.")

  if (profile == "release") {
    seed <- 1985308L
    synthetic <- anc_ml_simulate(32L, seed, balanced = TRUE)
    anc_ml_case("anc-ml-balanced-32", "Balanced 32-tip Brownian simulation", synthetic$tree, synthetic$trait,
      "Obuina oracle fixture. Topology from ape::stree, independent Gaussian changes along edges.",
      "Balanced bifurcating topology with uniformly sampled edge lengths and unequal observation depths.",
      seed = seed)

    seed <- 20260925L
    synthetic <- anc_ml_simulate(64L, seed, balanced = FALSE)
    anc_ml_case("anc-ml-irregular-64", "Irregular 64-tip Brownian simulation", synthetic$tree, synthetic$trait,
      "Obuina oracle fixture. Topology from ape::rtree, independent Gaussian changes along edges.",
      "Random bifurcating topology with log-uniform edge lengths and unequal observation depths.",
      seed = seed)
  }
}
