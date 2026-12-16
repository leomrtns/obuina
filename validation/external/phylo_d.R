# SPDX-License-Identifier: GPL-3.0-or-later
# Independent caper oracle for Fritz and Purvis's binary phylogenetic D.

d_tol <- function(x) 5e-11 * max(1, abs(x))

d_from_means <- function(observed, random, brownian) {
  (observed - brownian) / (random - brownian)
}

d_null_check <- function(id, name, native, reference, observed, lower) {
  # Independent simulation draws have different means even when the kernels agree.
  mean_se <- sqrt(var(native) / length(native) + var(reference) / length(reference))
  mean_limit <- 6 * mean_se + d_tol(mean(reference))
  bt_metric(id, paste0(name, "_mean"), mean(native), mean(reference), mean_limit)

  # Compare pooled empirical CDFs. Group round-off ties before counting jumps.
  support <- sort(unique(c(native, reference)))
  groups <- cumsum(c(TRUE, diff(support) > d_tol(observed)))
  bins <- max(groups)
  native_cdf <- cumsum(tabulate(groups[match(native, support)], bins)) / length(native)
  ref_cdf <- cumsum(tabulate(groups[match(reference, support)], bins)) / length(reference)
  cdf_gap <- max(abs(native_cdf - ref_cdf))
  # Independent one-sample DKW bands, joint error budget 1e-6.
  cdf_limit <- sum(sqrt(log(4 / 1e-6) / (2 * c(length(native), length(reference)))))
  bt_metric(id, paste0(name, "_cdf_max_gap"), cdf_gap, 0, cdf_limit)

  # Compare a common strict tail outside the numerical tie band across tools.
  # Each implementation's actual strict-tail convention is checked separately.
  margin <- d_tol(observed)
  indicator <- if (lower) function(x) x < observed - margin else function(x) x > observed + margin
  native_tail <- indicator(native)
  ref_tail <- indicator(reference)
  pooled <- (sum(native_tail) + sum(ref_tail) + 1) / (length(native) + length(reference) + 2)
  tail_limit <- 6 * sqrt(pooled * (1 - pooled) * (1 / length(native) + 1 / length(reference))) +
    1 / length(native) + 1 / length(reference)
  bt_metric(id, paste0(name, "_stable_tail"), mean(native_tail), mean(ref_tail), tail_limit)

  data.frame(reference_name = name, native_mean = mean(native), reference_mean = mean(reference),
    mean_se = mean_se, mean_limit = mean_limit, cdf_gap = cdf_gap, cdf_limit = cdf_limit,
    stable_native_tail = mean(native_tail), stable_reference_tail = mean(ref_tail), tail_limit = tail_limit,
    native_ties = sum(abs(native - observed) <= margin), reference_ties = sum(abs(reference - observed) <= margin))
}

d_case <- function(id, dataset, source, tree, traits, r_seed, seed, simulations, published_score = NULL) {
  stopifnot(setequal(unique(traits$binary), c(0L, 1L)), !anyDuplicated(traits$taxon))
  data <- caper::comparative.data(tree, traits, taxon, vcv = TRUE, na.omit = FALSE)
  tree <- data$phy
  traits <- data.frame(taxon = tree$tip.label, state = data$data[tree$tip.label, "binary"])
  stopifnot(setequal(unique(traits$state), c(0L, 1L)), !anyNA(traits$state))
  directory <- bt_case(id, dataset, length(tree$tip.label), seed = seed, simulations = simulations,
    source = source, design = sprintf("independent caper R seed %d; exact score and two simulated nulls", r_seed))
  newick <- file.path(directory, "tree.nwk")
  observations <- file.path(directory, "traits.tsv")
  ape::write.tree(tree, file = newick, digits = 17)
  write.table(traits, observations, sep = "\t", row.names = FALSE, quote = FALSE)

  # Reopen the exact topology and states that the CLI will read, including
  # any numerical round-trip through Newick's decimal edge lengths.
  input <- read.delim(observations, colClasses = c("character", "integer"))
  names(input)[2L] <- "binary"
  data <- caper::comparative.data(ape::read.tree(newick), input, taxon, vcv = TRUE, na.omit = FALSE)
  set.seed(r_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  oracle <- caper::phylo.d(data, binvar = binary, permut = simulations)
  ref <- cbind(random = oracle$Permutations$random, brownian = oracle$Permutations$brownian)
  observed <- oracle$Parameters$Observed
  prefix <- bt_cli(directory, "signal-d", c("--tree", newick, "--data", observations, "--trait", "state",
    "--seed", as.character(seed), "--simulations", as.character(simulations), "--keep-samples"))
  native <- read.delim(paste0(prefix, ".simulations.tsv"))
  fit <- bt_summary(prefix)
  fields <- c("d", "observed_score", "mean_random", "mean_brownian", "random_p_score",
    "brownian_p_score", "simulations", "seed", "tips", "ones")
  values <- setNames(as.numeric(fit[fields]), fields)
  stopifnot(all(is.finite(values)), is.finite(oracle$DEstimate), nrow(ref) == simulations,
    nrow(native) == simulations, all(is.finite(ref)), all(is.finite(native$random_score)),
    all(is.finite(native$brownian_score)))
  write.table(ref, file.path(directory, "caper.simulations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  provenance <- data.frame(package = "caper", version = as.character(utils::packageVersion("caper")),
    seed = r_seed, simulations = simulations, d = oracle$DEstimate, observed = observed,
    mean_random = mean(ref[, "random"]), mean_brownian = mean(ref[, "brownian"]),
    random_p_score = oracle$Pval1, brownian_p_score = oracle$Pval0)
  write.table(provenance, file.path(directory, "caper.summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  bt_metric(id, "tips", values[["tips"]], length(tree$tip.label), 0)
  bt_metric(id, "ones", values[["ones"]], sum(traits$state), 0)
  bt_metric(id, "replicate_count", values[["simulations"]], simulations, 0)
  bt_metric(id, "seed", values[["seed"]], seed, 0)
  bt_metric(id, "observed_score", values[["observed_score"]], observed, d_tol(observed))
  if (!is.null(published_score))
    bt_metric(id, "caper_published_score", observed, published_score, d_tol(published_score))
  bt_metric(id, "random_reported_mean", values[["mean_random"]], mean(native$random_score),
    d_tol(mean(native$random_score)))
  bt_metric(id, "brownian_reported_mean", values[["mean_brownian"]], mean(native$brownian_score),
    d_tol(mean(native$brownian_score)))
  bt_metric(id, "random_p_score_strict", values[["random_p_score"]],
    mean(native$random_score < values[["observed_score"]]), 1e-14)
  bt_metric(id, "brownian_p_score_strict", values[["brownian_p_score"]],
    mean(native$brownian_score > values[["observed_score"]]), 1e-14)
  bt_metric(id, "caper_random_p_score_strict", oracle$Pval1, mean(ref[, "random"] < observed), 1e-14)
  bt_metric(id, "caper_brownian_p_score_strict", oracle$Pval0, mean(ref[, "brownian"] > observed), 1e-14)
  bt_metric(id, "d_from_reported_means", values[["d"]],
    d_from_means(values[["observed_score"]], values[["mean_random"]], values[["mean_brownian"]]), d_tol(values[["d"]]))
  bt_metric(id, "caper_d_from_means", oracle$DEstimate,
    d_from_means(observed, provenance$mean_random, provenance$mean_brownian), d_tol(oracle$DEstimate))

  random <- d_null_check(id, "random", native$random_score, ref[, "random"], observed, TRUE)
  brownian <- d_null_check(id, "brownian", native$brownian_score, ref[, "brownian"], observed, FALSE)
  write.table(rbind(random, brownian), file.path(directory, "monte-carlo.tsv"), sep = "\t",
    quote = FALSE, row.names = FALSE)

  # The four corners of the null-mean allowances bound D, provided the
  # denominator cannot change sign inside their rectangle.
  corners <- expand.grid(random = random$reference_mean + c(-1, 1) * random$mean_limit,
    brownian = brownian$reference_mean + c(-1, 1) * brownian$mean_limit)
  separation <- corners$random - corners$brownian
  separated <- all(separation > 0) || all(separation < 0)
  bt_metric(id, "reference_scale_separated", as.integer(separated), 1, 0)
  if (separated) {
    bounds <- range(d_from_means(observed, corners$random, corners$brownian))
    distance_outside <- max(bounds[1] - values[["d"]], values[["d"]] - bounds[2], 0)
    bt_metric(id, "d_cross_reference_envelope", distance_outside, 0,
      d_tol(max(abs(bounds))) + d_tol(observed) / min(abs(separation)))
    write.table(data.frame(native_d = values[["d"]], caper_d = oracle$DEstimate,
      compatible_lower = bounds[1], compatible_upper = bounds[2]),
      file.path(directory, "d-envelope.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}

validate_phylo_d <- function(profile) {
  # The patterns and expected observed scores also appear in caper's source.
  example <- paste0("((((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):1,",
    "(((I:1,J:1):1,(K:1,L:1):1):1,((M:1,N:1):1,(O:1,P:1):1):1):1);")
  tree <- ape::read.tree(text = example)
  patterns <- list(clumped = c(1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0),
    brownian = c(0,0,1,1,1,0,1,0,0,0,1,1,0,0,1,1),
    random = c(1,0,1,1,0,0,1,0,0,0,1,1,1,0,0,1),
    dispersed = c(1,0,1,0,1,0,1,0,1,0,1,0,1,0,1,0))
  release <- identical(profile, "release")
  published_scores <- c(1, 5, 6.5, 8)
  simulations <- if (release) 10000L else 2000L
  cases <- if (release) seq_along(patterns) else c(1L, 4L)
  for (i in cases) {
    name <- names(patterns)[i]
    d_case(paste0("d-fritz-purvis-", name), paste("Fritz and Purvis 16-tip example:", name),
      "Fritz and Purvis (2010), doi:10.1111/j.1523-1739.2010.01455.x; patterns in caper R/phylo.d.R",
      tree, data.frame(taxon = LETTERS[1:16], binary = patterns[[i]]), 390L + i, 7100L + i,
      simulations, published_score = published_scores[i])
  }

  if (release) {
    # Exercise unequal depths and low prevalence separately from BritishBirds.
    # Save this generated tree and its states, so reproduction need not rerun
    # ape's tree or Brownian generator.
    set.seed(8015L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    taxa <- sprintf("T%03d", seq_len(96L))
    stress <- ape::rtree(length(taxa), rooted = TRUE, tip.label = taxa, br = stats::rexp)
    latent <- ape::rTraitCont(stress, model = "BM", sigma = 1)
    positives <- names(sort(latent, decreasing = TRUE))[seq_len(9L)]
    data <- data.frame(taxon = taxa, binary = as.integer(taxa %in% positives))
    d_case("d-unequal-depth-skew", "Seeded 96-tip tree with nine positive states",
      "Synthetic; ape::rtree with exponential branch lengths and ape::rTraitCont; generation seed 8015",
      stress, data, 483L, 7481L, simulations)
  }

  env <- new.env(parent = emptyenv())
  utils::data("BritishBirds", package = "caper", envir = env)
  birds <- env$BritishBirds.data
  # The package tree also contains species without trait rows. Drop missing
  # Red_list values only so unrelated variables do not affect the tip mask.
  traits <- data.frame(taxon = as.character(birds$binomial), binary = as.integer(as.character(birds$Red_list)))
  traits <- traits[complete.cases(traits), , drop = FALSE]
  d_case("d-british-birds-red-list", "Thomas (2008) BritishBirds, Red_list",
    "caper bundled BritishBirds; Thomas (2008), Proc. R. Soc. B 275:2077–2083",
    env$BritishBirds.tree, traits, 493L, 7482L, simulations)
}
