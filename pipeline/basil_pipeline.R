# =============================================================================
# BASIL network pipeline for (multi-)omics data
#
#   source("pipeline/basil_pipeline.R")
#   res <- run_basil_pipeline(data = list(...), types = c(...), out_dir = "results")
#
# Steps (each is also a stand-alone function):
#   1. prep_modality()     per-assay cleaning / transformation
#   2. basil_prepare()     match samples, (optionally) adjust covariates, z-score
#   3. basil_membership()  build the feature-set matrix C that BASIL needs
#   4. basil_fit()         choose k, fit BASIL, draw posterior samples
#   5. basil_edges()       per-edge posterior mean, credible interval, probabilities
#   6. plot_*()            forest plot of edges, network, heatmap
#
# Requires: BASIL, matrixStats, ggplot2, igraph, ggraph (the last three are
# BASIL dependencies already).
# =============================================================================

.need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is required. Install it first.", call. = FALSE)
}
.msg <- function(verbose, ...) if (verbose) message(...)

# Feature-set annotation, shared by the heatmaps and the network plot.
# Returns the sets shown, and "tracks": factors over `rows`, one per track,
# with their colours. Sets that share no feature go on the same track.
.set_tracks <- function(C, rows, show_sets = NULL, max_sets = 8, merge_sets = TRUE,
                        user_colors = NULL) {
  extra <- attr(C, "display_sets")         # sets left out of the model as duplicates
  C <- C[rows, !grepl("^assay:", colnames(C)), drop = FALSE]
  if (!is.null(extra)) C <- cbind(C, extra[rows, , drop = FALSE])
  if (is.null(show_sets)) {
    cs <- colSums(C); o <- order(-cs)
    show_sets <- utils::head(colnames(C)[o][cs[o] > 0], max_sets)
    show_sets <- colnames(C)[colnames(C) %in% show_sets]     # in the order of `sets`
  }
  bad <- setdiff(show_sets, colnames(C))
  if (length(bad)) stop("Unknown or unused feature set(s): ", paste(bad, collapse = ", "))
  pal <- stats::setNames(grDevices::hcl.colors(max(length(show_sets), 3), "Dark 3")[seq_along(show_sets)],
                         show_sets)
  for (s in intersect(names(user_colors), show_sets)) pal[s] <- user_colors[[s]][1]
  groups <- list()
  for (s in show_sets) {
    g <- 0
    if (merge_sets) for (j in seq_along(groups))
      if (!any(C[, s] > 0 & rowSums(C[, groups[[j]], drop = FALSE]) > 0)) { g <- j; break }
    if (g) groups[[g]] <- c(groups[[g]], s) else groups[[length(groups) + 1]] <- s
  }
  multi <- which(lengths(groups) > 1)
  tracks <- list(); colors <- list()
  for (g in seq_along(groups)) {
    ss <- groups[[g]]
    if (length(ss) == 1) {
      nm <- ss
      tracks[[nm]] <- factor(ifelse(C[, ss] > 0, "member", NA), levels = "member")
      colors[[nm]] <- c(member = unname(pal[ss]))
    } else {
      nm <- if (length(multi) == 1) "set" else paste("set", match(g, multi))
      v <- rep(NA_character_, nrow(C))
      for (s in ss) v[C[, s] > 0] <- s
      tracks[[nm]] <- factor(v, levels = ss)
      colors[[nm]] <- pal[ss]
    }
  }
  list(show_sets = show_sets, tracks = tracks, colors = colors, groups = groups, pal = pal)
}

# One colour per assay, in the order the assays were given: shared by the
# heatmaps and the network plots. `override` = named vector of user colours.
.assay_colors <- function(assays, override = NULL) {
  assays <- unique(assays)
  col <- stats::setNames(grDevices::hcl.colors(max(length(assays), 3), "Dark 2")[seq_along(assays)],
                         assays)
  if (!is.null(override)) {
    miss <- setdiff(assays, names(override))
    if (length(miss)) stop("No colour given for assay = ", paste(miss, collapse = ", "))
    col[] <- override[assays]
  }
  col
}

# -----------------------------------------------------------------------------
# 1. Per-assay preparation
# -----------------------------------------------------------------------------

#' Clean and transform one assay
#'
#' @param x samples x features numeric matrix / data.frame, rownames = sample IDs.
#' @param type
#'   "concentration" targeted metabolomics (bile acids, SCFAs). Zeros, values
#'                   below `lod` and (if `na_is_censored`) NAs are treated as
#'                   left-censored and replaced by half the smallest observed
#'                   value of that feature (or lod/2), then log2.
#'   "npx"           Olink NPX. Already log2; no transformation. Sporadic NAs
#'                   are median-imputed.
#'   "counts"        raw sequencing counts. Low-count filter, then log2-CPM.
#'   "normalized"    already normalised but still on the linear scale
#'                   (normalised counts, CPM/TPM, ...): log2(x + 1) only.
#'   "microbiome"    taxon (or gene-family) abundances from sequencing, as
#'                   raw counts or relative abundances; one taxonomic level.
#'                   Taxa with more than `max_censored` zeros are pooled into
#'                   an "Other" bin, zeros are replaced (counts: 0.5; relative
#'                   abundance: half the sample's smallest non-zero value),
#'                   then centred log-ratio (CLR) over kept taxa + "Other".
#'   "none"          already normalised and on a log-like scale.
#' @param lod optional limit of detection: one number or a named vector by feature.
#' @param max_censored drop features with more than this fraction censored /
#'   below LOD / missing (default 0.5).
#' @param na_is_censored for "concentration": are NAs "below LOQ" (TRUE) or
#'   "not measured" (FALSE -> median-imputed on the log scale)?
#' @param min_count,min_prop for "counts": keep features with at least
#'   `min_count` reads in at least `min_prop` of samples.
#' @param n_hvg keep only the `n_hvg` most variable features (highly variable
#'   genes). NULL = 2000 for "counts" and "normalized", no limit for the other
#'   types. Applied after the other filters, on the log scale. Features are
#'   ranked by their variance relative to the mean-variance trend (a loess fit
#'   of log variance on mean expression), so that genes are not picked merely
#'   because low expression makes them noisy. Use Inf to keep every feature.
#' @return list(x = cleaned matrix, log = per-feature record of what was done)
prep_modality <- function(x, type = c("concentration", "npx", "counts", "normalized",
                                     "microbiome", "none"),
                          lod = NULL, max_censored = 0.5, na_is_censored = TRUE,
                          min_count = 10, min_prop = 0.2, n_hvg = NULL) {
  type <- match.arg(type)
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("Assay matrix must be numeric (samples x features).")
  if (is.null(rownames(x)) || is.null(colnames(x)))
    stop("Assay matrix needs rownames (sample IDs) and colnames (feature names).")
  if (anyDuplicated(rownames(x))) stop("Duplicated sample IDs.")
  if (anyDuplicated(colnames(x)))
    stop("Duplicated feature names: ",
         paste(head(unique(colnames(x)[duplicated(colnames(x))])), collapse = ", "))
  p0 <- ncol(x)
  lod_vec <- rep(NA_real_, p0); names(lod_vec) <- colnames(x)
  if (!is.null(lod)) {
    if (length(lod) == 1 && is.null(names(lod))) lod_vec[] <- lod
    else lod_vec[intersect(names(lod), colnames(x))] <-
        lod[intersect(names(lod), colnames(x))]
  }
  below <- sweep(x, 2, lod_vec, "<"); below[is.na(below)] <- FALSE
  log <- data.frame(feature = colnames(x), frac_missing = colMeans(is.na(x)),
                    frac_censored = 0, kept = TRUE, reason = "",
                    stringsAsFactors = FALSE)

  if (type == "concentration") {
    if (any(x < 0, na.rm = TRUE))
      stop("Negative values in a 'concentration' assay. Is it already log-transformed? Use type = 'none'.")
    cens <- below | (!is.na(x) & x <= 0)
    if (na_is_censored) cens <- cens | is.na(x)
    log$frac_censored <- colMeans(cens)
    for (j in seq_len(p0)) {
      obs <- x[!cens[, j] & !is.na(x[, j]), j]
      fill <- if (!is.na(lod_vec[j])) lod_vec[j] / 2
              else if (length(obs)) min(obs) / 2 else NA_real_
      x[cens[, j], j] <- fill
    }
    x <- log2(x)
  } else if (type == "npx") {
    log$frac_censored <- colMeans(below)   # below LOD: counted, values kept
  } else if (type == "counts") {
    if (anyNA(x)) stop("Count matrix contains NA.")
    if (any(x < 0)) stop("Negative values in a count matrix.")
    lib <- rowSums(x)
    if (any(lib == 0)) stop("Samples with zero total counts: ",
                            paste(rownames(x)[lib == 0], collapse = ", "))
    low <- colMeans(x >= min_count) < min_prop
    log$kept[low] <- FALSE; log$reason[low] <- "low counts"
    x <- log2((x + 0.5) / (lib + 1) * 1e6)
  } else if (type == "normalized") {
    if (any(x < 0, na.rm = TRUE))
      stop("Negative values in a 'normalized' assay: it looks log-transformed already. Use type = 'none'.")
    x <- log2(x + 1)
  } else if (type == "microbiome") {
    if (anyNA(x)) stop("Microbiome table contains NA; undetected taxa should be 0.")
    if (any(x < 0))
      stop("Negative values in a 'microbiome' assay: it looks transformed already (CLR / log). Use type = 'none'.")
    if (any(rowSums(x) == 0)) stop("Samples with zero total abundance: ",
                                   paste(rownames(x)[rowSums(x) == 0], collapse = ", "))
    log$frac_censored <- colMeans(x == 0)
    rare <- log$frac_censored > max_censored
    comp <- x[, !rare, drop = FALSE]
    if (ncol(comp) < 3) stop("Fewer than 3 taxa pass the prevalence filter; raise max_censored.")
    other <- rowSums(x[, rare, drop = FALSE])
    if (any(other > 0)) comp <- cbind(comp, .other = other)
    is_count <- all(x == round(x))
    for (i in seq_len(nrow(comp))) {
      z <- comp[i, ] == 0
      if (any(z)) comp[i, z] <- if (is_count) 0.5 else min(comp[i, !z]) / 2
    }
    lc <- log2(comp)
    x[, !rare] <- (lc - rowMeans(lc))[, seq_len(sum(!rare)), drop = FALSE]
    x[, rare] <- NA_real_                      # dropped below
  }

  drop <- log$kept & pmax(log$frac_censored, log$frac_missing *
                            !(type == "concentration" && na_is_censored)) > max_censored
  log$kept[drop] <- FALSE; log$reason[drop] <- "too many censored/missing"

  # remaining NAs: median on the (log) analysis scale
  for (j in which(log$kept & colSums(is.na(x)) > 0))
    x[is.na(x[, j]), j] <- stats::median(x[, j], na.rm = TRUE)

  v <- apply(x, 2, stats::var)
  flat <- log$kept & (is.na(v) | v < 1e-12)
  log$kept[flat] <- FALSE; log$reason[flat] <- "no variance"

  # highly variable features: variance relative to the mean-variance trend
  if (is.null(n_hvg)) n_hvg <- if (type %in% c("counts", "normalized")) 2000 else Inf
  if (length(n_hvg) != 1 || is.na(n_hvg) || n_hvg < 1) stop("`n_hvg` must be a positive number.")
  ok <- which(log$kept)
  if (length(ok) > n_hvg) {
    m <- colMeans(x[, ok, drop = FALSE]); lv <- log(v[ok])
    trend <- tryCatch(stats::fitted(stats::loess(lv ~ m, span = 0.3, degree = 1)),
                      error = function(e) rep(stats::median(lv), length(lv)))
    out <- ok[rank(trend - lv, ties.method = "first") > n_hvg]
    log$kept[out] <- FALSE; log$reason[out] <- "not among the most variable"
  }

  list(x = x[, log$kept, drop = FALSE], log = log)
}

#' Reshape an Olink long-format NPX table to samples x assays
#'
#' @param npx data.frame with columns SampleID, NPX and an assay identifier.
#' @param id column used as feature name. "Assay" is readable, but the same
#'   protein can sit on several panels (e.g. IL6, TNF, CXCL8 in Explore); those
#'   become "Assay|Panel". Use id = "OlinkID" to keep everything distinct.
#' @param drop_qc_warning drop rows whose QC_Warning is not "PASS".
olink_long_to_wide <- function(npx, id = "Assay", drop_qc_warning = TRUE) {
  npx <- as.data.frame(npx)
  stopifnot(all(c("SampleID", "NPX", id) %in% names(npx)))
  if (drop_qc_warning && "QC_Warning" %in% names(npx))
    npx <- npx[toupper(npx$QC_Warning) == "PASS", , drop = FALSE]
  feat <- as.character(npx[[id]])
  if ("Panel" %in% names(npx)) {
    multi <- tapply(as.character(npx$Panel), feat, function(z) length(unique(z)) > 1)
    is_multi <- feat %in% names(multi)[multi]
    feat[is_multi] <- paste(feat[is_multi], npx$Panel[is_multi], sep = "|")
  }
  w <- tapply(npx$NPX, list(as.character(npx$SampleID), feat), mean, na.rm = TRUE)
  w[is.nan(w)] <- NA
  as.matrix(w)
}

# -----------------------------------------------------------------------------
# 2. Combine assays into the BASIL input matrix
# -----------------------------------------------------------------------------

.inverse_normal <- function(v) stats::qnorm((rank(v) - 0.5) / length(v))

#' Prepare the samples x features matrix Y
#'
#' @param data named list of assays (samples x features, rownames = sample IDs).
#'   One assay is fine. Only samples present in every assay are used.
#' @param types named or positional character vector, one of prep_modality()'s
#'   types per assay.
#' @param prep_args optional named list of extra prep_modality() arguments per
#'   assay, e.g. list(bile_acids = list(lod = 0.01)).
#' @param covariates optional data.frame (rownames = sample IDs) of nuisance
#'   variables (batch, age, sex, ...) regressed out of every feature.
#' @param inverse_normal rank-based inverse normal transform per feature
#'   (robust to outliers / skew; correlations become Spearman-like).
#' @return list(Y, features, prep_log, samples)
basil_prepare <- function(data, types, prep_args = list(), covariates = NULL,
                          inverse_normal = FALSE, verbose = TRUE) {
  if (!is.list(data) || is.data.frame(data) || is.null(names(data)) || any(names(data) == ""))
    stop("`data` must be a *named* list of assays, e.g. list(olink = npx_matrix).")
  if (is.null(names(types))) {
    if (length(types) != length(data)) stop("`types` needs one entry per assay.")
    names(types) <- names(data)
  }
  if (!all(names(data) %in% names(types))) stop("`types` is missing some assays.")

  ids <- Reduce(intersect, lapply(data, rownames))
  if (!is.null(covariates)) {
    covariates <- as.data.frame(covariates)
    ok <- rownames(covariates)[stats::complete.cases(covariates)]
    ids <- intersect(ids, ok)
  }
  if (length(ids) < 10)
    stop("Only ", length(ids), " samples shared across assays",
         if (!is.null(covariates)) " and covariates", ". Check that rownames are sample IDs.")
  .msg(verbose, "Samples shared by all assays: ", length(ids))

  mats <- list(); logs <- list()
  for (m in names(data)) {
    args <- c(list(x = as.matrix(data[[m]])[ids, , drop = FALSE], type = types[[m]]),
              prep_args[[m]])
    pm <- do.call(prep_modality, args)
    pm$log$modality <- m
    logs[[m]] <- pm$log
    mats[[m]] <- pm$x
    .msg(verbose, sprintf("  %-12s (%s): kept %d of %d features", m, types[[m]],
                          ncol(pm$x), nrow(pm$log)))
  }
  features <- do.call(rbind, lapply(names(mats), function(m)
    data.frame(feature = colnames(mats[[m]]), name = colnames(mats[[m]]),
               modality = m, stringsAsFactors = FALSE)))
  dup <- features$feature %in% features$feature[duplicated(features$feature)]
  features$feature[dup] <- paste(features$modality[dup], features$name[dup], sep = ":")
  Y <- do.call(cbind, mats); colnames(Y) <- features$feature

  if (!is.null(covariates)) {
    X <- stats::model.matrix(~ ., data = covariates[ids, , drop = FALSE])
    Y <- stats::lm.fit(X, Y)$residuals
    dimnames(Y) <- list(ids, features$feature)
    .msg(verbose, "Regressed out: ", paste(names(covariates), collapse = ", "))
  }
  if (inverse_normal) Y <- apply(Y, 2, .inverse_normal)
  Y <- scale(Y)
  attr(Y, "scaled:center") <- attr(Y, "scaled:scale") <- NULL
  rownames(Y) <- ids
  if (anyNA(Y)) stop("NA after scaling (constant feature after covariate adjustment?).")
  rownames(features) <- NULL
  list(Y = Y, features = features, prep_log = do.call(rbind, logs), samples = ids)
}

# -----------------------------------------------------------------------------
# 3. Feature-set matrix C
# -----------------------------------------------------------------------------

#' Build BASIL's feature x set membership matrix
#'
#' BASIL shrinks loadings differently inside / outside the column space of C,
#' so C is where prior biology goes (bile-acid classes, protein pathways, gene
#' sets, ...). With `sets = NULL` only assay indicators (or a single all-ones
#' column) are used and BASIL behaves like a plain Bayesian factor model.
#'
#' @param features `features` data.frame from basil_prepare().
#' @param sets named list of character vectors. Members are matched against
#'   `features$feature` and `features$name`. A set may span assays.
#' @param add_modality add one indicator column per assay.
#' @param min_size drop sets with fewer matched members.
#' @return the membership matrix C. A set whose members are exactly those of an
#'   assay (or of another set) adds nothing to the model and is left out of C;
#'   it is kept in attr(C, "display_sets") so the heatmap can still show it.
basil_membership <- function(features, sets = NULL, add_modality = TRUE,
                             min_size = 2, verbose = TRUE) {
  p <- nrow(features)
  cols <- list()
  if (add_modality || is.null(sets))
    for (m in unique(features$modality))
      cols[[paste0("assay:", m)]] <- as.numeric(features$modality == m)
  if (!is.null(sets)) {
    if (!is.list(sets) || is.null(names(sets))) stop("`sets` must be a named list.")
    n_drop <- 0
    for (s in names(sets)) {
      v <- as.numeric(features$feature %in% sets[[s]] | features$name %in% sets[[s]])
      if (sum(v) >= min_size && sum(v) < p) cols[[s]] <- v else n_drop <- n_drop + 1
    }
    .msg(verbose, "Feature sets used: ", length(sets) - n_drop, " of ", length(sets),
         " (", n_drop, " dropped: fewer than ", min_size, " matched members)")
  }
  C <- do.call(cbind, cols)
  rownames(C) <- features$feature
  dup <- duplicated(t(C))                 # assay columns come first, so these are sets
  extra <- C[, dup, drop = FALSE]
  if (any(dup))
    .msg(verbose, "Set(s) identical to an assay or to another set: ",
         paste(colnames(C)[dup], collapse = ", "),
         " (left out of the model, still shown in the heatmap)")
  C <- C[, !dup, drop = FALSE]
  q <- qr(C)$rank
  if (q >= p)
    stop("C has rank ", q, " >= number of features (", p, "). Use fewer / broader sets.")
  .msg(verbose, "Membership matrix C: ", p, " features x ", ncol(C), " sets (rank ", q, ")")
  if (ncol(extra)) attr(C, "display_sets") <- extra
  C
}

# -----------------------------------------------------------------------------
# 4. Fit
# -----------------------------------------------------------------------------

#' Fit BASIL and draw posterior samples of the loadings
#'
#' @param Y scaled samples x features matrix (basil_prepare()$Y).
#' @param C membership matrix (basil_membership()).
#' @param k number of latent factors; NULL = choose by JIC.
#' @param k_max largest k tried by JIC; NULL = number of components explaining
#'   80% of variance (as in the BASIL vignette).
#' @param n_MC number of posterior draws.
#' @param equalize_noise BASIL assumes one residual variance for all features.
#'   After z-scoring that only holds if every feature is equally "explained" by
#'   the factors. If TRUE (default), features are rescaled once so that their
#'   estimated residual variance is equal before the final fit. Correlations
#'   are unaffected by the rescaling itself; in simulations it removes the
#'   attenuation of strong edges and brings interval coverage close to nominal.
#'   (Pipeline addition, not part of the BASIL package. FALSE = plain z-scores.)
basil_fit <- function(Y, C, k = NULL, k_max = NULL, n_MC = 1000, seed = 1,
                      equalize_noise = TRUE, verbose = TRUE) {
  .need("BASIL")
  Y <- as.matrix(Y); C <- as.matrix(C); storage.mode(C) <- "double"
  n <- nrow(Y); p <- ncol(Y)
  if (nrow(C) != p) stop("nrow(C) must equal ncol(Y).")
  if (p < 4 || n < 5) stop("Too few features or samples.")
  k_cap <- min(n, p) - 2          # BASIL needs at least 2 residual directions
  jic <- NULL
  if (is.null(k)) {
    if (is.null(k_max)) {
      d2 <- svd(Y, nu = 0, nv = 0)$d^2
      k_max <- which(cumsum(d2) / sum(d2) > 0.8)[1]
    }
    k_max <- max(2, min(k_max, k_cap))
    grDevices::pdf(NULL)           # estimate_latent_dimension() draws a plot
    est <- tryCatch({
      utils::capture.output(e <- BASIL::estimate_latent_dimension(Y, k_max = k_max))
      e
    }, finally = grDevices::dev.off())
    jic <- est$jics; k <- est$k_hat
    .msg(verbose, "JIC chose k = ", k, " (searched 1..", k_max, ")")
  }
  if (k < 2) {                     # k = 1 is not supported by BASIL's matrix code
    .msg(verbose, "Using k = 2 (BASIL does not support k = 1).")
    k <- 2
  }
  if (k > k_cap) stop("k = ", k, " is too large for n = ", n, ", p = ", p, ".")
  if (equalize_noise) {
    s <- svd(Y, nu = k, nv = k)
    res <- Y - s$u %*% (s$d[1:k] * t(s$v))
    Y <- sweep(Y, 2, sqrt(colSums(res^2) / (n - k)), "/")
  }

  set.seed(seed)
  utils::capture.output(
    fit <- BASIL::BASIL_point_estimates(Y = Y, C = C, k = k))
  utils::capture.output(
    ps <- BASIL::compute_posterior_samples_cc(
      Y = Y, Lambda_C = fit$Lambda_C, Lambda_N = fit$Lambda_N,
      tau_gamma = fit$tau_gamma, tau_psi = fit$tau_psi, sigma_sq = fit$sigma_sq,
      P_C = fit$P_C, n_MC = n_MC))
  .msg(verbose, sprintf("BASIL fit: n = %d, p = %d, k = %d, sigma^2 = %.3f, tau_gamma/tau_psi = %.2f, rho = %.2f",
                        n, p, k, fit$sigma_sq, fit$tau_gamma / fit$tau_psi, ps$rho))
  list(fit = fit, Lambda_samples = ps$Lambda_samples,
       sigma_sq_samples = as.numeric(ps$sigma_sq_samples), rho = ps$rho,
       k = k, jic = jic, features = colnames(Y), n = n)
}

# -----------------------------------------------------------------------------
# 5. Edge-level posterior summaries
# -----------------------------------------------------------------------------

# Row-scaled factors Z (p x k x T) such that edge_ij(t) = sum_k Z[i,k,t] Z[j,k,t]
.edge_factors <- function(L, s2, type) {
  Tn <- dim(L)[3]; k <- dim(L)[2]
  for (t in seq_len(Tn)) {
    Lt <- matrix(L[, , t], ncol = k)
    if (type == "correlation") {
      # Sigma = L L' + s2 I
      L[, , t] <- Lt / sqrt(rowSums(Lt^2) + s2[t])
    } else {
      # Omega = (I - L A L') / s2, A = (s2 I + L'L)^-1  (Woodbury)
      # partial cor_ij = (L A L')_ij / sqrt((1 - (LAL')_ii)(1 - (LAL')_jj))
      R <- chol(solve(diag(s2[t], k) + crossprod(Lt)))
      Ft <- Lt %*% t(R)
      L[, , t] <- Ft / sqrt(1 - rowSums(Ft^2))
    }
  }
  L
}

#' Posterior summary of every edge
#'
#' @param bfit output of basil_fit().
#' @param type "correlation" (marginal; what BASIL's theory covers) or
#'   "partial" (partial correlations from the implied precision matrix;
#'   exploratory, see pipeline/README.md).
#' @param level credible level.
#' @param delta "practically non-zero" threshold for P(|edge| > delta | data).
#' @param features optional `features` data.frame to annotate assays.
#' @return list(edges = data.frame, mean/lower/upper = p x p matrices)
#'   Edge columns: mean, lower, upper, prob_direction = P(edge has the sign of
#'   its posterior mean), prob_gt_delta = P(|edge| > delta), bfdr = Bayesian FDR
#'   if all edges with prob_gt_delta at least this large are reported,
#'   ci_excludes_zero.
basil_edges <- function(bfit, type = c("correlation", "partial"), level = 0.95,
                        delta = 0.1, features = NULL, max_gb = 0.5) {
  .need("matrixStats")
  type <- match.arg(type)
  Z <- .edge_factors(bfit$Lambda_samples, bfit$sigma_sq_samples, type)
  p <- dim(Z)[1]; k <- dim(Z)[2]; Tn <- dim(Z)[3]
  a <- (1 - level) / 2
  M <- Lo <- Up <- Pd <- Pg <- matrix(NA_real_, p, p)
  b <- max(1, floor(max_gb * 1e9 / (8 * p * Tn)))
  for (i1 in seq(1, p - 1, by = b)) {
    rows <- i1:min(i1 + b - 1, p - 1); cols <- i1:p
    V <- array(0, c(length(rows), length(cols), Tn))
    for (t in seq_len(Tn))
      V[, , t] <- tcrossprod(matrix(Z[rows, , t], ncol = k), matrix(Z[cols, , t], ncol = k))
    dim(V) <- c(length(rows) * length(cols), Tn)
    q <- matrixStats::rowQuantiles(V, probs = c(a, 1 - a))
    put <- function(x) matrix(x, length(rows), length(cols))
    M[rows, cols] <- put(rowMeans(V))
    Lo[rows, cols] <- put(q[, 1]); Up[rows, cols] <- put(q[, 2])
    pp <- rowMeans(V > 0)
    Pd[rows, cols] <- put(pmax(pp, 1 - pp))
    Pg[rows, cols] <- put(rowMeans(abs(V) > delta))
  }
  ut <- which(upper.tri(M), arr.ind = TRUE)
  f <- bfit$features
  edges <- data.frame(feature1 = f[ut[, 1]], feature2 = f[ut[, 2]],
                      mean = M[ut], lower = Lo[ut], upper = Up[ut],
                      prob_direction = Pd[ut], prob_gt_delta = Pg[ut],
                      stringsAsFactors = FALSE)
  edges$ci_excludes_zero <- edges$lower > 0 | edges$upper < 0
  o <- order(-edges$prob_gt_delta, -abs(edges$mean))
  bf <- numeric(nrow(edges)); bf[o] <- cumsum(1 - edges$prob_gt_delta[o]) / seq_along(o)
  edges$bfdr <- bf
  if (!is.null(features)) {
    mod <- stats::setNames(features$modality, features$feature)
    edges$modality1 <- unname(mod[edges$feature1])
    edges$modality2 <- unname(mod[edges$feature2])
  }
  edges <- edges[o, ]; rownames(edges) <- NULL
  sym <- function(A) { A[lower.tri(A)] <- t(A)[lower.tri(A)]; dimnames(A) <- list(f, f); A }
  diag(M) <- diag(Lo) <- diag(Up) <- 1
  list(edges = edges, mean = sym(M), lower = sym(Lo), upper = sym(Up),
       type = type, level = level, delta = delta)
}

#' Pick the edges to report
#'
#' @param rule "ci": credible interval excludes zero (BASIL paper / vignette).
#'             "bfdr": P(|edge| > delta) large enough that the expected
#'             fraction of reported edges with |edge| <= delta is <= alpha.
#' @param min_abs additionally require |posterior mean| >= min_abs.
select_edges <- function(edges, rule = c("ci", "bfdr"), alpha = 0.05, min_abs = 0) {
  rule <- match.arg(rule)
  keep <- if (rule == "ci") edges$ci_excludes_zero else edges$bfdr <= alpha
  edges[keep & abs(edges$mean) >= min_abs, , drop = FALSE]
}

# -----------------------------------------------------------------------------
# 6. Plots
# -----------------------------------------------------------------------------

#' Forest plot: posterior mean and credible interval of the strongest edges
plot_edge_forest <- function(edges, top = 40, title = NULL) {
  .need("ggplot2")
  e <- edges[order(-abs(edges$mean)), ][seq_len(min(top, nrow(edges))), ]
  e$edge <- paste(e$feature1, "-", e$feature2)
  e$edge <- factor(e$edge, levels = rev(e$edge))
  e$sign <- ifelse(e$mean > 0, "positive", "negative")
  ggplot2::ggplot(e, ggplot2::aes(x = mean, y = edge, colour = sign)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper), linewidth = 0.6) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_colour_manual(values = c(positive = "#D73027", negative = "#4575B4")) +
    ggplot2::labs(x = "Edge strength (posterior mean, credible interval)", y = NULL,
                  title = title, colour = NULL) +
    ggplot2::theme_minimal(base_size = 11)
}

#' Forest plot of cross-assay edges, laid out for reading
#'
#' Meant for the edges from top_cross_features(). Compared with
#' plot_edge_forest():
#' - every label reads "feature of assay A | feature of assay B", with the
#'   assays always in the same order, so one side can be scanned at a time;
#' - positive and negative edges are in separate panels, strongest first
#'   (with more than two assays, one panel per pair of assays and sign);
#' - the posterior mean and credible interval are printed next to each edge;
#' - dotted lines mark +/- `delta`, the "practically non-zero" threshold;
#' - long lists are split into pages of `per_page` edges.
#'
#' @param edges cross-assay edges, e.g. top_cross_features(res$selected)$edges.
#' @param features `features` data.frame; fixes the order of the assays.
#' @param delta threshold to mark with dotted lines; NULL = none.
#' @param per_page edges per page.
#' @return a list of ggplot objects, one per page, with attribute "size"
#'   (suggested page width and height in inches for each page).
plot_cross_forest <- function(edges, features = NULL, delta = NULL, per_page = 40,
                              title = NULL) {
  .need("ggplot2")
  if (!all(c("modality1", "modality2") %in% names(edges)))
    stop("`edges` has no modality columns; pass `features` to basil_edges().")
  e <- edges[edges$modality1 != edges$modality2, , drop = FALSE]
  if (nrow(e) == 0) stop("No cross-assay edges to plot.")
  lev <- if (is.null(features)) sort(unique(c(e$modality1, e$modality2))) else unique(features$modality)
  swap <- match(e$modality1, lev) > match(e$modality2, lev)   # same assay always on the left
  fa <- ifelse(swap, e$feature2, e$feature1); fb <- ifelse(swap, e$feature1, e$feature2)
  ma <- ifelse(swap, e$modality2, e$modality1); mb <- ifelse(swap, e$modality1, e$modality2)
  strip <- function(f, m) ifelse(startsWith(f, paste0(m, ":")), substring(f, nchar(m) + 2), f)
  if (!is.null(features)) {                    # readable names where they are unambiguous
    nm <- stats::setNames(features$name, features$feature)
    fa <- unname(nm[fa]); fb <- unname(nm[fb])
  } else { fa <- strip(fa, ma); fb <- strip(fb, mb) }
  e$edge <- make.unique(paste(fa, "|", fb))
  e$pair <- paste(ma, "|", mb)
  e$sign <- factor(ifelse(e$mean > 0, "positive", "negative"), levels = c("positive", "negative"))
  e$text <- sprintf("%.2f [%.2f, %.2f]", e$mean, e$lower, e$upper)
  e <- e[order(match(e$pair, unique(paste(ma, "|", mb)[order(match(ma, lev), match(mb, lev))])),
               e$sign, -abs(e$mean)), ]
  e$panel <- if (length(unique(e$pair)) > 1) paste0(e$pair, "\n", e$sign) else as.character(e$sign)
  e$panel <- factor(e$panel, levels = unique(e$panel))
  lo <- min(e$lower, 0); hi <- max(e$upper, 0); span <- hi - lo
  pages <- split(seq_len(nrow(e)), ceiling(seq_len(nrow(e)) / per_page))
  size <- matrix(NA_real_, length(pages), 2, dimnames = list(NULL, c("width", "height")))
  plots <- lapply(seq_along(pages), function(i) {
    d <- e[pages[[i]], ]
    d$edge <- factor(d$edge, levels = rev(d$edge))
    d$panel <- droplevels(d$panel)
    size[i, ] <<- c(min(18, max(7.5, 5 + 0.085 * max(nchar(as.character(d$edge))))),
                    1.6 + 0.21 * nrow(d) + 0.45 * nlevels(d$panel))
    g <- ggplot2::ggplot(d, ggplot2::aes(x = mean, y = edge, colour = sign)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50")
    if (!is.null(delta))
      g <- g + ggplot2::geom_vline(xintercept = c(-delta, delta), linetype = "dotted", colour = "grey60")
    g + ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper), linewidth = 0.6) +
      ggplot2::geom_point(size = 2) +
      ggplot2::geom_text(ggplot2::aes(x = hi + 0.04 * span, label = text), hjust = 0,
                         size = 2.8, colour = "grey25") +
      ggplot2::facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
      ggplot2::scale_x_continuous(limits = c(lo, hi + 0.45 * span),
                                  breaks = function(l) { b <- pretty(c(lo, hi)); b[b >= lo & b <= hi] }) +
      ggplot2::scale_colour_manual(values = c(positive = "#D73027", negative = "#4575B4"), guide = "none") +
      ggplot2::labs(x = "Edge strength: posterior mean [credible interval]", y = NULL,
                    title = title,
                    subtitle = if (length(pages) > 1) sprintf("Page %d of %d", i, length(pages))) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey93"),
                     panel.grid.minor = ggplot2::element_blank(),
                     strip.text.y = ggplot2::element_text(angle = 0))
  })
  attr(plots, "size") <- size
  plots
}

#' Network of selected edges; nodes coloured by assay, edge width = |mean|,
#' edge opacity = how far the credible interval is from zero.
#' Only the `max_edges` strongest edges are drawn to keep the plot readable.
#' @param assay_colors optional colours named by assay. By default the assays
#'   get the same colours as in plot_edge_heatmap().
#' @param color_by "assay" (default) or "set". With "set" (needs `C`), nodes
#'   are coloured by feature set, with the heatmap's set colours, and the
#'   assay is shown by the node shape. Nodes in no set are grey. A node can
#'   only have one colour, so this uses the first set track of the heatmap:
#'   the largest group of sets that share no feature. Sets overlapping those
#'   are not shown; list the ones you want first in `show_sets`.
#' @param C membership matrix from basil_membership() (res$C).
#' @param show_sets,max_sets sets to consider, as in plot_edge_heatmap().
#' @param set_colors optional named list / vector of colours keyed by set name.
plot_basil_network <- function(edges, features = NULL, max_edges = 300, label_top = 40,
                               title = NULL, seed = 1, assay_colors = NULL,
                               color_by = c("assay", "set"), C = NULL,
                               show_sets = NULL, max_sets = 8, set_colors = NULL) {
  color_by <- match.arg(color_by)
  .need("igraph"); .need("ggraph"); .need("ggplot2")
  if (nrow(edges) == 0) stop("No edges to plot.")
  e <- edges[order(-abs(edges$mean)), ][seq_len(min(max_edges, nrow(edges))), ]
  e$strength <- abs(e$mean)
  e$certainty <- pmin(abs(e$lower), abs(e$upper)) * !(e$lower < 0 & e$upper > 0)
  e$sign <- ifelse(e$mean > 0, "positive", "negative")
  g <- igraph::graph_from_data_frame(
    e[, c("feature1", "feature2", "strength", "certainty", "sign")], directed = FALSE)
  nm <- igraph::V(g)$name
  igraph::V(g)$assay <- if (is.null(features)) "feature" else
    features$modality[match(nm, features$feature)]
  # same assay colours as the heatmaps; assays without a node keep their colour
  acol <- if (is.null(features)) c(feature = "grey30") else
    .assay_colors(features$modality, assay_colors)
  by_set <- FALSE
  if (color_by == "set" && !is.null(C) && !is.null(features)) {
    tr <- .set_tracks(C, features$feature, show_sets, max_sets, TRUE, as.list(set_colors))
    if (length(tr$groups)) {
      ss <- tr$groups[[1]]                       # first track: sets sharing no feature
      memb <- attr(C, "display_sets")
      memb <- (if (is.null(memb)) C else cbind(C, memb[rownames(C), , drop = FALSE]))[nm, ss, drop = FALSE]
      v <- rep("no set", length(nm))
      for (s in ss) v[memb[, s] > 0] <- s
      igraph::V(g)$set <- factor(v, levels = c(ss, "no set"))
      scol <- c(tr$pal[ss], "no set" = "grey65")
      by_set <- TRUE
    }
  }
  st <- igraph::strength(g, weights = igraph::E(g)$strength)
  igraph::V(g)$node_strength <- st
  igraph::V(g)$label <- ifelse(rank(-st, ties.method = "first") <= label_top, nm, NA)
  set.seed(seed)
  ggraph::ggraph(g, layout = "fr", weights = igraph::E(g)$strength) +
    ggraph::geom_edge_link(ggplot2::aes(edge_width = strength, edge_alpha = certainty,
                                        edge_colour = sign)) +
    ggraph::scale_edge_width(range = c(0.2, 1.6), name = "|edge|") +
    ggraph::scale_edge_alpha(range = c(0.25, 0.95), name = "CI distance\nfrom 0") +
    ggraph::scale_edge_colour_manual(values = c(positive = "#D73027", negative = "#4575B4"),
                                     name = "Sign") +
    (if (by_set) ggraph::geom_node_point(ggplot2::aes(colour = set, shape = assay, size = node_strength))
     else ggraph::geom_node_point(ggplot2::aes(colour = assay, size = node_strength))) +
    ggplot2::scale_size_continuous(range = c(1.5, 5), guide = "none") +
    (if (by_set) list(ggplot2::scale_colour_manual(values = scol, name = "Set", drop = TRUE),
                      ggplot2::scale_shape_manual(values = stats::setNames(
                        rep(c(16, 17, 15, 18, 8, 4), length.out = length(acol)), names(acol)),
                        name = "Assay"),
                      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3)),
                                      shape = ggplot2::guide_legend(override.aes = list(size = 3))))
     else ggplot2::scale_colour_manual(values = acol, name = "Assay")) +
    ggraph::geom_node_text(ggplot2::aes(label = label), repel = TRUE, size = 3,
                           na.rm = TRUE, max.overlaps = 30) +
    ggplot2::theme_void() + ggplot2::ggtitle(title)
}

#' Features involved in the strongest cross-assay edges
#'
#' @param selected selected edges (select_edges() / res$selected), with the
#'   modality1 / modality2 columns.
#' @param n number of cross-assay edges to use, strongest first.
#' @param pct alternatively, the percentage (0-100) of the selected cross-assay
#'   edges to use, e.g. pct = 5 for the strongest 5%. If given, `n` is ignored.
#' @param by rank edges by "mean" (absolute posterior mean, default) or by
#'   "certainty" (the end of the credible interval nearest to zero, which
#'   favours edges that are both strong and precisely estimated).
#' @return list(features = the features at either end of those edges,
#'   edges = the edges themselves)
top_cross_features <- function(selected, n = 50, by = c("mean", "certainty"),
                               pct = NULL) {
  by <- match.arg(by)
  if (!all(c("modality1", "modality2") %in% names(selected)))
    stop("`selected` has no modality columns; pass `features` to basil_edges().")
  x <- selected[selected$modality1 != selected$modality2, , drop = FALSE]
  if (!is.null(pct)) {
    if (length(pct) != 1 || is.na(pct) || pct <= 0 || pct > 100)
      stop("`pct` must be a percentage above 0 and at most 100.")
    n <- max(1, ceiling(nrow(x) * pct / 100))
  }
  if (length(n) != 1 || is.na(n) || n < 1) stop("`n` must be a positive number.")
  score <- if (by == "mean") abs(x$mean) else
    pmin(abs(x$lower), abs(x$upper)) * !(x$lower < 0 & x$upper > 0)
  x <- x[order(-score), , drop = FALSE]
  x <- x[seq_len(min(n, nrow(x))), , drop = FALSE]
  list(features = unique(c(x$feature1, x$feature2)), edges = x)
}

#' Heatmap of posterior-mean edges, with non-selected edges set to zero
#'
#' @param features `features` data.frame; adds an assay annotation track.
#' @param C membership matrix from basil_membership(); adds one annotation
#'   track per feature set (sets can overlap, so each gets its own track).
#' @param show_sets names of the sets to show. NULL = the `max_sets` largest.
#'   Use character(0) for none.
#' @param show_names print feature names? NULL = yes for up to 200 features.
#'   Above 60 features the font shrinks; draw on a page of the returned `size`.
#' @param fontsize_names font size of the feature names; NULL = automatic.
#' @param split_by_assay if TRUE (default) and `features` has several assays,
#'   features are grouped by assay with a gap between assays, and hierarchical
#'   clustering is done within each assay only. FALSE = cluster all features
#'   together.
#' @param connected_only if TRUE, features without any selected edge are left
#'   out, so the heatmap shows only features that are part of the network.
#' @param merge_sets if TRUE (default), feature sets that do not share any
#'   feature are drawn on one track, one colour per set, instead of one track
#'   per set. Mutually exclusive sets then take a single line (track "set").
#'   Overlapping sets are spread over as few tracks as possible ("set 1",
#'   "set 2", ...); a set left alone on a track keeps its own name.
#'   FALSE = one track per set.
#' @param group_by_set if TRUE, features are not clustered: they are ordered
#'   by feature set (in the order of the set tracks; features in no set come
#'   last), within each assay when `split_by_assay` is on. Features of the
#'   same set therefore sit next to each other.
#' @param keep_features optional character vector: show only these features
#'   (e.g. from top_cross_features()). Selected edges among them are shown.
#' @param fade_within between 0 and 1: how much to fade the within-assay
#'   blocks toward white, so that the cross-assay edges stand out. 0 (default)
#'   = no fading; 0.6 keeps a light shade; 1 hides within-assay edges. The
#'   colour scale in the legend then applies to the cross-assay blocks only.
#' @return the pheatmap object, with an extra element `size`: a suggested page
#'   width and height in inches, which grow with the number of features, the
#'   length of their names and the number of annotation tracks. Draw with
#'   pdf(file, width = h$size[["width"]], height = h$size[["height"]]);
#'   grid::grid.draw(h$gtable).
#' @param annotation extra feature annotations: a named list with one entry per
#'   track. Each entry is a vector of values (categories or numbers) named by
#'   feature, e.g. list(BA_class = c(CA = "primary", DCA = "secondary")).
#'   Features not named in a vector are left blank.
#' @param annotation_colors optional colours, as a named list keyed by track
#'   name: for a categorical track a vector of colours named by category,
#'   e.g. list(BA_class = c(primary = "gold", secondary = "purple")); for a
#'   numeric track a vector of colours to interpolate. Also accepts "assay"
#'   (colours named by assay) and feature-set names (one colour per set, e.g.
#'   list(primary_BA = "gold")) to override their default colours.
plot_edge_heatmap <- function(ed, selected, features = NULL, C = NULL,
                              show_sets = NULL, max_sets = 8, annotation = NULL,
                              annotation_colors = NULL, show_names = NULL,
                              fontsize_names = NULL, split_by_assay = TRUE,
                              connected_only = FALSE, keep_features = NULL,
                              fade_within = 0, merge_sets = TRUE,
                              group_by_set = FALSE, title = NULL) {
  .need("pheatmap")
  A <- ed$mean; A[] <- 0
  idx <- cbind(match(selected$feature1, rownames(A)), match(selected$feature2, rownames(A)))
  A[idx] <- selected$mean; A[idx[, 2:1, drop = FALSE]] <- selected$mean
  lim <- max(abs(A), 1e-8)
  ann <- data.frame(row.names = rownames(A))
  ann_col <- list()
  set_tracks <- character(0)
  if (!is.null(C)) {
    st <- .set_tracks(C, rownames(A), show_sets, max_sets, merge_sets, annotation_colors)
    annotation_colors[intersect(names(annotation_colors), st$show_sets)] <- NULL
    for (nm in rev(names(st$tracks))) {          # pheatmap draws the last column first
      ann[[nm]] <- st$tracks[[nm]]
      ann_col[[nm]] <- st$colors[[nm]]
    }
    set_tracks <- names(st$tracks)
  }
  if (!is.null(annotation)) {
    if (!is.list(annotation) || is.null(names(annotation)) || any(names(annotation) == ""))
      stop("`annotation` must be a named list, e.g. list(BA_class = c(CA = \"primary\", ...)).")
    clash <- intersect(names(annotation), c(names(ann), "assay"))
    if (length(clash)) stop("Annotation name(s) already used by a feature set or 'assay': ",
                            paste(clash, collapse = ", "))
    alt <- if (is.null(features)) rownames(A) else
      features$name[match(rownames(A), features$feature)]
    for (a in rev(names(annotation))) {
      v <- annotation[[a]]
      if (is.factor(v)) v <- stats::setNames(as.character(v), names(v))
      if (is.null(names(v)))
        stop("Annotation '", a, "' must be a vector named by feature.")
      i <- match(rownames(A), names(v))
      i[is.na(i)] <- match(alt, names(v))[is.na(i)]
      if (all(is.na(i))) stop("Annotation '", a, "': no names match any feature.")
      ann[[a]] <- unname(v[i])
      if (!is.numeric(ann[[a]])) {
        lev <- sort(unique(stats::na.omit(as.character(ann[[a]]))))
        ann_col[[a]] <- stats::setNames(grDevices::hcl.colors(max(length(lev), 3), "Set 2")[seq_along(lev)], lev)
      }
    }
    ann <- ann[, c(setdiff(names(ann), names(annotation)), rev(names(annotation))), drop = FALSE]
  }
  if (!is.null(features)) {
    ann$assay <- features$modality[match(rownames(A), features$feature)]
    lev <- unique(features$modality)
    ann_col$assay <- .assay_colors(lev)
  }
  if (!is.null(annotation_colors)) {
    bad <- setdiff(names(annotation_colors), names(ann))
    if (length(bad)) stop("`annotation_colors` given for unknown track(s): ", paste(bad, collapse = ", "))
    for (a in names(annotation_colors)) {
      cols <- annotation_colors[[a]]
      if (!is.numeric(ann[[a]])) {
        miss <- setdiff(unique(stats::na.omit(as.character(ann[[a]]))), names(cols))
        if (length(miss)) stop("No colour given for ", a, " = ", paste(miss, collapse = ", "))
      }
      ann_col[[a]] <- cols
    }
  }
  if (connected_only || !is.null(keep_features)) {
    keep <- rep(TRUE, nrow(A))
    if (!is.null(keep_features)) {
      bad <- setdiff(keep_features, rownames(A))
      if (length(bad)) stop("Unknown feature(s) in `keep_features`: ",
                            paste(utils::head(bad), collapse = ", "))
      keep <- rownames(A) %in% keep_features
    }
    if (connected_only) keep <- keep & rowSums(A[, keep, drop = FALSE] != 0) > 0
    if (sum(keep) < 2) stop("Fewer than 2 features left to plot.")
    A <- A[keep, keep, drop = FALSE]
    ann <- ann[keep, , drop = FALSE]
    empty <- names(ann)[vapply(ann, function(v) all(is.na(v)), logical(1))]
    ann <- ann[, setdiff(names(ann), empty), drop = FALSE]   # tracks with no member left
    ann_col <- ann_col[setdiff(names(ann_col), empty)]
    for (a in names(ann)) if (!is.numeric(ann[[a]])) {      # legend: categories still present
      here <- unique(stats::na.omit(as.character(ann[[a]])))
      if (a != "assay") ann_col[[a]] <- ann_col[[a]][names(ann_col[[a]]) %in% here]
      if (is.factor(ann[[a]])) ann[[a]] <- droplevels(ann[[a]])
    }
    set_tracks <- intersect(set_tracks, names(ann))
  }
  n_track <- ncol(ann)
  leg_lab <- names(ann); leg_lines <- 0
  for (a in names(ann)) {
    lv <- if (is.numeric(ann[[a]])) rep("0000", 5) else names(ann_col[[a]])
    leg_lab <- c(leg_lab, lv); leg_lines <- leg_lines + 2 + length(lv)
  }
  track_names <- names(ann)
  if (ncol(ann) == 0) ann <- NA
  if (is.null(show_names)) show_names <- nrow(A) <= 200
  gaps <- NULL
  mod <- if (is.null(features)) NULL else features$modality[match(rownames(A), features$feature)]
  split <- isTRUE(split_by_assay) && length(unique(mod)) > 1
  grp <- isTRUE(group_by_set) && length(set_tracks) > 0
  if (grp) {                               # rank of each feature when sorted by set
    o <- do.call(order, c(unname(lapply(set_tracks, function(t) as.integer(ann[[t]]))),
                          list(na.last = TRUE)))
    skey <- integer(nrow(A)); skey[o] <- seq_along(o)
  }
  if (split || grp) {                      # order within each assay, assays in input order
    blocks <- if (split) lapply(unique(features$modality), function(m) which(mod == m))
              else list(seq_len(nrow(A)))
    ord <- unlist(lapply(blocks, function(i) {
      if (grp) i[order(skey[i])]
      else if (length(i) > 2) i[stats::hclust(stats::dist(A[i, , drop = FALSE]))$order] else i
    }))
    A <- A[ord, ord, drop = FALSE]
    if (is.data.frame(ann)) ann <- ann[ord, , drop = FALSE]
    if (split) gaps <- utils::head(cumsum(rle(mod[ord])$lengths), -1)
  }
  if (is.null(fontsize_names)) fontsize_names <- max(5, min(10, 600 / nrow(A)))
  h <- pheatmap::pheatmap(A, breaks = seq(-lim, lim, length.out = 52),
                     color = grDevices::colorRampPalette(c("#4575B4", "white", "#D73027"))(51),
                     annotation_row = ann, annotation_col = ann, border_color = NA,
                     annotation_colors = if (length(ann_col)) ann_col else NA,
                     cluster_rows = !(split || grp), cluster_cols = !(split || grp),
                     gaps_row = gaps, gaps_col = gaps,
                     show_rownames = show_names, show_colnames = show_names,
                     fontsize_row = fontsize_names, fontsize_col = fontsize_names,
                     treeheight_row = 0, treeheight_col = 0,
                     main = if (is.null(title)) NA else title, silent = TRUE)
  # pheatmap lists row and column annotations twice when laying out the legend,
  # which pushes it half-way down the page: move it back to the top.
  k <- which(h$gtable$layout$name == "annotation_legend")
  if (length(k) == 1) {
    ch <- h$gtable$grobs[[k]]$children
    up <- grid::unit(1, "npc") - ch[[1]]$y
    for (j in seq_along(ch)) ch[[j]]$y <- ch[[j]]$y + up
    h$gtable$grobs[[k]]$children <- ch
    # pheatmap also sizes the legend column too tightly for some labels
    pad <- grid::unit(0.35, "inches")
    lc <- h$gtable$layout$l[k]
    mc <- h$gtable$layout$l[h$gtable$layout$name == "matrix"]
    h$gtable$widths[lc] <- h$gtable$widths[lc] + pad
    h$gtable$widths[mc] <- h$gtable$widths[mc] - pad
  }
  if (fade_within > 0 && !is.null(mod) && length(unique(mod)) > 1) {
    if (fade_within > 1) stop("`fade_within` must be between 0 and 1.")
    k <- which(h$gtable$layout$name == "matrix")
    ch <- h$gtable$grobs[[k]]$children
    j <- which(vapply(ch, function(g) inherits(g, "rect") && length(g$gp$fill) == length(A),
                      logical(1)))[1]
    if (is.na(j)) {
      warning("Could not fade the within-assay blocks (unexpected pheatmap layout).")
    } else {
      # cells are stored column by column, in the order they are displayed
      o <- if (split || grp) seq_len(nrow(A)) else h$tree_row$order
      md <- features$modality[match(rownames(A)[o], features$feature)]
      within <- as.vector(outer(md, md, "=="))
      rgb0 <- grDevices::col2rgb(ch[[j]]$gp$fill[within])
      ch[[j]]$gp$fill[within] <- grDevices::rgb(t(rgb0 + (255 - rgb0) * fade_within),
                                                maxColorValue = 255)
      h$gtable$grobs[[k]]$children <- ch
    }
  }
  # suggested page size (inches): one cell per feature, plus room for the
  # names, the annotation tracks and the legends
  np <- nrow(A)
  side <- min(30, max(4, np * if (show_names) (fontsize_names + 1.5) / 72 else 0.03))
  name_in <- max(if (show_names) max(nchar(rownames(A))) * fontsize_names * 0.55 / 72 + 0.15 else 0,
                 if (n_track) max(nchar(track_names)) * 0.085 + 0.1 else 0)
  leg_in <- 0.9 + if (n_track) max(nchar(leg_lab)) * 0.085 + 0.8 else 0
  h$size <- c(width = max(n_track * 0.17 + side + name_in + leg_in + 0.3,
                          if (is.null(title)) 0 else 0.11 * nchar(title) + 0.5),
              height = max(n_track * 0.17 + side + name_in + 0.3 + 0.4 * !is.null(title),
                           1 + 0.2 * leg_lines))
  h
}

# -----------------------------------------------------------------------------
# One-call wrapper
# -----------------------------------------------------------------------------

#' Run the whole pipeline
#'
#' @param data,types,prep_args,covariates,inverse_normal see basil_prepare().
#' @param sets see basil_membership().
#' @param k,k_max,n_MC,seed,equalize_noise see basil_fit().
#' @param edge_type,level,delta see basil_edges().
#' @param rule,alpha,min_abs see select_edges().
#' @param heatmap_sets feature sets shown as annotation tracks in the heatmap
#'   (NULL = the 8 largest; character(0) = none). See plot_edge_heatmap().
#' @param annotation,annotation_colors extra feature annotation tracks for the
#'   heatmap and their colours. See plot_edge_heatmap().
#' @param heatmap_split group the heatmap by assay, with a gap between assays
#'   and clustering within each assay (default TRUE). See plot_edge_heatmap().
#' @param heatmap_merge_sets draw feature sets that share no feature on one
#'   annotation track (default TRUE). See plot_edge_heatmap().
#' @param heatmap_group_sets order features by feature set instead of by
#'   hierarchical clustering (default FALSE). See plot_edge_heatmap().
#' @param heatmap_names print feature names on the heatmap? NULL = yes for up to
#'   200 features (the page grows with the number of features).
#' @param heatmap_top_cross with several assays, a concise heatmap
#'   (edge_heatmap_top_cross.pdf) is written with only the features involved
#'   in this many of the strongest selected cross-assay edges (default 50).
#'   NULL or 0 = do not write it. See top_cross_features(). In this heatmap
#'   the within-assay blocks are faded so the cross-assay edges stand out.
#' @param heatmap_top_cross_pct alternative to `heatmap_top_cross`: use this
#'   percentage (0-100) of the selected cross-assay edges, strongest first.
#'   If given, it replaces the fixed number.
#' @param out_dir if given, tables / plots / an .rds of the result are written
#'   there. Page sizes adapt to the number of features. Two heatmaps are
#'   written: edge_heatmap.pdf (all features) and edge_heatmap_connected.pdf
#'   (only features with at least one selected edge).
#' @return list(prep, C, fit, edges (all), selected, matrices, settings)
run_basil_pipeline <- function(data, types, sets = NULL, covariates = NULL,
                               prep_args = list(), inverse_normal = FALSE,
                               k = NULL, k_max = NULL, n_MC = 1000,
                               equalize_noise = TRUE,
                               edge_type = c("correlation", "partial"),
                               level = 0.95, delta = 0.1,
                               rule = c("ci", "bfdr"), alpha = 0.05, min_abs = 0.1,
                               heatmap_sets = NULL, annotation = NULL,
                               annotation_colors = NULL, heatmap_names = NULL,
                               heatmap_split = TRUE, heatmap_top_cross = 50,
                               heatmap_top_cross_pct = NULL,
                               heatmap_merge_sets = TRUE, heatmap_group_sets = FALSE,
                               out_dir = NULL, seed = 1, verbose = TRUE) {
  edge_type <- match.arg(edge_type); rule <- match.arg(rule)
  prep <- basil_prepare(data, types, prep_args, covariates, inverse_normal, verbose)
  C <- basil_membership(prep$features, sets, verbose = verbose)
  bfit <- basil_fit(prep$Y, C, k = k, k_max = k_max, n_MC = n_MC, seed = seed,
                    equalize_noise = equalize_noise, verbose = verbose)
  ed <- basil_edges(bfit, type = edge_type, level = level, delta = delta,
                    features = prep$features)
  sel <- select_edges(ed$edges, rule = rule, alpha = alpha, min_abs = min_abs)
  .msg(verbose, sprintf("Edges selected (%s): %d of %d", rule, nrow(sel), nrow(ed$edges)))
  if (length(unique(prep$features$modality)) > 1 && verbose && nrow(sel)) {
    tab <- table(paste(pmin(sel$modality1, sel$modality2),
                       pmax(sel$modality1, sel$modality2), sep = " - "))
    for (i in seq_along(tab)) message(sprintf("  %-28s %d", names(tab)[i], tab[i]))
  }
  res <- list(prep = prep, C = C, fit = bfit, edges = ed$edges, selected = sel,
              matrices = ed[c("mean", "lower", "upper")],
              settings = list(edge_type = edge_type, level = level, delta = delta,
                              rule = rule, alpha = alpha, min_abs = min_abs,
                              k = bfit$k, n_MC = n_MC, seed = seed))
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(ed$edges, file.path(out_dir, "edges_all.csv"), row.names = FALSE)
    utils::write.csv(sel, file.path(out_dir, "edges_selected.csv"), row.names = FALSE)
    utils::write.csv(prep$prep_log, file.path(out_dir, "feature_prep_log.csv"), row.names = FALSE)
    slim <- res; slim$fit$Lambda_samples <- NULL   # draws can be large; refit with same seed
    saveRDS(slim, file.path(out_dir, "basil_result.rds"))
    lab <- sprintf("BASIL %s network (%g%% CI)", edge_type, 100 * level)
    if (nrow(sel)) {
      # page sizes grow with what has to fit on the page
      fo <- plot_edge_forest(sel, title = lab)
      ggplot2::ggsave(file.path(out_dir, "edge_forest.pdf"), fo,
                      width = min(16, max(7, 4 + 0.085 * max(nchar(levels(fo$data$edge))))),
                      height = 2 + 0.2 * min(40, nrow(sel)), limitsize = FALSE)
      top <- sel[order(-abs(sel$mean)), ][seq_len(min(300, nrow(sel))), ]
      w <- min(20, max(8, 6 + 0.05 * length(unique(c(top$feature1, top$feature2)))))
      ggplot2::ggsave(file.path(out_dir, "network.pdf"),
                      plot_basil_network(sel, prep$features, assay_colors = annotation_colors$assay, title = paste0(
                        lab, if (nrow(sel) > 300) ", 300 strongest edges" else "")),
                      width = w, height = 0.8 * w, limitsize = FALSE)
      write_heatmap <- function(file, connected, title, keep = NULL, fade = 0) {
        grDevices::pdf(NULL)               # build first: the page size depends on the plot
        h <- tryCatch(
          plot_edge_heatmap(ed, sel, prep$features, C = C, show_sets = heatmap_sets,
                            annotation = annotation, annotation_colors = annotation_colors,
                            show_names = heatmap_names, split_by_assay = heatmap_split,
                            connected_only = connected, keep_features = keep,
                            fade_within = fade, merge_sets = heatmap_merge_sets,
                            group_by_set = heatmap_group_sets, title = title),
          finally = grDevices::dev.off())
        grDevices::pdf(file.path(out_dir, file), width = h$size[["width"]],
                       height = h$size[["height"]])
        grid::grid.newpage(); grid::grid.draw(h$gtable)
        grDevices::dev.off()
      }
      write_heatmap("edge_heatmap.pdf", FALSE, lab)
      # same heatmap without the features that have no selected edge
      n_conn <- length(unique(c(sel$feature1, sel$feature2)))
      if (n_conn < nrow(prep$features)) {
        write_heatmap("edge_heatmap_connected.pdf", TRUE,
                      sprintf("%s, %d of %d features with a selected edge",
                              lab, n_conn, nrow(prep$features)))
      } else {
        unlink(file.path(out_dir, "edge_heatmap_connected.pdf"))
        .msg(verbose, "Every feature has a selected edge: edge_heatmap_connected.pdf not written.")
      }
      # concise heatmap: features behind the strongest cross-assay edges
      unlink(file.path(out_dir, c("edge_heatmap_top_cross.pdf", "edges_top_cross.csv",
                                  "edge_forest_top_cross.pdf", "network_top_cross.pdf")))
      n_cross <- sum(sel$modality1 != sel$modality2)
      use_pct <- !is.null(heatmap_top_cross_pct)
      if (n_cross > 0 && (use_pct || (!is.null(heatmap_top_cross) && heatmap_top_cross > 0))) {
        tc <- if (use_pct) top_cross_features(sel, pct = heatmap_top_cross_pct)
              else top_cross_features(sel, heatmap_top_cross)
        write_heatmap("edge_heatmap_top_cross.pdf", FALSE,
                      sprintf("%d strongest cross-assay edges%s: %d features (within-assay edges faded)",
                              nrow(tc$edges),
                              if (use_pct) sprintf(" (top %g%% of %d)", heatmap_top_cross_pct, n_cross) else "",
                              length(tc$features)), tc$features, fade = 0.6)
        utils::write.csv(tc$edges, file.path(out_dir, "edges_top_cross.csv"), row.names = FALSE)
        # the same edges as a network: every node labelled
        w <- min(20, max(8, 6 + 0.07 * length(tc$features)))
        ggplot2::ggsave(file.path(out_dir, "network_top_cross.pdf"),
                        plot_basil_network(tc$edges, prep$features, max_edges = nrow(tc$edges),
                                           label_top = length(tc$features),
                                           assay_colors = annotation_colors$assay,
                                           color_by = "set", C = C, show_sets = heatmap_sets,
                                           set_colors = annotation_colors, title = sprintf(
                          "%d strongest cross-assay edges: %d features", nrow(tc$edges),
                          length(tc$features))),
                        width = w, height = 0.8 * w, limitsize = FALSE)
        # the same edges as a forest plot, laid out for reading
        fp <- plot_cross_forest(tc$edges, prep$features, delta = delta, title = sprintf(
          "%d strongest cross-assay edges (%g%% credible intervals)", nrow(tc$edges), 100 * level))
        sz <- attr(fp, "size")
        grDevices::pdf(file.path(out_dir, "edge_forest_top_cross.pdf"),
                       width = max(sz[, "width"]), height = max(sz[, "height"]))
        for (g in fp) print(g)
        grDevices::dev.off()
      }
    }
    .msg(verbose, "Results written to ", normalizePath(out_dir))
  }
  invisible(res)
}
