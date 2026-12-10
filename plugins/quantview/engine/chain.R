# QuantView engine: the processing chain in R (filter -> normalize -> impute -> roll up -> statistics).
# The browser sends the precursor matrix once (qv_input) and then only settings; every stage is cached, so changing a later step
# re-runs only that step and the ones after it.
#
# Sources of the methods:
#   filters, duke + bottom-X, sl / sltmm   the shiny_DPDP app's rules (Shiny_Filter.R, Shiny_Data.R), as verified on 11488 (the JS
#                                          port matched the app's reference db; this file reproduces the JS port)
#   other normalizations                   copied from the DPDP pipeline (pipeline/normalize.R), plus vsn
#   perseus / minprob / qrilc              pipeline/impute_methods.R (imputeLCMD for minprob and qrilc)
#   MaxLFQ                                 iq::fast_MaxLFQ (the app's iq_maxlfq)
#   limpa                                  limpa::dpc / dpcQuant / dpcDE (pipeline/limpa.R): no imputation, precision weights
# Matrices are n x m (rows = precursors or proteins, columns = samples), log2 unless named lin.

suppressPackageStartupMessages({ library(matrixStats) })

center <- function(v) v - mean(v)
min_present <- function(n) max(2L, ceiling(n / 2))
ref_profile <- function(R) { k <- rowSums(!is.na(R)); r <- rowMeans(R, na.rm = TRUE); r[k < min_present(ncol(R))] <- NA; r }
shift_cols <- function(L, s) sweep(L, 2, s, "-")
row_means <- function(X) { r <- rowMeans(X, na.rm = TRUE); r[is.nan(r)] <- NA; r }

# ---------------------------------------------------------------- noise + filters
qv_noise_inflection <- function(X) {
  vec <- sort(X[!is.na(X) & X > 1], decreasing = TRUE); v2 <- log2(vec[seq(1, length(vec), by = 100)])
  r <- length(v2); m_start <- 0; noise <- NA; broke <- FALSE
  for (i in 1:100) {
    if (r - 20 < 1) break
    mm <- (v2[r] - v2[r - 20]) / 20 * 1000; ch <- if (i > 1) m_start / mm else 0
    r <- r - 10; noise <- v2[r]
    if (ch > 10) { broke <- TRUE; break }
    if (i == 1) m_start <- mm
  }
  if (!broke && length(v2) > 1000) noise <- v2[length(v2) - 1000]
  round(2^noise * 100) / 100
}

# app precursor quality: per protein, a precursor whose share of the protein's intensity varies too much between samples
quality_bad <- function(X, keep, prot, p) {
  ids <- which(keep); pk <- prot[ids]
  big <- ids[pk %in% as.integer(names(which(table(pk) >= 3)))]
  V <- X[big, , drop = FALSE]; V[!is.na(V) & V < p$qualMin] <- NA
  avg <- row_means(V); ok <- !is.na(avg); big <- big[ok]; V <- V[ok, , drop = FALSE]; avg <- avg[ok]; pk <- prot[big]
  n_ok <- table(pk); sel <- pk %in% as.integer(names(which(n_ok >= 3)))
  big <- big[sel]; V <- V[sel, , drop = FALSE]; avg <- avg[sel]; pk <- pk[sel]
  o <- order(pk, -avg); big <- big[o]; V <- V[o, , drop = FALSE]; avg <- avg[o]; pk <- pk[o]
  V0 <- V; V0[is.na(V0)] <- 0
  S <- apply(V0, 2, function(z) ave(z, pk, FUN = function(u) rev(cumsum(rev(u)))))   # sum of this and the lower rows
  if (!is.matrix(S)) S <- matrix(S, nrow = nrow(V0))
  ratio <- V / S
  cv <- rowSds(ratio, na.rm = TRUE) / rowMeans(ratio, na.rm = TRUE) * 100
  bad <- avg >= p$qualIntensity & rowSums(!is.na(V)) >= 3 & cv > p$qualSD
  big[bad %in% TRUE]
}

qv_filter <- function(p, Q, groups, contam, prot) {
  X <- Q; X[is.na(X) | X <= 0] <- NA
  n <- nrow(X); steps <- list(); noise_cut <- 0; noise_auto <- NULL
  if (p$noise != "none") {
    noise_auto <- qv_noise_inflection(X); noise_cut <- if (p$noise == "dynamic") noise_auto else as.numeric(p$noiseValue)
    low <- !is.na(X) & X < noise_cut; k <- sum(low); X[low] <- NA
    steps[[length(steps) + 1]] <- list(name = sprintf("Noise below %.0f", noise_cut), cells = k)
  }
  keep <- rep(TRUE, n); cnt <- rowSums(!is.na(X))
  step <- function(name, ok) { before <- sum(keep); keep <<- keep & (ok %in% TRUE)
    steps[[length(steps) + 1]] <<- list(name = name, removed = before - sum(keep), left = sum(keep)) }
  steps[[length(steps) + 1]] <- list(name = "Precursors in the report (after the q-value cutoff)", left = sum(cnt > 0))
  if (isTRUE(p$dropContam)) step("Contaminants removed", contam == 0)
  min_on <- !isFALSE(p$minOn); group_on <- !isFALSE(p$groupOn)   # switchable (2026-12-09); settings saved before have them on
  if (min_on) step(sprintf("Measured in at least %s samples", p$minAll), cnt >= p$minAll)
  if (group_on) {
    frac_ok <- Reduce(`|`, lapply(groups, function(g) rowMeans(!is.na(X[, g$cols, drop = FALSE])) >= p$groupPct / 100))
    step(sprintf("Measured in at least %s%% of one group", p$groupPct), frac_ok)
  }
  mis_cut <- NULL
  if (isTRUE(p$misaligned)) {
    lv <- log2(X[!is.na(X)]); mis_cut <- trunc(2^(mean(lv) + p$misSD * sd(lv)))
    flagged <- Reduce(`|`, lapply(groups, function(g) { G <- X[, g$cols, drop = FALSE]; pct <- 100 * rowSums(is.na(G)) / length(g$cols)
      pct > p$misCut & pct < 100 & (row_means(G) >= mis_cut) %in% TRUE }))
    step(sprintf("Misaligned (a group > %s%% missing but intense)", p$misCut), !flagged)
    if (min_on) step(sprintf("Measured in at least %s samples (again)", p$minAll), cnt >= p$minAll)
  }
  if (isTRUE(p$cv)) { g <- Filter(function(g) g$name == p$cvGroup, groups)
    if (length(g)) { G <- X[, g[[1]]$cols, drop = FALSE]; k <- rowSums(!is.na(G))
      cv <- 100 * rowSds(G, na.rm = TRUE) / rowMeans(G, na.rm = TRUE)
      step(sprintf("%s CV below %s%%", g[[1]]$name, p$cvMax), k < 2 | (cv < p$cvMax) %in% TRUE) } }
  if (isTRUE(p$quality)) { bad <- quality_bad(X, keep, prot, p); ok <- rep(TRUE, n); ok[bad] <- FALSE
    step(sprintf("Precursor quality (share of its protein varies > %s%%)", p$qualSD), ok) }
  if (isTRUE(p$spqcRatio)) {
    sq <- unlist(lapply(Filter(function(g) g$spqc, groups), `[[`, "cols")); ot <- unlist(lapply(Filter(function(g) !g$spqc, groups), `[[`, "cols"))
    if (length(sq)) { a <- row_means(X[, sq, drop = FALSE]); b <- row_means(X[, ot, drop = FALSE]); acc <- a / b * 100
      flag <- a > p$spqcIntensity & (acc > 100 + p$spqcAcc | acc < 100 - p$spqcAcc)
      step(sprintf("SPQC within %s%% of the sample mean", p$spqcAcc), !(flag %in% TRUE)) }
  }
  list(X = X, keep = which(keep), steps = steps, noiseCut = noise_cut, noiseAuto = noise_auto, misCut = mis_cut)
}

# ---------------------------------------------------------------- normalization (pipeline/normalize.R, app sl)
lowess_fun <- function(x, y, f) { ok <- is.finite(x) & is.finite(y); if (sum(ok) < 50) return(function(z) rep(median(y[ok]), length(z)))
  lo <- stats::lowess(x[ok], y[ok], f = f, iter = 3, delta = 0.01 * diff(range(x[ok])))
  u <- !duplicated(lo$x); xs <- lo$x[u]; ys <- lo$y[u]
  function(z) { o <- stats::approx(xs, ys, xout = z, rule = 2)$y; o[is.na(z)] <- 0; o } }
off_medianratio <- function(R, iter = 3) { s <- rep(0, ncol(R))
  for (i in seq_len(iter)) { Rs <- shift_cols(R, s); r <- ref_profile(Rs); s <- s + center(apply(Rs - r, 2, median, na.rm = TRUE)) }
  center(s) }
norm_curve <- function(R, L, x_fit = NULL, x_app = NULL, f = 0.4, iter = 3) {
  s <- off_medianratio(R); R <- shift_cols(R, s); L <- shift_cols(L, s)
  for (i in seq_len(iter)) {
    r <- ref_profile(R); ra <- row_means(L)
    xf <- if (is.null(x_fit)) r else x_fit; xa <- if (is.null(x_app)) ra else x_app
    for (j in seq_len(ncol(R))) { g <- lowess_fun(xf, R[, j] - r, f); R[, j] <- R[, j] - g(xf); L[, j] <- L[, j] - g(xa) }
  }
  L }
norm_rlr <- function(R, L) {
  s <- off_medianratio(R); R <- shift_cols(R, s); L <- shift_cols(L, s); r <- ref_profile(R)
  for (j in seq_len(ncol(R))) { ok <- is.finite(r) & is.finite(R[, j])
    cf <- stats::coef(MASS::rlm(R[ok, j] ~ r[ok], maxit = 50)); L[, j] <- (L[, j] - cf[1]) / cf[2] }
  L }
norm_vsn <- function(R, L) {
  fit <- suppressMessages(vsn::vsn2(2^R, verbose = FALSE))
  out <- vsn::predict(fit, newdata = 2^L, log2scale = TRUE); out[is.na(L)] <- NA
  out - median(out, na.rm = TRUE) + median(L, na.rm = TRUE) }
norm_quantile <- function(R, L) {
  Q <- preprocessCore::normalize.quantiles(R)
  for (j in seq_len(ncol(L))) { ok <- !is.na(R[, j]); x <- sort(R[ok, j]); y <- sort(Q[ok, j])
    u <- !duplicated(x); x <- x[u]; y <- y[u]; z <- L[, j]
    o <- stats::approx(x, y, xout = z, rule = 2)$y
    lo <- !is.na(z) & z < x[1]; hi <- !is.na(z) & z > x[length(x)]
    o[lo] <- z[lo] + (y[1] - x[1]); o[hi] <- z[hi] + (y[length(y)] - x[length(x)]); L[, j] <- o }
  L }
tmm_factors <- function(R) { Y <- 2^R; Y[is.na(Y)] <- 0
  list(f = suppressMessages(edgeR::calcNormFactors(Y, method = "TMM", sumTrim = 0.1)), lib = colSums(Y)) }
col_off <- function(L0, L) apply(L0 - L, 2, median, na.rm = TRUE)

# L: the filtered log2 table; sub: its rows used to fit (the normalization subset); rt: per-row RT
qv_normalize <- function(method, L, sub, rt) {
  R <- L[sub, , drop = FALSE]; m <- ncol(L); off <- rep(0, m); L0 <- L
  if (method %in% c("none", "impute")) return(list(L = L, off = off))
  if (method %in% c("sl", "sltmm")) { T <- colSums(2^R, na.rm = TRUE); off <- log2(T / mean(T))
    if (method == "sl") return(list(L = shift_cols(L, off), off = off))
    # SL + TMM (user, 2026-12-09: both here, not TMM after imputation): TMM factors from the SL-scaled measured values of the subset
    f <- tmm_factors(shift_cols(R, off))$f; off <- off + log2(f)
    return(list(L = shift_cols(L, off), off = off, tmm = f)) }
  if (method == "median") { off <- center(colMedians(R, na.rm = TRUE)); return(list(L = shift_cols(L, off), off = off)) }
  if (method == "medianratio") { off <- off_medianratio(R); return(list(L = shift_cols(L, off), off = off)) }
  if (method == "tmm") { t <- tmm_factors(R); off <- center(log2(t$lib * t$f)); return(list(L = shift_cols(L, off), off = off)) }
  L <- switch(method,
    loess = norm_curve(R, L, f = 0.4),
    rlr = norm_rlr(R, L),
    vsn = norm_vsn(R, L),
    quantile = norm_quantile(R, L),
    rt = , rt_loess = {
      if (all(is.na(rt))) stop("RT normalization needs retention times (EG.ApexRT in the Spectronaut export).")
      Lr <- norm_curve(R, L, x_fit = rt[sub], x_app = rt, f = 0.1)
      no_rt <- is.na(rt) | rt <= 0; if (any(no_rt)) Lr[no_rt, ] <- shift_cols(L[no_rt, , drop = FALSE], off_medianratio(R))
      if (method == "rt_loess") Lr <- norm_curve(Lr[sub, , drop = FALSE], Lr, f = 0.4)
      Lr },
    stop("unknown normalization method: ", method))
  list(L = L, off = col_off(L0, L))
}

# ---------------------------------------------------------------- imputation
# app duke bins, from the filtered (unnormalized) table: per group, 20 bins of the row average with the mean row SD.
# App quirk kept: the SD is sqrt(SS / k) (its sd() ran after the average column was added), and one value gives SD 0.
duke_bins <- function(F) {
  k <- rowSums(!is.na(F)); avg <- row_means(F)
  sdv <- sqrt(rowSums((F - avg)^2, na.rm = TRUE) / k); sdv[k < 1] <- NA
  bin <- dplyr::ntile(avg, 20); ok <- !is.na(bin) & !is.na(sdv)
  B <- data.frame(min = tapply(avg[ok], bin[ok], min), sd = tapply(sdv[ok], bin[ok], mean))
  nb <- nrow(B); B$max <- c(B$min[-1], 100); B$min2 <- c(0, B$min[-1]); B
}

qv_impute <- function(p, L, F, groups) {
  out <- L; imp <- matrix(FALSE, nrow(L), ncol(L)); n <- nrow(L); m <- ncol(L)
  method <- p$method
  if (method %in% c("none", "limpa")) return(list(L = out, imp = imp))
  if (method %in% c("duke", "bottomx")) { set.seed(123); rand <- matrix(runif(n * m, -1, 1), n, m) }
  if (method == "duke") {
    for (g in groups) { cc <- g$cols; if (length(cc) < 2) next
      B <- duke_bins(F[, cc, drop = FALSE]); G <- out[, cc, drop = FALSE]
      na <- rowSums(is.na(G)); k <- length(cc) - na; av <- row_means(G)
      rows <- which(na > 0 & na <= length(cc) * (100 - p$missCut) / 100 & k > 0)
      b <- rep(NA_integer_, length(rows)); a <- av[rows]
      for (q in seq_len(nrow(B))) { s <- is.na(b) & B$min2[q] <= a & a <= B$max[q]; b[s] <- q }
      b[is.na(b)] <- nrow(B)
      for (jj in seq_along(cc)) { j <- cc[jj]; r <- rows[is.na(G[rows, jj])]
        if (length(r)) { out[r, j] <- av[r] + rand[r, j] * B$sd[b[match(r, rows)]]; imp[r, j] <- TRUE } }
    }
  }
  if (method %in% c("duke", "bottomx")) {
    all <- out[!is.na(out) & out > 0]; bin <- dplyr::ntile(all, 100); lo <- min(all[bin == 1]); hi <- max(all[bin == p$bottomX])
    k <- is.na(out); out[k] <- lo + abs(rand[k]) * (hi - lo); imp[k] <- TRUE
  } else if (method == "perseus") {
    set.seed(123)
    for (j in seq_len(m)) { v <- out[, j]; o <- v[!is.na(v)]; k <- is.na(v)
      out[k, j] <- rnorm(sum(k), mean(o) - p$shift * sd(o), p$width * sd(o)); imp[k, j] <- TRUE }
  } else if (method == "minprob") {
    set.seed(123); invisible(utils::capture.output(r <- imputeLCMD::impute.MinProb(out, q = 0.01, tune.sigma = 1)))
    imp <- is.na(out); out <- r
  } else if (method == "qrilc") {
    set.seed(123); r <- imputeLCMD::impute.QRILC(out, tune.sigma = 1)[[1]]; imp <- is.na(out); out <- r
  } else stop("unknown imputation method: ", method)
  list(L = out, imp = imp)
}

# ---------------------------------------------------------------- rollup (prot = protein index per row, 0-based as in the browser)
rollup_sum <- function(L, prot) { s <- rowsum(2^L, prot, na.rm = TRUE); k <- rowsum(1L * !is.na(L), prot); s[k == 0] <- NA; log2(s) }
qv_rollup <- function(p, L, prot, dp = NULL) {
  pid <- sort(unique(prot)); np <- as.integer(table(factor(prot, levels = pid))); m <- ncol(L); se <- NULL
  S <- if (p$method == "sum" || isTRUE(p$maxlfqScale)) rollup_sum(L, prot)[as.character(pid), , drop = FALSE] else NULL
  M <- switch(p$method,
    sum = S,
    maxlfq = {
      ok <- !is.na(L); ri <- row(L)[ok]
      nd <- list(protein_list = match(prot[ri], pid), sample_list = col(L)[ok], id = ri, quant = L[ok])
      invisible(utils::capture.output(E <- iq::fast_MaxLFQ(nd, row_names = pid, col_names = seq_len(m))$estimate))
      E <- E[as.character(pid), as.character(seq_len(m)), drop = FALSE]
      if (isTRUE(p$maxlfqScale)) { f <- log2(rowMeans(2^S, na.rm = TRUE) / rowMeans(2^E, na.rm = TRUE)); E <- E + f }
      E },
    topn = {
      rm <- rowMeans(L, na.rm = TRUE); rm[is.nan(rm)] <- -Inf
      o <- order(prot, -rm); rk <- ave(seq_along(o), prot[o], FUN = seq_along); top <- o[rk <= p$topn]
      X <- L[top, , drop = FALSE]; s <- rowsum(X, prot[top], na.rm = TRUE); k <- rowsum(1L * !is.na(X), prot[top])
      out <- s / k; out[k == 0] <- NA; out[as.character(pid), , drop = FALSE] },
    medpolish = {
      by <- split(seq_len(nrow(L)), factor(prot, levels = pid))
      t(vapply(by, function(ids) { X <- L[ids, , drop = FALSE]
        if (length(ids) == 1) return(X[1, ])
        mp <- stats::medpolish(X, na.rm = TRUE, trace.iter = FALSE, maxiter = 10, eps = 0.01)
        v <- mp$overall + mp$col; v[colSums(!is.na(X)) == 0] <- NA; v }, numeric(m))) },
    limpa = {
      if (is.null(dp)) dp <- limpa::dpc(L)
      Q <- limpa::dpcQuant(L, protein.id = as.character(prot), dpc = dp, verbose = FALSE)
      k <- match(as.character(pid), rownames(Q$E)); se <- Q$other$standard.error[k, , drop = FALSE]
      attr(se, "elist") <- Q[k, ]
      Q$E[k, , drop = FALSE] },
    stop("unknown rollup method: ", p$method))
  M <- unname(as.matrix(M))
  list(rows = pid, M = M, np = np, se = se)
}

# ---------------------------------------------------------------- statistics (2 groups; FC from linear means, the DPDP rule)
# cp: one comparison, list(num = group names, den = group names); several groups on one side are pooled (DPDP). Default: p$num v p$den
# tst: per row of R, 1 = tested (phospho files test only the phosphopeptides, DPDP's PTM rule: adj p over those only); NULL = all
qv_stats <- function(p, R, meas, groups, cp = list(num = list(p$num), den = list(p$den)), tst = NULL) {
  nn <- unlist(cp$num); dn <- unlist(cp$den)
  gN <- Filter(function(g) g$name %in% nn, groups); gD <- Filter(function(g) g$name %in% dn, groups)
  if (!length(gN) || !length(gD) || length(intersect(nn, dn))) return(NULL)
  nc <- unlist(lapply(gN, `[[`, "cols")); dc <- unlist(lapply(gD, `[[`, "cols")); M <- R$M
  lin_mean <- function(cc) rowMeans(2^M[, cc, drop = FALSE], na.rm = TRUE)
  ratio <- lin_mean(nc) / lin_mean(dc); fc <- ifelse(ratio >= 1, ratio, -1 / ratio)
  cvf <- function(cc) { X <- 2^M[, cc, drop = FALSE]; k <- rowSums(!is.na(X)); v <- 100 * rowSds(X, na.rm = TRUE) / rowMeans(X, na.rm = TRUE); v[k < 2] <- NA; v }
  mf <- pmax(rowMeans(meas[, nc, drop = FALSE]), rowMeans(meas[, dc, drop = FALSE]))
  A <- M[, dc, drop = FALSE]; B <- M[, nc, drop = FALSE]; na <- rowSums(!is.na(A)); nb <- rowSums(!is.na(B))
  test <- p$test
  if (test == "dpcde" && is.null(R$se)) test <- "moderated"
  if (test == "welch") {
    va <- rowVars(A, na.rm = TRUE) / na; vb <- rowVars(B, na.rm = TRUE) / nb
    t <- (rowMeans(B, na.rm = TRUE) - rowMeans(A, na.rm = TRUE)) / sqrt(va + vb)
    df <- (va + vb)^2 / (va^2 / (na - 1) + vb^2 / (nb - 1))
    pv <- 2 * pt(-abs(t), df); pv[na < 2 | nb < 2 | !(va + vb > 0)] <- NA
  } else {
    f <- factor(c(rep("D", length(dc)), rep("N", length(nc))), levels = c("D", "N")); design <- stats::model.matrix(~f)
    if (test == "dpcde") { Q <- attr(R$se, "elist"); fit <- limpa::dpcDE(Q[, c(dc, nc)], design, plot = FALSE); if (is.null(fit$t)) fit <- limma::eBayes(fit) }
    else fit <- suppressWarnings(limma::eBayes(limma::lmFit(M[, c(dc, nc)], design)))
    pv <- unname(fit$p.value[, 2])
  }
  if (!is.null(tst)) pv[tst != 1] <- NA
  padj <- stats::p.adjust(pv, "BH")
  keep_mf <- mf >= p$mf; if (!is.null(tst)) keep_mf <- keep_mf & tst %in% 1; pp <- if (isTRUE(p$adj)) padj else pv
  sig <- keep_mf & (pp <= p$p) %in% TRUE
  call <- integer(length(fc)); call[sig & fc >= p$fc] <- 1L; call[sig & fc <= -p$fc] <- -1L
  sa <- keep_mf & (padj <= p$p) %in% TRUE & abs(fc) >= p$fc
  list(num = paste(vapply(gN, `[[`, "", "name"), collapse = "+"), den = paste(vapply(gD, `[[`, "", "name"), collapse = "+"), test = test, fc = fc, p = pv, padj = padj, mf = mf, keepMF = keep_mf, call = call,
       up = sum(call == 1), down = sum(call == -1), upA = sum(sa & fc > 0), downA = sum(sa & fc < 0), cvN = cvf(nc), cvD = cvf(dc), tested = sum(keep_mf))
}

# ---------------------------------------------------------------- the chain, with a small cache per stage (6 entries: A/B and "compare all" stay cached)
QV_CACHE <- new.env()
cached <- function(stage, key, fn) {
  c <- QV_CACHE[[stage]]; if (is.null(c)) c <- list()
  hit <- which(vapply(c, function(e) identical(e$key, key), TRUE))
  if (length(hit)) { e <- c[[hit[1]]]; QV_CACHE[[stage]] <- c(list(e), c[-hit[1]]); return(e$val) }
  val <- fn(); QV_CACHE[[stage]] <- head(c(list(list(key = key, val = val)), c), 6); val
}
qv_clear_cache <- function() rm(list = ls(QV_CACHE), envir = QV_CACHE)
js <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA, null = "null"))

# inp: list(Q n x m linear, groups = list(list(name, spqc, cols 1-based)), prot 0-based, rt, normSubsets (list of 0/1), contam, version)
qv_run <- function(inp, P) {
  tm <- list(); t0 <- Sys.time(); lap <- function(nm) { t1 <- Sys.time(); tm[[nm]] <<- as.numeric(t1 - t0, units = "secs") * 1000; t0 <<- t1 }
  groups <- inp$groups
  kF <- js(list(inp$id, P$filter)); kN <- paste0(kF, js(P$norm))
  FF <- cached("filter", kF, function() { F <- qv_filter(P$filter, inp$Q, groups, inp$contam, inp$prot)
    list(F = F, keep = F$keep, Lf = log2(F$X[F$keep, , drop = FALSE])) })
  F <- FF$F; keep <- FF$keep; Lf <- FF$Lf; lap("filter")
  ns <- inp$normSubsets[[P$norm$subset]]
  sub <- if (is.null(ns)) seq_along(keep) else which(ns[keep] == 1)
  if (length(sub) < 20) sub <- seq_along(keep)
  N <- cached("norm", kN, function() qv_normalize(P$norm$method, Lf, sub, inp$rt[keep])); lap("norm")
  kI <- paste0(kN, js(P$impute)); kR <- paste0(kI, js(P$rollup))
  IT <- cached("impute", kI, function() {
    list(I = qv_impute(P$impute, N$L, Lf, groups)) })
  I <- IT$I; lap("impute")
  RR <- cached("rollup", kR, function() {
    protK <- inp$prot[keep]
    dp <- if (P$rollup$method == "limpa") limpa::dpc(I$L) else NULL
    R <- qv_rollup(P$rollup, I$L, protK, dp)
    meas <- rowsum(1L * !is.na(Lf), protK)[as.character(R$rows), , drop = FALSE] > 0
    list(R = R, meas = unname(meas), dpc = if (is.null(dp)) NULL else unname(dp$dpc)) })
  R <- RR$R; lap("rollup")
  ng <- Filter(function(g) !g$spqc, groups)
  tst <- if (length(inp$test)) inp$test[R$rows + 1] else NULL
  S <- qv_stats(P$stats, R, RR$meas, ng, tst = tst)   # the preview comparison (Process)
  CS <- lapply(P$stats$comps, function(cp) qv_stats(P$stats, R, RR$meas, ng, cp, tst)); lap("stats")   # Compare: every comparison
  list(keep = keep, steps = F$steps, noiseCut = F$noiseCut, noiseAuto = F$noiseAuto, misCut = F$misCut, Lf = Lf, Ln = N$L, Li = I$L,
       imp = I$imp, off = N$off, tmm = N$tmm, tmmIn = TRUE, nSubset = length(sub), prot = R, meas = RR$meas, dpc = RR$dpc, stats = S, comps = CS, t = tm)
}
