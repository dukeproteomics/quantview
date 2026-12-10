# QuantView Phospho (user, 2026-12-10: "build the phospho step like DPDP"): DPDP's Step 12, copied from the DPDP pipeline (never
# edited there): pipeline/phospho_motifs.R (UniProt sequences, site windows, enrichment logos, motif-x), pipeline/steps/12_phospho.R
# + options/12_phospho.R (the analysis, chosen with the user on 2026-11-13) and pipeline/kinase_library_run.py (engine/).
#
# DPDP runs Step 12 on its Peptide-output stats. QuantView does the same: in phospho files (localization columns) its rows are peptides
# (protein group + modified sequence; summed precursors or limpa, as DPDP for PTM runs) and Compare tests only the phosphopeptides
# (DPDP 10_stats PTM rule: adj p over the PTM peptides only), so the page sends each comparison's tested phosphopeptides with their
# localization per site (DPDP app localize_summary / rollup_local: per site the highest probability over runs and precursors). Each
# site is judged on its own (user, 2026-12-10): a site at or above the cutoff counts even when another site of its peptide does not
# (the DPDP app kept only peptides whose every site passed, Local2 = "Y", and so lost the good sites of partly localized peptides).
# Then, per comparison, Up and Down sites against the tested sites: Kinase Library kinase enrichment, enrichment logos, motif-x.
# Only UniProt accessions go to rest.uniprot.org (sequences, cached); the Kinase Library runs locally. Background job (server.R).

AA20 <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]

# ---------------------------------------------------------------- copied from pipeline/phospho_motifs.R
# UniProt sequences by accession (rest.uniprot.org, batches of 400), cached in a FASTA file. Returns a named character vector.
uniprot_sequences <- function(accessions, cache) {
  have <- if (file.exists(cache)) read_fasta(cache) else character(0)
  need <- setdiff(unique(accessions[!is.na(accessions) & nzchar(accessions)]), names(have))
  for (b in split(need, ceiling(seq_along(need) / 400))) {
    url <- paste0("https://rest.uniprot.org/uniprotkb/accessions?format=fasta&size=500&accessions=", paste(b, collapse = ","))
    r <- NULL
    for (k in 1:3) { r <- tryCatch(httr::GET(url, httr::timeout(120)), error = function(e) NULL); if (!is.null(r) && httr::status_code(r) == 200) break; Sys.sleep(3 * k) }
    if (is.null(r) || httr::status_code(r) != 200) stop("UniProt request failed (", if (is.null(r)) "no answer" else httr::status_code(r), ")", call. = FALSE)
    cat(httr::content(r, "text", encoding = "UTF-8"), file = cache, append = TRUE)
    Sys.sleep(0.5)
  }
  read_fasta(cache)
}
read_fasta <- function(f) {
  l <- readLines(f, warn = FALSE); h <- grepl("^>", l)
  if (!any(h)) return(character(0))
  acc <- sub("^>[a-z]+\\|([^|]+)\\|.*", "\\1", l[h]); id <- cumsum(h)
  sq <- tapply(l[!h], id[!h], paste, collapse = "")
  s <- setNames(as.character(sq[as.character(seq_along(acc))]), acc); s[!duplicated(names(s)) & !is.na(s)]
}

# 15-mer window, site in lower case, '_' past the ends; NA when the sequence is missing or the residue doesn't match
site_window <- function(seq, pos, residue, flank = 7) {
  vapply(seq_along(pos), function(i) { s <- seq[i]
    if (is.na(s) || pos[i] > nchar(s) || substr(s, pos[i], pos[i]) != residue[i]) return(NA_character_)
    w <- vapply((pos[i] - flank):(pos[i] + flank), function(j) if (j < 1 || j > nchar(s)) "_" else substr(s, j, j), "")
    w[flank + 1] <- tolower(w[flank + 1]); paste(w, collapse = "") }, "")
}

# Enrichment logo (pLogo-style, O'Shea et al. 2013): for each position and residue, the binomial significance of its count in the
# foreground given its frequency in the background; + over-represented, - under-represented (log10). Bonferroni line returned.
logo_stats <- function(fg, bg, flank = 7) {
  pos <- setdiff(seq_len(2 * flank + 1), flank + 1)
  M <- matrix(0, length(AA20), length(pos), dimnames = list(AA20, as.character(pos - flank - 1)))
  F <- M
  if (length(fg) < 3 || length(bg) < 10) return(NULL)
  for (j in seq_along(pos)) {
    a <- toupper(substr(fg, pos[j], pos[j])); b <- toupper(substr(bg, pos[j], pos[j]))
    for (r in AA20) { k <- sum(a == r); n <- length(a); q <- (sum(b == r) + 0.5) / (length(b) + 1)
      F[r, j] <- k / n
      up <- pbinom(k - 1, n, q, lower.tail = FALSE); dn <- pbinom(k, n, q)
      M[r, j] <- if (k / n >= q) -log10(max(up, 1e-300)) else log10(max(dn, 1e-300)) }
  }
  list(score = unname(round(M, 2)), freq = unname(round(F, 3)), positions = as.integer(colnames(M)), residues = AA20, n_fg = length(fg), n_bg = length(bg),
       threshold = round(-log10(0.05 / (length(AA20) * length(pos))), 2))
}

# motif-x (Schwartz & Gygi, Nat Biotechnol 2005), re-implemented: iteratively fix the position/residue pair whose count in the
# foreground is the least likely under the background frequency (binomial), while p < sig and the count >= min_occ; the fixed
# pattern is a motif; remove its matches from both sets and search again. Foreground / background: windows with the same central
# residue. Returns motifs with their counts and fold increase.
motif_x <- function(fg, bg, central, min_occ = 20, sig = 1e-6, flank = 7, max_motifs = 25) {
  up <- function(x) toupper(x)
  fg <- up(fg[substr(up(fg), flank + 1, flank + 1) == central]); bg <- up(bg[substr(up(bg), flank + 1, flank + 1) == central])
  n_fg0 <- length(fg); n_bg0 <- length(bg); out <- list()
  if (n_fg0 < min_occ || n_bg0 < 10) return(data.frame())
  chars <- function(s, j) substr(s, j, j)
  pos <- setdiff(seq_len(2 * flank + 1), flank + 1)
  while (length(fg) >= min_occ && length(out) < max_motifs) {
    fixed <- list(); f <- fg; b <- bg; score <- 0
    repeat {
      best <- NULL
      for (j in setdiff(pos, as.integer(names(fixed)))) {
        a <- chars(f, j); bb <- chars(b, j); ta <- table(a); tb <- table(bb)
        for (r in intersect(names(ta), AA20)) { k <- ta[[r]]; if (k < min_occ) next
          q <- (if (r %in% names(tb)) tb[[r]] else 0) / length(b); if (q <= 0) q <- 0.5 / length(b)
          pv <- pbinom(k - 1, length(f), q, lower.tail = FALSE)
          if (pv < sig && (is.null(best) || pv < best$p)) best <- list(j = j, r = r, p = pv) }
      }
      if (is.null(best)) break
      fixed[[as.character(best$j)]] <- best$r; score <- score - log10(max(best$p, 1e-16))
      f <- f[chars(f, best$j) == best$r]; b <- b[chars(b, best$j) == best$r]
      if (length(f) < min_occ) break
    }
    if (!length(fixed)) break
    m <- rep(".", 2 * flank + 1); m[flank + 1] <- tolower(central); for (j in names(fixed)) m[as.integer(j)] <- fixed[[j]]
    pat <- paste(m, collapse = ""); rx <- gsub("\\.", ".", toupper(pat))
    in_f <- grepl(paste0("^", rx, "$"), fg); in_b <- grepl(paste0("^", rx, "$"), bg)
    out[[length(out) + 1]] <- data.frame(motif = sub("^\\.+", "", sub("\\.+$", "", pat)), window = pat, score = round(score, 1),
      fg_matches = sum(in_f), fg_size = length(fg), bg_matches = sum(in_b), bg_size = length(bg),
      fold = round((sum(in_f) / length(fg)) / max(sum(in_b) / length(bg), 1e-9), 2), stringsAsFactors = FALSE)
    fg <- fg[!in_f]; bg <- bg[!in_b]
  }
  if (length(out)) do.call(rbind, out) else data.frame()
}

# The Python that has kinase_library: QUANTVIEW_KL_PYTHON, DPDP_KL_PYTHON, the DPDP web app's venv, or the repo's .venv-kl
# (python3 -m venv .venv-kl && .venv-kl/bin/pip install kinase-library)
kl_python <- function(root) {
  cand <- c(Sys.getenv("QUANTVIEW_KL_PYTHON"), Sys.getenv("DPDP_KL_PYTHON"), file.path(root, ".venv-kl", "bin", "python"), "/srv/dpdp/venv/bin/python")
  for (py in cand[nzchar(cand) & file.exists(cand)])
    if (identical(suppressWarnings(system2(py, c("-c", shQuote("import kinase_library")), stdout = FALSE, stderr = FALSE)), 0L)) return(py)
  NA_character_
}

# ---------------------------------------------------------------- sites of the tested phosphopeptides
# In phospho files QuantView's rows are peptides (protein group + modified sequence) and Compare tests only the phosphopeptides (the
# chain: summed precursors or limpa, DPDP's Peptide output for PTM runs), so the page sends each comparison's tested phosphopeptides.
# One row per site (DPDP phospho_sites): a site on several peptides takes the most significant one.
phospho_sites <- function(pep, cp, s) {
  pr <- match(as.integer(cp$rows), as.integer(pep$id)); fc <- as.numeric(cp$fc); p <- as.numeric(cp$p); padj <- as.numeric(cp$padj)
  call <- if (identical(s$hits, "custom")) { pv <- if (identical(s$pType, "raw")) p else padj
    ifelse(!is.na(pv) & pv <= s$pCut & fc >= s$fcCut, 1L, ifelse(!is.na(pv) & pv <= s$pCut & fc <= -s$fcCut, -1L, 0L)) } else as.integer(cp$call)
  ok <- which(!is.na(pr) & nzchar(pep$site[pr]))
  locs <- strsplit(pep$site[pr[ok]], ",", fixed = TRUE); n <- lengths(locs)
  lp <- strsplit(as.character(pep$lp[pr[ok]]), ",", fixed = TRUE)
  lp <- unlist(Map(function(a, k) { x <- suppressWarnings(as.numeric(a)); if (length(x) != k) rep(NA_real_, k) else x }, lp, n))
  d <- data.frame(k = rep(ok, n), site = unlist(locs), loc = lp, stringsAsFactors = FALSE)
  d <- d[grepl("^[STY][0-9]+$", d$site), , drop = FALSE]
  if (isTRUE(s$localized)) d <- d[!is.na(d$loc) & d$loc >= s$locMin, , drop = FALSE]
  n_loc <- length(unique(d$k))   # tested phosphopeptides with at least one site kept (before one row per site)
  r <- pr[d$k]; d$acc <- pep$acc[r]; d$gene <- pep$gene[r]; d$pi <- pep$id[r]
  d$fc <- fc[d$k]; d$p <- p[d$k]; d$padj <- padj[d$k]; d$call <- call[d$k]
  d$residue <- substr(d$site, 1, 1); d$pos <- as.integer(substring(d$site, 2)); d$key <- paste(d$acc, d$site)
  cnt <- table(d$key)
  d <- d[order(is.na(d$p), d$p), , drop = FALSE]; d <- d[!duplicated(d$key), , drop = FALSE]
  d$peptides <- as.integer(cnt[d$key])
  list(sites = d, call = call, localized = n_loc, tested = length(pr), up = sum(call > 0), down = sum(call < 0))
}

qv_phospho <- function(q, cache_dir, prog = function(msg) cat(msg, "\n")) {
  s <- q$settings; t0 <- Sys.time()
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  py <- kl_python(q$root)
  if (is.na(py)) stop("The kinase-library Python package was not found: python3 -m venv .venv-kl && .venv-kl/bin/pip install kinase-library (in ", q$root, "), or set QUANTVIEW_KL_PYTHON.")
  pep <- q$peps
  prog(sprintf("%d tested phosphopeptides, %d comparison%s", length(pep$id), length(q$comps), if (length(q$comps) == 1) "" else "s"))
  SS <- lapply(q$comps, function(cp) { x <- phospho_sites(pep, cp, s); x$name <- cp$name; x })
  acc <- unique(unlist(lapply(SS, function(x) x$sites$acc)))
  prog(sprintf("Sites: %s; sequences of %d proteins from UniProt (cached)", paste(vapply(SS, function(x) nrow(x$sites), 1L), collapse = " / "), length(acc)))
  seqs <- uniprot_sequences(acc, file.path(cache_dir, "uniprot.fasta"))
  for (k in seq_along(SS)) { d <- SS[[k]]$sites; d$window <- site_window(unname(seqs[d$acc]), d$pos, d$residue); SS[[k]]$sites <- d }
  tot <- sum(vapply(SS, function(x) nrow(x$sites), 1L)); miss <- sum(vapply(SS, function(x) sum(is.na(x$sites$window)), 1L))
  prog(sprintf("Windows: %d of %d sites (%d without a matching UniProt sequence)", tot - miss, tot, miss))

  # Kinase Library (Python, local)
  tab <- do.call(rbind, lapply(SS, function(x) { d <- x$sites[!is.na(x$sites$window), ]
    data.frame(comp = rep(x$name, nrow(d)), site = d$key, window = d$window, label = d$call) }))
  f_in <- tempfile("qv_kl_", fileext = ".tsv"); f_out <- sub("\\.tsv$", ".json", f_in)
  write.table(tab, f_in, sep = "\t", quote = FALSE, row.names = FALSE)
  prog(sprintf("Kinase Library: scoring %d unique windows against every kinase (a minute or two)", length(unique(tab$window))))
  out <- system2(py, c(file.path(q$here, "kinase_library_run.py"), "--sites", f_in, "--out", f_out, "--rank", s$klRank), stdout = TRUE, stderr = TRUE)
  if (!file.exists(f_out)) stop("Kinase Library failed:\n", paste(tail(out, 15), collapse = "\n"))
  KL <- jsonlite::fromJSON(f_out, simplifyVector = FALSE); unlink(c(f_in, f_out))
  kin <- unlist(KL$kinases)

  comps <- lapply(SS, function(x) {
    d <- x$sites; w <- d[!is.na(d$window), , drop = FALSE]; bg <- w$window; nm <- x$name
    prog(sprintf("%s: %d sites (%d Up, %d Down): logos and motif-x", nm, nrow(w), sum(w$call > 0), sum(w$call < 0)))
    per_dir <- lapply(c(up = 1L, down = -1L), function(dirn) {
      fg <- w$window[w$call == dirn]
      st_fg <- fg[toupper(substr(fg, 8, 8)) %in% c("S", "T")]; st_bg <- bg[toupper(substr(bg, 8, 8)) %in% c("S", "T")]
      motifs <- do.call(rbind, lapply(c("S", "T", "Y"), function(cr) { m <- motif_x(fg, bg, cr, s$motifMin, s$motifSig); if (NROW(m)) cbind(central = cr, m) else NULL }))
      list(n = sum(w$call == dirn), logo = logo_stats(st_fg, st_bg), motifs = if (is.null(motifs)) list() else motifs)
    })
    top <- KL$top_kinases
    W <- toupper(w$window)
    w$top <- vapply(W, function(z) { t <- top[[z]]; if (is.null(t)) "" else paste(vapply(t, function(k) sprintf("%s (%s)", k[[1]], k[[2]]), ""), collapse = ", ") }, "", USE.NAMES = FALSE)
    w$kin <- vapply(W, function(z) { t <- KL$site_kinases[[z]]; if (is.null(t)) "" else paste(unlist(t), collapse = ",") }, "", USE.NAMES = FALSE)
    w <- w[order(w$call == 0, w$p), , drop = FALSE]
    list(name = nm, tested = x$tested, localized = x$localized, sites = nrow(d), with_window = nrow(w), up = per_dir$up, down = per_dir$down,
         kinases = KL$comparisons[[nm]], peptides = list(up = x$up, down = x$down),
         site_table = list(acc = w$acc, gene = w$gene, pi = w$pi, site = w$site, loc = signif(w$loc, 3), window = w$window, fc = signif(w$fc, 4), p = signif(w$p, 3), padj = signif(w$padj, 3),
                           call = w$call, peptides = w$peptides, top = w$top, kin = w$kin))
  })
  list(made = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), seconds = round(as.numeric(Sys.time() - t0, units = "secs")),
       settings = s, kinase_library = list(version = KL$version, rank = KL$rank, method = KL$method), kinases = kin, n_peptides = length(pep$id),
       windows = list(sites = tot, with_window = tot - miss), comps = comps)
}
