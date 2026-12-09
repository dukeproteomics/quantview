# Copied from the DPDP pipeline (Claude_Shiny/pipeline/samplesheet.R, 2026-12-09): the Step 0 draft, checks and writer, used by
# the New Experiment page, step 3 (engine/start.R). Not edited from here in DPDP: tell the user when a fix here also applies there.
# Draft sample sheet (design file) from the PAMLIMS order export and the search report's run names (step 00_samplesheet).
#
# PAMLIMS export: order_<order>_sample_details.xlsx, one sheet ("Solution / Gel-band / Cell-pellet sample properties"):
#   a header block (Order ID, Project group number, Customer, Principal investigator), then a table whose header row starts
#   with "ID | Name", ending at "[end samples]". Other columns (Notes, Solvent, Volume, ...) depend on the sample type.
# Report: Spectronaut precursor export (.tsv; runs from the "[n] <run>.htrms.<field>" columns, in Load's column order) or a
#   DIA-NN report.parquet (Run column).
# The sheet Load reads: SampleList with Set, Raw_Order, Replicate, QC Spike Level, ID, Label, Group.
#
# Three orders (user, 2026-12-08):
#   - Raw_Order: the run's column position in the report. Load and the app map each row to its data column with it. It is not
#     the acquisition order (acquisition is randomized; Spectronaut often lists the runs in LIMS order, but not always).
#   - ID order: the LIMS order (the sample owner's listing, in numerical ID order). Spike levels alternate in ID order (per
#     sample: repeat injections keep their sample's level); replicates are numbered in ID order within each group.
#   - Row order: how the analysis organizes the samples: groups in blocks (default group order = first appearance in ID order),
#     ID order within a group, SPQC always last.

SS_COLS <- c("Set", "Raw_Order", "Replicate", "QC Spike Level", "ID", "Label", "Group")
SPQC_RE <- "spqc|pool|^qc$|^qc[ _-]"

ss_read_lims <- function(path) {
  sh <- readxl::excel_sheets(path)[1]
  d <- as.data.frame(suppressMessages(readxl::read_excel(path, sh, col_names = FALSE, col_types = "text")))
  key <- function(k) { i <- which(trimws(d[[1]]) == k)[1]; if (is.na(i) || ncol(d) < 2) NA_character_ else trimws(d[i, 2]) }
  h <- which(trimws(d[[1]]) == "ID" & trimws(d[[2]]) == "Name")
  if (!length(h)) stop("No 'ID | Name' sample table in ", basename(path), " (is this a PAMLIMS sample details export?)", call. = FALSE)
  h <- h[length(h)]
  e <- which(trimws(d[[1]]) == "[end samples]"); e <- e[e > h]
  last <- if (length(e)) e[1] - 1 else nrow(d)
  t <- d[seq(h + 1, length.out = max(0, last - h)), , drop = FALSE]
  names(t) <- make.unique(ifelse(is.na(unlist(d[h, ])), paste0("col", seq_len(ncol(d))), trimws(unlist(d[h, ]))))
  t <- t[!is.na(t$ID) & nzchar(trimws(t$ID)), colSums(!is.na(t)) > 0, drop = FALSE]
  t[] <- lapply(t, function(x) trimws(as.character(x)))
  is_spqc <- grepl(SPQC_RE, t$Name, ignore.case = TRUE)
  list(file = path, sheet = sh, order_id = key("Order ID"), project = key("Project group number"),
       customer = key("Customer"), pi = key("Principal investigator"), samples = t, spqc_ids = t$ID[is_spqc])
}

# Run names in the order Load matches them to the design's Raw_Order.
ss_report_runs <- function(path) {
  if (grepl("\\.parquet$", path, ignore.case = TRUE)) {
    r <- unique(as.character(arrow::read_parquet(path, col_select = "Run")$Run))
    return(sort(r))   # Load (diann.R) puts the runs in design order, so any order works; sorted by name
  }
  hdr <- names(data.table::fread(path, sep = "\t", nrows = 0))
  q <- grep("EG.TotalQuantity|PG.Quantity", hdr, value = TRUE)
  if (!length(q)) stop("No run columns (EG.TotalQuantity / PG.Quantity) in ", basename(path), call. = FALSE)
  unique(sub("^\\[[0-9]+\\] *", "", sub("\\.(htrms|raw|d|wiff)\\..*$|\\.(EG|PG)\\..*$", "", q)))
}

# Project number from the report: a 4-5 digit "_"-separated token that is in every run name (ID152270_01_SPD30_OA10034_11504_092226
# -> 11504; dates are 6 digits) and/or in the report file name (20261106_092549_11504_Uezu_092426_Report.tsv). Returns the
# candidates: one = found; none or several = ask the analyst (--project).
ss_project_from_report <- function(data_file, runs) {
  tok <- function(x) { t <- strsplit(x, "[_.]")[[1]]; unique(t[grepl("^[0-9]{4,5}$", t)]) }
  in_runs <- if (length(runs)) Reduce(intersect, lapply(sub("^ID", "", runs), tok)) else character(0)
  in_runs <- setdiff(in_runs, vapply(lapply(runs, ss_parse_run), function(p) p$id %||% "", ""))   # not a sample ID
  in_file <- tok(sub("\\.[A-Za-z]+$", "", basename(data_file)))
  both <- intersect(in_runs, in_file)
  if (length(both)) both else if (length(in_runs)) in_runs else in_file
}

# ID152270_01_SPD30_... -> id 152270, injection 1. spqc_01_SPD30_... -> text id "spqc_01" (kept as written), injection 1.
ss_parse_run <- function(run) {
  m <- regmatches(run, regexec("^(?:ID)?([0-9]{4,})_([0-9]+)(?:_|$)", run, ignore.case = TRUE, perl = TRUE))[[1]]
  if (length(m)) return(list(kind = "numeric", id = m[2], inj = as.integer(m[3]), token = paste0(m[2], "_", m[3])))
  m <- regmatches(run, regexec("^([A-Za-z][A-Za-z0-9-]*)_([0-9]+)(?:_|$)", run, perl = TRUE))[[1]]
  if (length(m)) return(list(kind = "text", id = m[2], inj = as.integer(m[3]), token = paste0(m[2], "_", m[3])))
  list(kind = "unknown", id = NA_character_, inj = NA_integer_, token = NA_character_)
}

ss_clean_group <- function(x) { x <- gsub("[^A-Za-z0-9_]+", "_", x); gsub("^_+|_+$", "", gsub("_+", "_", x)) }

# Groups from one LIMS column: "<group><sep><n>" (DMSO_1, A1, 9-14_51-1) or repeated values (WT, WT, KO).
# Usable when it gives >= 2 groups and every group has >= 2 samples. Returns NULL otherwise.
ss_groups_from <- function(v) {
  v <- trimws(v); if (!length(v) || any(is.na(v) | !nzchar(v))) return(NULL)
  ok <- function(g) length(unique(g)) >= 2 && all(table(g) >= 2) && all(nzchar(g))
  if (all(grepl("[0-9]+$", v))) {
    g <- ss_clean_group(sub("[ _.-]*[0-9]+$", "", v))
    if (ok(g)) return(list(group = g, rule = "name without its trailing number"))
  }
  g <- ss_clean_group(v)
  if (ok(g)) return(list(group = g, rule = "repeated values"))
  NULL
}

# Draft: one row per run. Returns rows (data.frame), the grouping candidates and the checks.
ss_draft <- function(lims, runs, spike = c("standard", "none")) {
  spike <- match.arg(spike)
  s <- lims$samples
  pr <- lapply(runs, ss_parse_run)
  kind <- vapply(pr, `[[`, "", "kind"); rid <- vapply(pr, `[[`, "", "id"); inj <- vapply(pr, `[[`, 0L, "inj")
  tok <- vapply(pr, `[[`, "", "token")
  li <- match(rid, s$ID)
  is_spqc <- rid %in% lims$spqc_ids | (kind == "text" & grepl(SPQC_RE, rid, ignore.case = TRUE))
  sample_ids <- setdiff(s$ID, lims$spqc_ids)
  # a numeric ID that is not in the order: a pooled QC given a new ID (SPQC guess), flagged
  new_id <- kind == "numeric" & is.na(li) & !is_spqc
  is_spqc <- is_spqc | new_id
  n_inj <- table(rid)[rid]
  id <- ifelse(kind == "text", tok, ifelse(n_inj > 1, paste0(rid, "_", inj), rid))
  id[kind == "unknown"] <- runs[kind == "unknown"]
  # grouping candidates from the LIMS text columns (samples only, not SPQC)
  cand_cols <- intersect(c("Name", "Notes"), names(s))   # the customer's own columns (not Solvent, Volume, ...)
  sm <- s[!s$ID %in% lims$spqc_ids, , drop = FALSE]
  cands <- list()
  for (cc in cand_cols) { g <- ss_groups_from(sm[[cc]]); if (!is.null(g)) cands[[cc]] <- c(g, list(n = length(unique(g$group)))) }
  pick <- if (length(cands)) names(cands)[order(-vapply(cands, `[[`, 0, "n"), match(names(cands), c("Name", "Notes", names(cands))))][1] else ""
  grp_of <- function(col) { if (!nzchar(col)) return(rep("", length(runs))); g <- setNames(cands[[col]]$group, sm$ID); out <- unname(g[rid]); out[is.na(out)] <- ""; out }
  group <- grp_of(pick); group[is_spqc] <- "SPQC"
  rows <- data.frame(Set = 1L, Raw_Order = seq_along(runs), Replicate = NA_integer_, `QC Spike Level` = NA_real_, ID = id,
                     Label = "", Group = group, run = runs, lims_name = s$Name[li] %||% NA, check.names = FALSE, stringsAsFactors = FALSE)
  rows$lims_name <- ifelse(is.na(li), "", s$Name[li])
  rows$lims_notes <- if ("Notes" %in% names(s)) ifelse(is.na(li), "", ifelse(is.na(s$Notes[li]), "", s$Notes[li])) else ""
  rows$spqc <- is_spqc
  rows$lims_pos <- li                  # position in the LIMS list (NA: not in the order)
  rows$sample <- rid                   # one sample, possibly injected more than once
  rows$inj <- inj
  o <- order(is.na(li), li, suppressWarnings(as.numeric(rid)), rid, inj)
  rows$id_order <- NA_integer_; rows$id_order[o] <- seq_along(o)
  rows <- ss_number(rows)
  rows[["QC Spike Level"]] <- ss_spike(rows, spike)
  rows <- ss_sort(rows)
  notes <- character(0)
  missing <- setdiff(sample_ids, rid)
  if (length(missing)) notes <- c(notes, sprintf("In the order but no run in the report: %s (a failed or skipped sample?)", paste(missing, collapse = ", ")))
  if (any(new_id)) notes <- c(notes, sprintf("Runs with an ID that is not in the order, taken as SPQC: %s. Check them.", paste(unique(rid[new_id]), collapse = ", ")))
  if (any(kind == "unknown")) notes <- c(notes, sprintf("Run names without an ID at the start (ID kept as the run name): %s", paste(runs[kind == "unknown"], collapse = ", ")))
  rep_inj <- unique(rid[!is_spqc & n_inj > 1])
  if (length(rep_inj)) notes <- c(notes, sprintf("A sample is injected once, but these have more than one run: %s. Check the run names (a mistyped ID, or an SPQC named with a sample ID?) or take the extra run out of the report.", paste(rep_inj, collapse = ", ")))
  if (!nzchar(pick)) notes <- c(notes, "The LIMS names and notes don't give groups: type the groups in the table (e.g. from the customer's email).")
  sp_norun <- setdiff(lims$spqc_ids, rid)
  if (length(sp_norun) && any(rows$spqc)) notes <- c(notes, sprintf("The order's spqc ID %s has no runs; the SPQC runs are named %s.", paste(sp_norun, collapse = ", "), paste(unique(rows$ID[rows$spqc]), collapse = ", ")))
  if (length(sp_norun) && !any(rows$spqc)) notes <- c(notes, sprintf("The order's spqc ID %s has no runs and no SPQC run was found.", paste(sp_norun, collapse = ", ")))
  if (any(rows$spqc) && !length(lims$spqc_ids)) notes <- c(notes, "The order has no spqc row; SPQC runs were recognised from their run names or IDs.")
  list(rows = rows, candidates = lapply(cands, function(x) list(rule = x$rule, n = x$n, group = setNames(as.list(x$group), sm$ID))),
       group_from = pick, notes = notes)
}

# LIMS-only preview (no report yet): one row per LIMS sample in ID order, as if each had one run (SPQC: one row; its
# injections are only known from the report). Raw_Order and run names are left empty; only group problems are reported.
ss_preview <- function(lims, spike = "standard") {
  ids <- lims$samples$ID
  fake <- paste0(ifelse(grepl("^[0-9]{4,}$", ids), paste0("ID", ids), ids), "_01_lims_preview")
  dr <- ss_draft(lims, fake, spike)
  probs <- ss_validate(dr$rows, fake)
  dr$problems <- grep("^(No group|Groups with one|Group names|Duplicate labels)", probs, value = TRUE)
  dr$rows$Raw_Order <- NA_integer_; dr$rows$run <- ""
  dr$notes <- c(dr$notes, if (length(lims$spqc_ids)) sprintf("SPQC %s: one row here; the report gives its injections (%s_1, %s_2 ...).", paste(lims$spqc_ids, collapse = ", "), lims$spqc_ids[1], lims$spqc_ids[1])
                         else "The order has no spqc row: an SPQC is usually added (check with the lab).")
  dr
}

# Replicate = 1..n within each group in ID order; Label = Group_Replicate (SPQC_1, ...).
ss_number <- function(rows) {
  o <- order(rows$id_order); r <- rows[o, ]
  r$Replicate <- ave(seq_len(nrow(r)), r$Group, FUN = seq_along)
  r$Label <- ifelse(nzchar(r$Group), paste0(r$Group, "_", r$Replicate), "")
  r$Replicate[!nzchar(r$Group)] <- NA
  rows[o, ] <- r; rows
}

# Lab standard casein layout (user, 2026-12-08): samples alternate 1, 2, 1, 2 ... in ID order (one level per sample, so a repeat
# injection keeps its sample's level); SPQC 1.5. "none": 0 everywhere.
ss_spike <- function(rows, spike) {
  if (spike == "none") return(rep(0, nrow(rows)))
  out <- rep(1.5, nrow(rows)); s <- which(!rows$spqc)
  smp <- unique(rows$sample[s][order(rows$id_order[s])])
  out[s] <- rep_len(c(1, 2), length(smp))[match(rows$sample[s], smp)]; out
}

# Row order: groups in blocks (group_order, default = first appearance in ID order), samples without a group next, SPQC last;
# ID order within a group.
ss_sort <- function(rows, group_order = NULL) {
  g <- rows$Group; real <- nzchar(g) & g != "SPQC"
  go <- c(group_order, unique(g[real][order(rows$id_order[real])]))
  rows[order(g == "SPQC", !nzchar(g), match(g, unique(go)), rows$id_order), , drop = FALSE]
}

# Groups each in one block of rows and SPQC at the end?
ss_blocks_ok <- function(g) !anyDuplicated(rle(g)$values) && (!any(g == "SPQC") || all(which(g == "SPQC") > max(c(0, which(g != "SPQC")))))

# The checks Load makes, on a sheet before it is saved: returns a list of problems (empty = OK).
ss_validate <- function(rows, runs) {
  p <- character(0)
  if (nrow(rows) != length(runs)) p <- c(p, sprintf("The sheet has %d rows but the report has %d runs.", nrow(rows), length(runs)))
  if (any(!nzchar(rows$Group) | is.na(rows$Group))) p <- c(p, sprintf("No group for: %s", paste(rows$ID[!nzchar(rows$Group) | is.na(rows$Group)], collapse = ", ")))
  bad_g <- unique(rows$Group[nzchar(rows$Group) & rows$Group != ss_clean_group(rows$Group)])
  if (length(bad_g)) p <- c(p, sprintf("Group names may only have letters, digits and _: %s", paste(bad_g, collapse = ", ")))
  one <- names(which(table(rows$Group[nzchar(rows$Group)]) == 1))
  if (length(one)) p <- c(p, sprintf("Groups with one sample (the Filter step fails on them): %s", paste(one, collapse = ", ")))
  if (anyDuplicated(rows$ID)) p <- c(p, sprintf("Duplicate IDs: %s", paste(unique(rows$ID[duplicated(rows$ID)]), collapse = ", ")))
  lab <- rows$Label[nzchar(rows$Label)]
  if (anyDuplicated(lab)) p <- c(p, sprintf("Duplicate labels: %s", paste(unique(lab[duplicated(lab)]), collapse = ", ")))
  if (!is.null(rows$sample)) {   # only SPQC is injected more than once (user, 2026-12-08)
    smp <- rows$sample[rows$Group != "SPQC" & !is.na(rows$sample)]
    twice <- unique(smp[duplicated(smp)])
    if (length(twice)) p <- c(p, sprintf("Sample(s) with more than one run: %s. A sample is injected once: fix the run names or take the extra run out of the report (or set the group to SPQC if it is a pool).", paste(twice, collapse = ", ")))
  }
  if (!ss_blocks_ok(rows$Group)) p <- c(p, "Rows must keep each group together, with SPQC last (sort the sheet).")
  if (!setequal(rows$Raw_Order, seq_along(runs))) p <- c(p, "Raw_Order must be 1..n, once each.")
  if (any(is.na(suppressWarnings(as.numeric(rows[["QC Spike Level"]]))))) p <- c(p, "QC Spike Level must be a number in every row.")
  ok <- ss_id_matches(rows$ID, runs[as.integer(rows$Raw_Order)])
  if (!all(ok)) p <- c(p, sprintf("ID does not match its run: %s", paste(sprintf("%s (run %s)", rows$ID[!ok], rows$Raw_Order[!ok]), collapse = ", ")))
  p
}

# Same rule as Load's sample ID check (steps/01_load.R): the part before "_" is in the run name, and "<id>_<n>" matches
# "<id>_0*<n>" in the run name.
ss_id_matches <- function(ids, runs) mapply(function(id, run) {
  if (is.na(run)) return(FALSE)
  parts <- strsplit(id, "_")[[1]]
  grepl(parts[1], run, fixed = TRUE) && (length(parts) < 2 || grepl(paste0(parts[1], "_0*", parts[2]), run))
}, as.character(ids), runs, USE.NAMES = FALSE)

ss_write <- function(rows, path) {
  out <- rows[, SS_COLS]   # rows as they are: groups in blocks, SPQC last (Raw_Order points each row at its data column)
  out$Set <- as.integer(out$Set); out$Raw_Order <- as.integer(out$Raw_Order); out$Replicate <- as.integer(out$Replicate)
  out[["QC Spike Level"]] <- as.numeric(out[["QC Spike Level"]])
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  writexl::write_xlsx(list(SampleList = out), path)
  path
}

`%||%` <- function(a, b) if (is.null(a)) b else a
