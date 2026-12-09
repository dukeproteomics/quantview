# New Experiment mode of the engine (server.R --start=<folder>): the page that starts a QuantView experiment from a search report.
#   GET  /             the New Experiment page (viewer/start.html + viewer.css + start.js, put together on each request)
#   GET  /api/ping     {mode: "start", start: <folder>}
#   GET  /api/ls?dir=  the folders and files of a folder (reports and LIMS exports marked), for the file chooser
#   POST /api/detect   {report} -> report format, level, runs (python3 -m quantview detect --json)
#   POST /api/lims     {report, order?, save, force} -> project number, PAMLIMS order, samples; save writes
#                      order_<n>_sample_details.xlsx next to the report (python3 -m quantview lims --json)
#   POST /api/draft    {report, lims, spike} -> the DPDP Step 0 draft (engine/samplesheet.R): one row per run, groups from the
#                      LIMS names, SPQC, replicates, labels, spike levels; the LIMS samples, grouping candidates, notes, problems
#   POST /api/check    {report, rows} -> Load's checks on the edited rows (problems; empty = OK)
#   POST /api/sheet    {report, rows, force} -> writes <project>_SampleList_<mmddyy>.xlsx next to the report (refuses a sheet that
#                      fails the checks, and an existing file unless force)
#   POST /api/readsheet {path} -> the rows of a saved sample sheet (step 3 picks up changes made later in Organize)
#   POST /api/make     {report, samples, dir, name, force} -> new + build (python3 -m quantview make --json); refuses to replace
#                      an existing file unless force
#   POST /api/open     {html} -> the engine serves that file at / from now on (this page stays at /new)
# Uses the same Python commands as the command line, so the page and the CLI give the same answers.

PLUGIN_DIR <- normalizePath(file.path(here, ".."))
START_APIS <- paste0("/api/", c("ls", "detect", "lims", "draft", "check", "sheet", "readsheet", "make", "open"))
source(file.path(here, "samplesheet.R"))
RUNS_CACHE <- new.env()
report_runs <- function(path) { k <- paste(path, file.info(path)$mtime); if (is.null(RUNS_CACHE[[k]])) RUNS_CACHE[[k]] <- ss_report_runs(path); RUNS_CACHE[[k]] }

# rows from the page (list of records) -> the data.frame ss_validate / ss_write expect
rows_df <- function(rows) {
  col <- function(k, f = as.character) vapply(rows, function(r) { v <- r[[k]]; if (is.null(v) || length(v) == 0) NA else f(v) }, f(NA))
  data.frame(Set = col("Set", as.integer), Raw_Order = col("Raw_Order", as.integer), Replicate = col("Replicate", as.integer),
             `QC Spike Level` = col("QC Spike Level", as.numeric), ID = col("ID"), Label = col("Label"),
             Group = ifelse(is.na(col("Group")), "", col("Group")), sample = col("sample"), check.names = FALSE, stringsAsFactors = FALSE)
}

sheet_path <- function(report, project) file.path(dirname(report), sprintf("%s_SampleList_%s.xlsx", project, format(Sys.Date(), "%m%d%y")))

start_page <- function() {
  rd <- function(f) paste(readLines(file.path(PLUGIN_DIR, "viewer", f), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  h <- rd("start.html")
  h <- sub("/*CSS*/", rd("viewer.css"), h, fixed = TRUE)
  sub("/*JS*/", rd("start.js"), h, fixed = TRUE)
}

py <- function(...) {
  cmd <- paste("cd", shQuote(PLUGIN_DIR), "&& python3 -m quantview", paste(vapply(c(...), shQuote, ""), collapse = " "), "2>&1")
  out <- suppressWarnings(system(cmd, intern = TRUE))
  r <- tryCatch(fromJSON(tail(out, 1), simplifyVector = FALSE), error = function(e) NULL)
  if (is.null(r)) list(error = paste(tail(out, 8), collapse = "\n")) else r
}

list_dir <- function(d) {
  d <- normalizePath(path.expand(if (nzchar(d %||% "")) d else START_DIR), mustWork = FALSE)
  if (!dir.exists(d)) return(list(error = paste("no such folder:", d)))
  e <- list.files(d, all.files = FALSE, full.names = TRUE)
  inf <- file.info(e)
  isd <- inf$isdir %in% TRUE
  kind <- ifelse(grepl("\\.(tsv|parquet)$", e, ignore.case = TRUE), "report",
          ifelse(grepl("^order_\\d+_sample_details\\.xlsx$", basename(e)), "lims", "other"))
  list(dir = d, parent = dirname(d), home = path.expand("~"), start = START_DIR,
       dirs = as.list(basename(e[isd])),
       files = lapply(which(!isd), function(i) list(name = basename(e[i]), size = inf$size[i], kind = kind[i],
                                                    modified = format(inf$mtime[i], "%Y-%m-%d %H:%M"))))
}

start_handle <- function(req, path, method) {
  body <- function() fromJSON(rawToChar(read_body(req)), simplifyVector = FALSE)
  if (method == "GET" && path %in% c("/", "/index.html", "/new")) return(resp(200L, start_page(), "text/html; charset=utf-8"))
  if (method == "GET" && path == "/api/ping") return(jresp(200L, c(ENGINE, list(mode = "start", start = START_DIR))))
  if (method == "GET" && path == "/api/ls") {
    q <- parse_query(req$QUERY_STRING)
    return(jresp(200L, list_dir(q$dir)))
  }
  if (method == "POST" && path == "/api/detect") {
    q <- body(); if (!file.exists(q$report %||% "")) return(jresp(400L, list(error = "no such file")))
    log_line("detect ", basename(q$report))
    return(jresp(200L, py("detect", "--report", q$report, "--json")))
  }
  if (method == "POST" && path == "/api/lims") {
    q <- body(); if (!file.exists(q$report %||% "")) return(jresp(400L, list(error = "no such file")))
    a <- c("lims", "--report", q$report, "--json")
    if (nzchar(q$order %||% "")) a <- c(a, "--order", as.character(q$order))
    if (!isTRUE(q$save)) a <- c(a, "--no-save")
    if (isTRUE(q$force)) a <- c(a, "--force")
    log_line("PAMLIMS ", if (isTRUE(q$save)) "save" else "lookup", " for ", basename(q$report), if (nzchar(q$order %||% "")) paste(" order", q$order) else "")
    return(jresp(200L, py(a)))
  }
  if (method == "POST" && path == "/api/draft") {
    q <- body(); if (!file.exists(q$report %||% "") || !file.exists(q$lims %||% "")) return(jresp(400L, list(error = "report or sample list file not found")))
    r <- tryCatch({
      lims <- ss_read_lims(q$lims); runs <- report_runs(q$report)
      dr <- ss_draft(lims, runs, q$spike %||% "standard")
      ex <- list.files(dirname(q$report), pattern = "_SampleList_.*\\.xlsx$", full.names = TRUE)
      ex <- ex[order(-as.numeric(file.info(ex)$mtime))]            # newest first
      existing <- basename(ex)
      list(rows = dr$rows, candidates = dr$candidates, group_from = dr$group_from, notes = dr$notes, problems = I(ss_validate(dr$rows, runs)),
           lims = list(order_id = lims$order_id, project = lims$project, customer = lims$customer, pi = lims$pi, samples = lims$samples,
                       spqc_ids = lims$spqc_ids, file = basename(q$lims)),
           runs = runs, sheet = basename(sheet_path(q$report, lims$project)), existing = I(existing), existing_paths = I(ex))
    }, error = function(e) list(error = conditionMessage(e)))
    log_line("draft sample sheet for ", basename(q$report))
    return(jresp(200L, r))
  }
  if (method == "POST" && path == "/api/check") {
    q <- body(); runs <- report_runs(q$report)
    return(jresp(200L, list(problems = I(ss_validate(rows_df(q$rows), runs)))))
  }
  if (method == "POST" && path == "/api/sheet") {
    q <- body(); runs <- report_runs(q$report); rows <- rows_df(q$rows)
    p <- ss_validate(rows, runs)
    if (length(p)) return(jresp(200L, list(problems = I(p))))
    out <- sheet_path(q$report, q$project)
    if (nzchar(q$path %||% "")) {   # the sheet saved before (later edits go to the same file, also on another day)
      if (normalizePath(dirname(q$path)) != normalizePath(dirname(q$report)) || !grepl("\\.xlsx$", q$path)) return(jresp(400L, list(error = "the sheet must be next to the report")))
      out <- q$path
    }
    if (file.exists(out) && !isTRUE(q$force)) return(jresp(200L, list(exists = basename(out))))
    tmp <- sub("\\.xlsx$", ".part.xlsx", out); ss_write(rows, tmp); file.rename(tmp, out)
    log_line("saved ", out)
    return(jresp(200L, list(ok = TRUE, file = out, mtime = as.numeric(file.info(out)$mtime))))
  }
  if (method == "POST" && path == "/api/readsheet") {
    q <- body(); if (!file.exists(q$path %||% "")) return(jresp(200L, list(missing = TRUE)))
    x <- as.data.frame(readxl::read_excel(q$path, sheet = 1, col_types = "text"))
    return(jresp(200L, list(rows = x, mtime = as.numeric(file.info(q$path)$mtime))))
  }
  if (method == "POST" && path == "/api/make") {
    q <- body()
    if (!file.exists(q$report %||% "") || !file.exists(q$samples %||% "")) return(jresp(400L, list(error = "report or sample sheet not found")))
    if (!nzchar(q$dir %||% "") || !nzchar(q$name %||% "") || grepl("[/\\\\]", q$name)) return(jresp(400L, list(error = "give a folder and a name")))
    out <- file.path(path.expand(q$dir), paste0(q$name, ".quantview.html"))
    if (file.exists(out) && !isTRUE(q$force)) return(jresp(200L, list(exists = out)))
    log_line("build ", out)
    r <- py("make", "--report", q$report, "--samples", q$samples, "--dir", path.expand(q$dir), "--name", q$name, "--json")
    if (isTRUE(r$ok)) log_line(sprintf("built %s (%.1f MB, %s s)", basename(r$html), r$size / 1e6, r$seconds))
    return(jresp(200L, r))
  }
  if (method == "POST" && path == "/api/open") {
    q <- body(); if (!file.exists(q$html %||% "")) return(jresp(400L, list(error = "no such file")))
    assign("html_path", normalizePath(q$html), envir = globalenv()); STATE$input <- NULL
    log_line("serving ", html_path)
    return(jresp(200L, list(ok = TRUE, file = basename(html_path))))
  }
  jresp(404L, list(error = "not found"))
}

# Organize / contaminant list changes -> setup.json, the sample sheet and the file's qn-design block (all at once). Samples are
# matched by report column (cols), not by position. Rows: groups together in the group order, SPQC last; Replicate 1..n per group.
DESIGN_RX <- '<script type="application/json" id="qn-design">.*?</script>\n?'
save_design <- function(q) {
  d <- q$design; cols <- as.integer(unlist(q$cols)); when <- format(Sys.time(), "%Y-%m-%d %H:%M:%S"); wrote <- character(0); problems <- character(0)
  gname <- vapply(d$groups, function(g) as.character(g$name), ""); gspqc <- vapply(d$groups, function(g) isTRUE(g$spqc), TRUE)
  sp <- file.path(dirname(html_path), "setup.json")
  if (file.exists(sp)) {
    setup <- fromJSON(sp, simplifyVector = FALSE)
    for (i in seq_along(setup$samples)) {
      k <- match(as.integer(setup$samples[[i]]$col), cols); if (is.na(k)) next
      ds <- d$samples[[k]]; setup$samples[[i]]$group <- ds$group; setup$samples[[i]]$label <- ds$label
      setup$samples[[i]]$spqc <- isTRUE(gspqc[match(ds$group, gname)])
    }
    g <- vapply(setup$samples, function(s) as.character(s$group), ""); sq <- vapply(setup$samples, function(s) isTRUE(s$spqc), TRUE)
    o <- order(sq, match(g, gname), seq_along(g)); setup$samples <- setup$samples[o]
    cnt <- list(); for (i in seq_along(setup$samples)) { gi <- setup$samples[[i]]$group; cnt[[gi]] <- (cnt[[gi]] %||% 0) + 1; setup$samples[[i]]$replicate <- as.character(cnt[[gi]]) }
    tmp <- paste0(sp, ".part"); writeLines(toJSON(setup, auto_unbox = TRUE, null = "null", pretty = TRUE, digits = NA), tmp); file.rename(tmp, sp); wrote <- c(wrote, "setup.json")
    sheet <- setup$sample_sheet %||% ""
    if (nzchar(sheet) && file.exists(sheet)) {
      num <- function(x) if (is.null(x) || identical(x, "")) NA_real_ else as.numeric(x)
      rows <- data.frame(Set = vapply(setup$samples, function(s) as.integer(num(s$set) %|na|% 1), 1L),
                         Raw_Order = vapply(setup$samples, function(s) as.integer(s$col) + 1L, 1L),
                         Replicate = vapply(setup$samples, function(s) as.integer(s$replicate), 1L),
                         `QC Spike Level` = vapply(setup$samples, function(s) num(s$spike), 0),
                         ID = vapply(setup$samples, function(s) as.character(s$id), ""), Label = vapply(setup$samples, function(s) as.character(s$label), ""),
                         Group = vapply(setup$samples, function(s) as.character(s$group), ""), check.names = FALSE, stringsAsFactors = FALSE)
      problems <- ss_validate(rows, unlist(setup$meta$runs))
      tmp <- sub("\\.xlsx$", ".part.xlsx", sheet); ss_write(rows, tmp); file.rename(tmp, sheet); wrote <- c(wrote, basename(sheet))
    }
  }
  blk <- gsub("</", "<\\/", as.character(toJSON(list(time = when, design = d, cols = cols, contam = q$contam), auto_unbox = TRUE, null = "null", digits = NA)), fixed = TRUE)
  html <- readChar(html_path, file.info(html_path)$size, useBytes = TRUE)
  html <- sub(DESIGN_RX, "", html, perl = TRUE)
  anchor <- regexpr('<script type="application/octet-stream" id="qn-(results|data)">', html, perl = TRUE)
  if (anchor < 0) stop("this file has no QuantView data block")
  html <- paste0(substring(html, 1, anchor - 1), '<script type="application/json" id="qn-design">', blk, "</script>\n", substring(html, anchor))
  tmp <- paste0(html_path, ".saving"); con <- file(tmp, "wb"); writeChar(html, con, eos = NULL, useBytes = TRUE); close(con)
  if (!file.rename(tmp, html_path)) stop("could not replace ", html_path)
  list(ok = TRUE, time = when, wrote = c(wrote, basename(html_path)), problems = I(problems))
}
`%|na|%` <- function(a, b) if (length(a) == 0 || is.na(a)) b else a

parse_query <- function(qs) {
  qs <- sub("^\\?", "", qs %||% ""); if (!nzchar(qs)) return(list())
  kv <- strsplit(strsplit(qs, "&", fixed = TRUE)[[1]], "=", fixed = TRUE)
  setNames(lapply(kv, function(x) if (length(x) > 1) URLdecode(gsub("+", " ", x[2], fixed = TRUE)) else ""), vapply(kv, `[`, "", 1))
}

`%||%` <- function(a, b) if (is.null(a)) b else a
