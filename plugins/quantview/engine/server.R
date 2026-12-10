# QuantView R engine: serves one QuantView file and runs its processing chain.
#   Rscript engine/server.R --html=<experiment>.quantview.html [--port=8790]
#   Rscript engine/server.R --start=<folder> [--port=8790]     New Experiment page (python3 -m quantview start): pick the report,
#                                                              get the PAMLIMS sample list, groups, build; then it serves the
#                                                              file it built at / (the page stays at /new) (engine/start.R)
# then open http://127.0.0.1:<port>/ . Listens on 127.0.0.1 only; requests whose Host is not this address are refused (so another
# web page can't read the data through the browser), and no CORS headers are sent.
#   GET  /             the QuantView page
#   GET  /api/ping     engine version and the methods it has
#   POST /api/init     the chain input (binary, viewer/engine.js packInput); kept in memory, one dataset at a time
#   POST /api/run      {"id": input id, "params": settings} -> the result (binary); 409 when the input is not loaded
#   POST /api/save     {"id", "params", "state"} -> writes that result, the settings and the design into the HTML file itself
#                      (block qn-results, replacing an earlier save), so the file shows the R results without the engine
#   GET/POST /api/defaults  this computer account's own default settings (the filters), in $QUANTVIEW_DEFAULTS or
#                      ~/.config/quantview/defaults.json; new experiments start from them (both modes)
#   GET/POST /api/state  the analyst's settings for this file (process steps, drafts, accepted steps, stars, view options) in
#                      <file>.state.json next to the .html, so a reload, another browser or a rebuild of the file keeps them
#   POST /api/export   {name, sheets: [{name, cols: [{h, t: s|f|i|p, v: [...]}]}]} -> <name>_QuantView_<time>.xlsx next to the .html
#                      (openxlsx; laid out like the DPDP app's Final stats workbook); GET /api/export?f=<file> downloads it
#   POST /api/pathway  {settings, prot, comps} -> starts the Pathway run (engine/pathway.R: STRING, GSEA, topGO, GO slim) as a background
#                      job; GET /api/pathway -> {running, progress, error, made}; GET /api/pathway?result=1 -> the result JSON. The
#                      result is written to <file>.pathway.json and into the file (block qn-pathway), so it opens without the engine
#   POST /api/phospho  {id, params, settings, pk, peps, comps} -> the Phospho run (engine/phospho.R: phosphopeptides from the applied
#                      chain, their stats, sites, UniProt windows, Kinase Library, logos, motif-x) as a background job; GET as Pathway.
#                      Result in <file>.phospho.json and in the file (block qn-phospho)
#   POST /api/design   {design, cols, contam} -> the analyst's groups, names, labels (Organize) and contaminant list, written at once
#                      into setup.json, the sample sheet (.xlsx) and the file itself (block qn-design), so a reload, another
#                      browser or a rebuild keeps them (engine/start.R save_design)

args <- commandArgs(trailingOnly = TRUE)
opt <- list(port = "8790"); for (a in args) if (grepl("^--[^=]+=", a)) opt[[sub("^--([^=]+)=.*", "\\1", a)]] <- sub("^--[^=]+=", "", a)
if (is.null(opt$html) && is.null(opt$start)) stop("usage: Rscript server.R --html=<file.quantview.html> | --start=<folder> [--port=8790]")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "chain.R")); source(file.path(here, "wire.R")); source(file.path(here, "start.R"))
suppressPackageStartupMessages({ library(httpuv); library(jsonlite) })
html_path <- if (is.null(opt$html)) NULL else normalizePath(opt$html, mustWork = TRUE); port <- as.integer(opt$port)
START_DIR <- if (is.null(opt$start)) NULL else normalizePath(opt$start, mustWork = TRUE)

ENGINE <- list(engine = "R", r = paste(R.version$major, R.version$minor, sep = "."),
               packages = as.list(vapply(c("limma", "edgeR", "limpa", "vsn", "iq", "imputeLCMD"), function(p) as.character(utils::packageVersion(p)), "")),
               norm = c("sltmm", "sl", "tmm", "median", "medianratio", "loess", "rt", "rt_loess", "rlr", "quantile", "vsn", "none"),
               impute = c("perseus", "duke", "bottomx", "minprob", "qrilc", "none", "limpa"),
               rollup = c("sum", "maxlfq", "topn", "medpolish", "limpa"), test = c("welch", "moderated", "dpcde"))
STATE <- new.env(); STATE$input <- NULL

log_line <- function(...) cat(format(Sys.time(), "%H:%M:%S "), ..., "\n", sep = "")
resp <- function(status, body, type = "application/json") list(status = status, headers = list(`Content-Type` = type, `Cache-Control` = "no-store"), body = body)
jresp <- function(status, x) resp(status, as.character(toJSON(x, auto_unbox = TRUE, digits = NA, null = "null")))
allowed_hosts <- c(paste0("127.0.0.1:", port), paste0("localhost:", port))
read_body <- function(req) { inp <- req$rook.input; inp$rewind(); inp$read() }

RESULTS_TAG <- '<script type="application/octet-stream" id="qn-results">'
# write the result into the served file: zlib-compressed, base64, just before the data blocks; atomic (temp file + rename)
save_into_html <- function(body, tag = RESULTS_TAG) {
  html <- readChar(html_path, file.info(html_path)$size, useBytes = TRUE)
  s <- regexpr(tag, html, fixed = TRUE)
  if (s > 0) { rest <- substring(html, s); e <- regexpr("</script>", rest, fixed = TRUE)
    html <- paste0(substring(html, 1, s - 1), substring(rest, e + nchar("</script>") + 1)) }   # drop the earlier save (and its newline)
  anchor <- regexpr('<script type="application/octet-stream" id="qn-data">', html, fixed = TRUE)
  if (anchor < 0) stop("this file has no QuantView data block")
  block <- paste0(tag, jsonlite::base64_enc(memCompress(body, "gzip")), "</script>\n")
  html <- paste0(substring(html, 1, anchor - 1), block, substring(html, anchor))
  tmp <- paste0(html_path, ".saving"); con <- file(tmp, "wb"); writeChar(html, con, eos = NULL, useBytes = TRUE); close(con)
  if (!file.rename(tmp, html_path)) stop("could not replace ", html_path)
  file.info(html_path)$size
}

DEFAULTS_PATH <- Sys.getenv("QUANTVIEW_DEFAULTS", file.path(Sys.getenv("HOME"), ".config", "quantview", "defaults.json"))
defaults_handle <- function(req, method) {
  if (method == "GET") {
    d <- if (file.exists(DEFAULTS_PATH)) tryCatch(fromJSON(DEFAULTS_PATH, simplifyVector = FALSE), error = function(e) NULL)
    return(jresp(200L, list(defaults = d, path = DEFAULTS_PATH, user = Sys.getenv("USER"))))
  }
  q <- fromJSON(rawToChar(read_body(req)), simplifyVector = FALSE)
  d <- if (file.exists(DEFAULTS_PATH)) tryCatch(fromJSON(DEFAULTS_PATH, simplifyVector = FALSE), error = function(e) list()) else list()
  if (!is.list(d)) d <- list()
  for (k in names(q$set)) d[[k]] <- q$set[[k]]   # only the parts sent (e.g. filter) change
  d$saved <- format(Sys.time(), "%Y-%m-%d %H:%M")
  dir.create(dirname(DEFAULTS_PATH), showWarnings = FALSE, recursive = TRUE)
  tmp <- paste0(DEFAULTS_PATH, ".part"); writeLines(toJSON(d, auto_unbox = TRUE, null = "null", pretty = TRUE, digits = NA), tmp); file.rename(tmp, DEFAULTS_PATH)
  log_line("saved this account's defaults (", paste(names(q$set), collapse = ", "), ") in ", DEFAULTS_PATH)
  jresp(200L, list(ok = TRUE, defaults = d, path = DEFAULTS_PATH))
}

run_log <- function() sub("\\.html$", ".log.jsonl", html_path)   # next to the experiment file
`%||%` <- function(a, b) if (is.null(a) || !length(a) || identical(a, "")) b else a
write_export <- function(q) {   # the Publish workbook (DPDP stats_Final_Excel_bg styles: bold centred header, 0.00 stats, scientific p)
  suppressPackageStartupMessages(library(openxlsx))
  wb <- createWorkbook()
  hs <- createStyle(halign = "center", textDecoration = "bold", wrapText = TRUE)
  sty <- list(f = createStyle(numFmt = "0.00"), p = createStyle(numFmt = "0.00E+00"), i = createStyle(numFmt = "0"))
  used <- character(0)
  for (sh in q$sheets) {
    nm <- substr(gsub("[][*?:/\\\\]", "_", sh$name), 1, 31); while (tolower(nm) %in% tolower(used)) nm <- paste0(substr(nm, 1, 28), "_", length(used)); used <- c(used, nm)
    cols <- lapply(sh$cols, function(c) { v <- c$v; if (is.list(v)) v <- vapply(v, function(x) if (is.null(x) || !length(x)) NA_character_ else as.character(x[[1]]), "")
      if (c$t == "s") as.character(v) else as.numeric(v) })
    n <- max(0L, lengths(cols)); cols <- lapply(cols, function(v) if (length(v) < n) c(v, rep(NA, n - length(v))) else v)
    df <- as.data.frame(cols, stringsAsFactors = FALSE, optional = TRUE); names(df) <- vapply(sh$cols, function(c) c$h, "")
    addWorksheet(wb, nm); writeData(wb, nm, df, headerStyle = hs, keepNA = FALSE)
    if (n) for (j in seq_along(sh$cols)) { s <- sty[[sh$cols[[j]]$t]]; if (!is.null(s)) addStyle(wb, nm, s, rows = 2:(n + 1), cols = j, gridExpand = TRUE) }
    freezePane(wb, nm, firstRow = TRUE); setColWidths(wb, nm, cols = seq_along(sh$cols), widths = 14)
  }
  base <- gsub("[^A-Za-z0-9._-]+", "_", q$name %||% "QuantView")
  f <- sprintf("%s_QuantView_%s.xlsx", base, format(Sys.time(), "%Y%m%d_%H%M%S")); fp <- file.path(dirname(html_path), f)
  saveWorkbook(wb, fp, overwrite = TRUE)
  list(ok = TRUE, file = f, path = fp, size = file.info(fp)$size)
}
state_path <- function() sub("\\.html$", ".state.json", html_path)   # the viewer settings (/api/state)

# Pathway: one background job at a time (callr), its progress in a file; the result beside the file and inside it
PW <- new.env(); PW$job <- NULL; PW$error <- NULL; PW$started <- NULL
pathway_path <- function() sub("\\.html$", ".pathway.json", html_path)
PATHWAY_TAG <- '<script type="application/octet-stream" id="qn-pathway">'
pathway_start <- function(q) {
  prog <- tempfile("qv_pathway_", fileext = ".txt"); writeLines("Starting", prog)
  saveRDS(q, paste0(prog, ".input.rds"))   # the job's input, to rerun a failed or slow run by hand
  PW$prog <- prog; PW$error <- NULL; PW$started <- Sys.time()
  PW$job <- callr::r_bg(function(src, q, cache, out, prog) {
    source(src)
    say <- function(msg) cat(format(Sys.time(), "%H:%M:%S "), msg, "\n", sep = "", file = prog, append = TRUE)
    res <- qv_pathway(q, cache, say)
    txt <- as.character(jsonlite::toJSON(res, auto_unbox = TRUE, digits = NA, na = "null", null = "null"))
    tmp <- paste0(out, ".part"); writeLines(txt, tmp, useBytes = TRUE); file.rename(tmp, out); say("Done"); TRUE
  }, args = list(src = file.path(here, "pathway.R"), q = q, cache = tools::R_user_dir("quantview", "cache"), out = pathway_path(), prog = prog),
  supervise = TRUE, stdout = paste0(prog, ".out"), stderr = paste0(prog, ".err"))   # to files: an unread pipe fills up (fgsea's progress bar) and blocks the job
}
pathway_check <- function() {   # called on every status request: a finished job's result goes into the file
  j <- PW$job; if (is.null(j) || j$is_alive()) return(invisible())
  PW$job <- NULL
  r <- tryCatch(j$get_result(), error = function(e) e)
  if (inherits(r, "error")) { PW$error <- conditionMessage(r$parent %||% r); log_line("pathway failed: ", PW$error); return(invisible()) }
  txt <- readChar(pathway_path(), file.info(pathway_path())$size, useBytes = TRUE)
  size <- tryCatch(save_into_html(charToRaw(txt), PATHWAY_TAG), error = function(e) e)
  if (inherits(size, "error")) PW$error <- paste("saved beside the file, but not into it:", conditionMessage(size))
  log_line(sprintf("pathway done in %.0f s; saved into %s", as.numeric(Sys.time() - PW$started, units = "secs"), basename(html_path)))
}

# Phospho: the same pattern (one job, progress file, result beside the file and inside it). The phosphopeptide values come from the
# applied chain here (cached stages, so instant), the rest runs in the job.
PH <- new.env(); PH$job <- NULL; PH$error <- NULL; PH$started <- NULL
phospho_path <- function() sub("\\.html$", ".phospho.json", html_path)
PHOSPHO_TAG <- '<script type="application/octet-stream" id="qn-phospho">'
phospho_start <- function(q) {
  r <- qv_run(STATE$input, q$params)
  pk <- as.integer(unlist(q$pk)); if (length(pk) != length(r$keep)) stop("the phosphopeptide index does not match the data (reload the page)")
  pk <- pk[r$keep]; sel <- pk >= 0
  if (sum(sel) < 10) stop("fewer than 10 phospho precursors pass the filters")
  job <- list(Li = r$Li[sel, , drop = FALSE], Lf = r$Lf[sel, , drop = FALSE], pk = pk[sel], peps = q$peps, groups = STATE$input$groups,
              stats = q$params$stats, rollup = q$params$rollup, dpc = r$dpc, comps = q$comps, settings = q$settings,
              root = normalizePath(file.path(here, "..", "..", "..")), here = here)
  prog <- tempfile("qv_phospho_", fileext = ".txt"); writeLines("Starting", prog)
  saveRDS(job, paste0(prog, ".input.rds"))   # the job's input, to rerun by hand
  PH$prog <- prog; PH$error <- NULL; PH$started <- Sys.time()
  PH$job <- callr::r_bg(function(src, q, cache, out, prog) {
    for (f in src) source(f)
    say <- function(msg) cat(format(Sys.time(), "%H:%M:%S "), msg, "\n", sep = "", file = prog, append = TRUE)
    res <- qv_phospho(q, cache, say)
    txt <- as.character(jsonlite::toJSON(res, auto_unbox = TRUE, digits = NA, na = "null", null = "null"))
    tmp <- paste0(out, ".part"); writeLines(txt, tmp, useBytes = TRUE); file.rename(tmp, out); say("Done"); TRUE
  }, args = list(src = file.path(here, c("chain.R", "phospho.R")), q = job, cache = tools::R_user_dir("quantview", "cache"), out = phospho_path(), prog = prog),
  supervise = TRUE, stdout = paste0(prog, ".out"), stderr = paste0(prog, ".err"))
  sum(sel)
}
phospho_check <- function() {
  j <- PH$job; if (is.null(j) || j$is_alive()) return(invisible())
  PH$job <- NULL
  r <- tryCatch(j$get_result(), error = function(e) e)
  if (inherits(r, "error")) { PH$error <- conditionMessage(r$parent %||% r); log_line("phospho failed: ", PH$error); return(invisible()) }
  txt <- readChar(phospho_path(), file.info(phospho_path())$size, useBytes = TRUE)
  size <- tryCatch(save_into_html(charToRaw(txt), PHOSPHO_TAG), error = function(e) e)
  if (inherits(size, "error")) PH$error <- paste("saved beside the file, but not into it:", conditionMessage(size))
  log_line(sprintf("phospho done in %.0f s; saved into %s", as.numeric(Sys.time() - PH$started, units = "secs"), basename(html_path)))
}

handle <- function(req) {
  if (!(req$HTTP_HOST %in% allowed_hosts)) return(jresp(403L, list(error = "wrong host")))
  path <- req$PATH_INFO; method <- req$REQUEST_METHOD
  if (path == "/api/defaults") return(defaults_handle(req, method))
  # New Experiment mode: its page and APIs until a file is opened; after that the page stays at /new
  if (!is.null(START_DIR) && (is.null(html_path) || path == "/new" || path %in% START_APIS)) return(start_handle(req, path, method))
  if (method == "GET" && path %in% c("/", "/index.html"))
    return(resp(200L, readBin(html_path, "raw", file.info(html_path)$size), "text/html; charset=utf-8"))
  if (method == "GET" && path == "/api/ping") return(jresp(200L, c(ENGINE, list(file = basename(html_path), loaded = STATE$input$id, start = START_DIR, log = if (!is.null(html_path)) run_log()))))
  if (method == "POST" && path == "/api/init") {
    msg <- wire_unpack(read_body(req)); id <- msg$header$id
    if (!identical(id, STATE$input$id)) { STATE$input <- wire_input(msg); qv_clear_cache()
      log_line("input ", id, ": ", STATE$input$n, " precursors x ", STATE$input$m, " samples") }
    return(jresp(200L, list(ok = TRUE, id = id)))
  }
  if (method == "POST" && path == "/api/run") {
    q <- fromJSON(rawToChar(read_body(req)), simplifyVector = FALSE)
    if (is.null(STATE$input) || !identical(q$id, STATE$input$id)) return(jresp(409L, list(error = "input not loaded")))
    t0 <- Sys.time()
    r <- tryCatch(qv_run(STATE$input, q$params), error = function(e) e)
    if (inherits(r, "error")) { log_line("error: ", conditionMessage(r)); return(jresp(500L, list(error = conditionMessage(r)))) }
    body <- wire_result(r)
    log_line(sprintf("run %s/%s/%s/%s/%s: %.2f s (%s)", q$params$filter$minAll, q$params$norm$method, q$params$impute$method, q$params$rollup$method,
                     q$params$stats$test, as.numeric(Sys.time() - t0, units = "secs"), paste(names(r$t), round(unlist(r$t)), sep = " ", collapse = ", ")))
    return(resp(200L, body, "application/octet-stream"))
  }
  if (method == "POST" && path == "/api/design") {
    q <- fromJSON(rawToChar(read_body(req)), simplifyVector = FALSE)
    r <- tryCatch(save_design(q), error = function(e) list(error = conditionMessage(e)))
    if (is.null(r$error)) log_line("design saved: ", paste(r$wrote, collapse = ", ")) else log_line("design save failed: ", r$error)
    return(jresp(if (is.null(r$error)) 200L else 500L, r))
  }
  if (path == "/api/export") {   # Publish: the Excel workbook
    if (method == "GET") {
      f <- basename(utils::URLdecode(sub("^[?]?f=", "", req$QUERY_STRING %||% "")))
      fp <- file.path(dirname(html_path), f)
      if (!grepl("\\.xlsx$", f) || !file.exists(fp)) return(jresp(404L, list(error = "no such export")))
      return(list(status = 200L, headers = list(`Content-Type` = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        `Content-Disposition` = sprintf('attachment; filename="%s"', f), `Cache-Control` = "no-store"), body = readBin(fp, "raw", file.info(fp)$size)))
    }
    t0 <- Sys.time()
    q <- fromJSON(rawToChar(read_body(req)), simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
    r <- tryCatch(write_export(q), error = function(e) list(error = conditionMessage(e)))
    if (!is.null(r$error)) { log_line("export failed: ", r$error); return(jresp(500L, r)) }
    log_line(sprintf("export: %s (%d sheets, %.1f MB, %.1f s)", r$file, length(q$sheets), r$size / 1e6, as.numeric(Sys.time() - t0, units = "secs")))
    return(jresp(200L, r))
  }
  if (path == "/api/pathway") {
    if (method == "POST") {
      q <- fromJSON(rawToChar(read_body(req)), simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
      if (isTRUE(q$cancel)) { if (!is.null(PW$job)) { PW$job$kill(); PW$job <- NULL; PW$error <- "stopped by the analyst"; log_line("pathway stopped") }
        return(jresp(200L, list(ok = TRUE))) }
      if (!is.null(PW$job) && PW$job$is_alive()) return(jresp(409L, list(error = "a Pathway run is already going")))
      r <- tryCatch({ pathway_start(q); TRUE }, error = function(e) e)
      if (inherits(r, "error")) return(jresp(500L, list(error = conditionMessage(r))))
      log_line(sprintf("pathway started: %d comparisons, %d proteins", length(q$comps), length(q$prot$pi)))
      return(jresp(200L, list(ok = TRUE)))
    }
    pathway_check()
    if (grepl("result=1", req$QUERY_STRING %||% "")) {
      f <- pathway_path(); if (!file.exists(f)) return(jresp(404L, list(error = "no Pathway result")))
      return(resp(200L, readBin(f, "raw", file.info(f)$size)))
    }
    pl <- if (!is.null(PW$prog) && file.exists(PW$prog)) readLines(PW$prog, warn = FALSE) else character(0)
    made <- if (file.exists(pathway_path())) format(file.info(pathway_path())$mtime, "%Y-%m-%d %H:%M:%S") else NULL
    return(jresp(200L, list(running = !is.null(PW$job), progress = as.list(tail(pl, 30)), error = PW$error, made = made,
                            seconds = if (!is.null(PW$started)) round(as.numeric(Sys.time() - PW$started, units = "secs")) else NULL)))
  }
  if (path == "/api/phospho") {
    if (method == "POST") {
      q <- fromJSON(rawToChar(read_body(req)), simplifyVector = TRUE, simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
      if (isTRUE(q$cancel)) { if (!is.null(PH$job)) { PH$job$kill(); PH$job <- NULL; PH$error <- "stopped by the analyst"; log_line("phospho stopped") }
        return(jresp(200L, list(ok = TRUE))) }
      if (!is.null(PH$job) && PH$job$is_alive()) return(jresp(409L, list(error = "a Phospho run is already going")))
      if (is.null(STATE$input) || !identical(q$id, STATE$input$id)) return(jresp(409L, list(error = "input not loaded")))
      q$params <- fromJSON(toJSON(q$params, auto_unbox = TRUE, null = "null", digits = NA), simplifyVector = FALSE)   # the chain's settings as /api/run reads them
      n <- tryCatch(phospho_start(q), error = function(e) e)
      if (inherits(n, "error")) return(jresp(500L, list(error = conditionMessage(n))))
      log_line(sprintf("phospho started: %d comparisons, %d phospho precursors", length(q$comps), n))
      return(jresp(200L, list(ok = TRUE)))
    }
    phospho_check()
    if (grepl("result=1", req$QUERY_STRING %||% "")) {
      f <- phospho_path(); if (!file.exists(f)) return(jresp(404L, list(error = "no Phospho result")))
      return(resp(200L, readBin(f, "raw", file.info(f)$size)))
    }
    pl <- if (!is.null(PH$prog) && file.exists(PH$prog)) readLines(PH$prog, warn = FALSE) else character(0)
    made <- if (file.exists(phospho_path())) format(file.info(phospho_path())$mtime, "%Y-%m-%d %H:%M:%S") else NULL
    return(jresp(200L, list(running = !is.null(PH$job), progress = as.list(tail(pl, 30)), error = PH$error, made = made,
                            seconds = if (!is.null(PH$started)) round(as.numeric(Sys.time() - PH$started, units = "secs")) else NULL)))
  }
  if (path == "/api/state") {   # the viewer's settings, kept beside the file
    sp <- state_path()
    if (method == "GET") return(jresp(200L, list(state = if (file.exists(sp)) fromJSON(sp, simplifyVector = FALSE) else NULL)))
    b <- rawToChar(read_body(req)); ok <- tryCatch({ fromJSON(b, simplifyVector = FALSE); TRUE }, error = function(e) FALSE)
    if (!ok) return(jresp(400L, list(error = "not JSON")))
    tmp <- paste0(sp, ".tmp"); writeLines(b, tmp, useBytes = TRUE); file.rename(tmp, sp)
    return(jresp(200L, list(ok = TRUE)))
  }
  if (method == "POST" && path == "/api/log") {   # one line per applied run (settings changed, results, warnings) for Claude to monitor
    e <- fromJSON(rawToChar(read_body(req)), simplifyVector = FALSE); e$file <- basename(html_path)
    cat(as.character(toJSON(e, auto_unbox = TRUE, digits = NA, null = "null", na = "null")), "\n", sep = "", file = run_log(), append = TRUE)
    if (length(e$warnings)) log_line("checks: ", paste(unlist(e$warnings), collapse = " | "))
    return(jresp(200L, list(ok = TRUE, log = run_log())))
  }
  if (method == "POST" && path == "/api/save") {
    q <- fromJSON(rawToChar(read_body(req)), simplifyVector = FALSE)
    if (is.null(STATE$input) || !identical(q$id, STATE$input$id)) return(jresp(409L, list(error = "input not loaded")))
    r <- tryCatch(qv_run(STATE$input, q$params), error = function(e) e)
    if (inherits(r, "error")) return(jresp(500L, list(error = conditionMessage(r))))
    when <- format(Sys.time(), "%Y-%m-%d %H:%M")
    saved <- list(time = when, engine = ENGINE[c("engine", "r", "packages")], params = q$params, state = q$state)
    size <- tryCatch(save_into_html(wire_result(r, extra = list(saved = saved), compact = TRUE)), error = function(e) e)
    if (inherits(size, "error")) return(jresp(500L, list(error = conditionMessage(size))))
    log_line(sprintf("saved results into %s (%.1f MB)", basename(html_path), size / 1e6))
    return(jresp(200L, list(ok = TRUE, time = when, file = basename(html_path), size = size)))
  }
  jresp(404L, list(error = "not found"))
}

srv <- startServer("127.0.0.1", port, list(call = function(req) tryCatch(handle(req), error = function(e) jresp(500L, list(error = conditionMessage(e))))))
log_line("QuantView R engine: http://127.0.0.1:", port, "/  (", if (is.null(html_path)) "New Experiment" else basename(html_path), ")")
while (TRUE) service(100)
