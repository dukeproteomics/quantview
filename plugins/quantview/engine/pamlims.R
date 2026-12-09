# Copied from the DPDP pipeline (Claude_Shiny/pipeline/pamlims.R, 2026-12-09); QuantView's `lims` command (engine/lims.R) uses it.
# PAMLIMS order -> the same structure as ss_read_lims() (samplesheet.R), read from the order page (step 00_samplesheet --order).
#
# Login: POST https://staff.pamlims.net/log_in_for_visitor {email_address, password} (as the app's Shiny_PamLims.R), with this
# account's credentials file $QUANTVIEW_PAMLIMS_CREDENTIALS, else $DPDP_PAMLIMS_CREDENTIALS (default ~/.pamlims_credentials.rds,
# shared with the DPDP pipeline; make it with `python3 -m quantview lims-login`). The app's own file (PAMLIMS_LOGIN_PATH) is not used: it belongs to the app's account.
# Page: GET /order?id=<order>. The page hands the whole order to its OrderPageContent component as a JSON string
# (vuetilities.instantiateEntryComponent("OrderPageContent", "<json>")); values are wrapped as String(...) / Date(...).
# Checked 2026-12-08 against the Excel exports of orders 11503, 11548, 11528, 11550: same IDs in the same order, names, notes,
# solvent, volume, pH, project, customer and PI (principalInvestigator = the order's PI; principalInvestigators = all the
# customer's PIs). The Excel button's endpoints (write_/send_sample_details_spreadsheet_for_user) are not called.
# Finding the order from a project number (pamlims_find_orders): the site's search (GET /search?query=<project>&within=["Orders"],
# the Query page) is a keyword search, so its hits include other orders that mention the number (e.g. order #11488 belongs to
# project 11470); each hit's order page is read and only orders whose projectNumber equals the project are kept. Checked
# 2026-12-08 on projects 11485, 11488, 11504, 11531, 11625: one match each, the right order.
# Nothing is written but the cookie jar (a temp file, deleted when the session ends); the password is never printed or logged.

PAMLIMS_URL <- "https://staff.pamlims.net"
# page sample keys -> the export's column names
PAMLIMS_COLS <- c(id = "ID", name = "Name", notes = "Notes", solvent = "Solvent", volume = "Volume", quantity = "Quantity",
                  ph = "pH", wetWeight = "Wet weight", beadVolume = "Bead volume", residualBuffer = "Residual buffer")

pamlims_cred_path <- function() Sys.getenv("QUANTVIEW_PAMLIMS_CREDENTIALS",
  Sys.getenv("DPDP_PAMLIMS_CREDENTIALS", file.path(Sys.getenv("HOME"), ".pamlims_credentials.rds")))

pamlims_unwrap <- function(v) {
  if (is.null(v)) return(NA_character_)
  if (is.character(v)) return(sub("^(?:String|Date)\\((.*)\\)$", "\\1", v, perl = TRUE))
  v
}

# A logged-in session: list(get = function(path, query) -> HTML, close = function()).
pamlims_session <- function() {
  cp <- pamlims_cred_path()
  if (!file.exists(cp)) stop("No PAMLIMS login for this account (", cp, "). Make it in a terminal: python3 -m quantview lims-login", call. = FALSE)
  cr <- tryCatch(readRDS(cp), error = function(e) stop("Cannot read the PAMLIMS login file ", cp, ": ", conditionMessage(e), call. = FALSE))
  if (!nzchar(cr$email %||% "") || !nzchar(cr$password %||% "")) stop("The PAMLIMS login file has no email or password: run python3 -m quantview lims-login again", call. = FALSE)
  jar <- tempfile(fileext = ".cookies")
  login <- httr2::request(PAMLIMS_URL) |> httr2::req_url_path("log_in_for_visitor") |> httr2::req_cookie_preserve(jar) |>
    httr2::req_body_json(list(email_address = cr$email, password = cr$password)) |> httr2::req_timeout(30) |>
    httr2::req_error(is_error = function(r) FALSE) |> httr2::req_perform()
  rm(cr)
  if (httr2::resp_status(login) >= 400) { unlink(jar); stop("PAMLIMS login failed (HTTP ", httr2::resp_status(login), "): check the login with python3 -m quantview lims-login", call. = FALSE) }
  get <- function(path, query = list()) {
    r <- httr2::request(PAMLIMS_URL) |> httr2::req_url_path(path) |> httr2::req_url_query(!!!query) |> httr2::req_cookie_preserve(jar) |>
      httr2::req_timeout(30) |> httr2::req_error(is_error = function(r) FALSE) |> httr2::req_perform()
    if (httr2::resp_status(r) >= 400) stop("PAMLIMS /", path, ": HTTP ", httr2::resp_status(r), call. = FALSE)
    httr2::resp_body_string(r, encoding = "UTF-8")
  }
  list(get = get, close = function() unlink(jar))
}

pamlims_order <- function(order_id, session = NULL) {
  order_id <- as.character(order_id)
  if (!grepl("^[0-9]+$", order_id)) stop("The order ID must be a number (got '", order_id, "')", call. = FALSE)
  if (is.null(session)) { session <- pamlims_session(); on.exit(session$close(), add = TRUE) }
  d <- pamlims_parse_order(session$get("order", list(id = order_id)))
  if (is.null(d)) stop("PAMLIMS order ", order_id, ": the page has no order data. Not logged in, no access to this order, or the LIMS page changed (engine/pamlims.R).", call. = FALSE)
  if (!identical(as.character(d$id), order_id)) stop("PAMLIMS returned order ", d$id, " for order ", order_id, call. = FALSE)
  pamlims_to_lims(d)
}

# The orders of a project: search hits whose order page has this projectNumber. Returns a data.frame (one row per matching order)
# with attribute "hits" (all search hits).
pamlims_find_orders <- function(project, session = NULL) {
  project <- as.character(project)
  if (!grepl("^[0-9]+$", project)) stop("The project number must be a number (got '", project, "')", call. = FALSE)
  if (is.null(session)) { session <- pamlims_session(); on.exit(session$close(), add = TRUE) }
  hits <- character(0); page <- 1
  repeat {   # the search is paged
    sp <- pamlims_component(session$get("search", list(query = project, within = '["Orders"]', page = page)), "SearchPageContent")
    if (is.null(sp)) stop("PAMLIMS search: the page has no results data (the LIMS page changed? engine/pamlims.R)", call. = FALSE)
    res <- Filter(function(r) identical(pamlims_unwrap(r$manifestType), "Order"), sp$pageResults %||% list())
    hits <- unique(c(hits, vapply(res, function(r) as.character(r$manifestId), "")))
    if (!length(sp$pageResults) || length(hits) >= (sp$resultCount %||% 0) || page >= 20) break
    page <- page + 1
  }
  rows <- lapply(hits, function(o) {
    d <- pamlims_parse_order(session$get("order", list(id = o)))
    if (is.null(d) || !identical(as.character(d$projectNumber %||% ""), project)) return(NULL)
    pi <- d$principalInvestigator$name %||% if (isTRUE(d$customerIsPrincipalInvestigator)) d$customerName else NA_character_
    data.frame(order_id = as.character(d$id), project = project, status = pamlims_unwrap(d$status %||% NA_character_),
               customer = pamlims_unwrap(d$customerName %||% NA_character_), pi = pamlims_unwrap(pi), label = pamlims_unwrap(d$label %||% NA_character_),
               samples = length(d$samples), submitted = substr(pamlims_unwrap(d$submittedAt %||% ""), 1, 10), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(out)) out <- data.frame(order_id = character(0), project = character(0), status = character(0), customer = character(0),
                                      pi = character(0), label = character(0), samples = integer(0), submitted = character(0))
  attr(out, "hits") <- hits
  out
}

# The OrderPageContent JSON from the page's HTML (NULL if it isn't there).
pamlims_parse_order <- function(html) pamlims_component(html, "OrderPageContent")

# A page component's JSON (vuetilities.instantiateEntryComponent("<name>", "<json>")), NULL if it isn't there.
pamlims_component <- function(html, name) {
  m <- regmatches(html, regexec(sprintf('instantiateEntryComponent\\("%s", "((?:[^"\\\\]|\\\\.)*)"', name), html, perl = TRUE))[[1]]
  if (length(m) < 2) return(NULL)
  lit <- gsub("\\\\'", "'", m[2])                       # a JS string literal: \' is not a JSON escape
  txt <- tryCatch(jsonlite::fromJSON(paste0('"', lit, '"')), error = function(e) NULL)
  if (is.null(txt)) return(NULL)
  tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL)
}

pamlims_to_lims <- function(d) {
  sm <- d$samples
  if (!length(sm)) stop("PAMLIMS order ", d$id, " (project ", d$projectNumber %||% "?", ") has no samples in the LIMS: make the sample sheet by hand.", call. = FALSE)
  sm <- sm[order(vapply(sm, function(x) as.numeric(x$indexInOrder %||% NA), 0))]
  keys <- intersect(names(PAMLIMS_COLS), unique(unlist(lapply(sm, names))))
  t <- as.data.frame(lapply(setNames(keys, PAMLIMS_COLS[keys]), function(k)
    vapply(sm, function(x) { v <- pamlims_unwrap(x[[k]]); if (length(v) != 1 || is.na(v)) NA_character_ else trimws(as.character(v)) }, "")),
    check.names = FALSE, stringsAsFactors = FALSE)
  t <- t[!is.na(t$ID) & nzchar(t$ID), c("ID", "Name", setdiff(names(t), c("ID", "Name"))), drop = FALSE]
  t$Name[is.na(t$Name)] <- ""
  pi <- d$principalInvestigator$name %||% if (isTRUE(d$customerIsPrincipalInvestigator)) d$customerName else NULL
  list(file = NA_character_, sheet = paste(pamlims_unwrap(d$details$sampleFormat %||% "?"), "(PAMLIMS order page)"),
       order_id = as.character(d$id), project = if (is.null(d$projectNumber)) NA_character_ else as.character(d$projectNumber),
       customer = pamlims_unwrap(d$customerName), pi = if (is.null(pi)) NA_character_ else pamlims_unwrap(pi),
       label = pamlims_unwrap(d$label), status = pamlims_unwrap(d$status),
       samples = t, spqc_ids = t$ID[grepl(SPQC_RE, t$Name, ignore.case = TRUE)])
}

`%||%` <- function(a, b) if (is.null(a)) b else a
