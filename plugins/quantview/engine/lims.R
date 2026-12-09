# QuantView `lims` step: find a project's PAMLIMS order and read its sample list (engine/pamlims.R), written as JSON for the
# Python side, which saves it as the LIMS export (order_<n>_sample_details.xlsx).
#   Rscript engine/lims.R --project=11504 --out=x.json      (or --order=11528)
# Read only: logs in, GETs the search and order pages. The LIMS's own Excel buttons (write_/send_..._spreadsheet) are not called.
args <- commandArgs(trailingOnly = TRUE)
arg <- function(k) { v <- sub(paste0("^--", k, "="), "", grep(paste0("^--", k, "="), args, value = TRUE)); if (length(v)) v[1] else "" }
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
SPQC_RE <- "spqc|pool"
source(file.path(here, "pamlims.R"))
out <- arg("out"); project <- arg("project"); order <- arg("order")
res <- tryCatch({
  s <- pamlims_session(); on.exit(s$close(), add = TRUE)
  found <- if (nzchar(order)) NULL else pamlims_find_orders(project, session = s)
  if (!nzchar(order) && nrow(found) == 1) order <- found$order_id
  r <- list(ok = TRUE, project = project, orders = if (is.null(found)) list() else found, hits = I(attr(found, "hits") %||% character(0)))
  if (nzchar(order)) {
    d <- pamlims_parse_order(s$get("order", list(id = order)))
    if (is.null(d)) stop("PAMLIMS order ", order, ": the page has no order data (no access, or the LIMS page changed)", call. = FALSE)
    l <- pamlims_to_lims(d)
    l$details <- lapply(d$details, pamlims_unwrap)
    l$customer_email <- NULL
    r$order <- l
  }
  r
}, error = function(e) list(ok = FALSE, error = conditionMessage(e)))
writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, dataframe = "rows", na = "null", null = "null", pretty = TRUE), out)
