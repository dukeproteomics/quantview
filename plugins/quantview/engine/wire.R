# Binary messages between the browser and the R engine (same layout both ways; viewer/engine.js is the other side):
#   bytes 0-3  header length H (uint32, little endian), bytes 4-7 unused
#   bytes 8..  JSON header (space padded to a multiple of 8): scalars, plus "blocks": {name: {type, offset, length}}
#   then the blocks, each starting at a multiple of 8 after the header. Types: f32, f64, i32, u8, i8. Matrices are row-major.
#   q16 (saved files only): log2 values as uint16, code = round((x + 10) * 1000) + 1, 0 = missing (0.0005 log2 resolution, -10..55).

WIRE_SIZE <- c(f32 = 4L, f64 = 8L, i32 = 4L, u8 = 1L, i8 = 1L, q16 = 2L)

wire_unpack <- function(raw) {
  hl <- readBin(raw[1:4], "integer", size = 4, endian = "little")
  h <- jsonlite::fromJSON(rawToChar(raw[9:(8 + hl)]), simplifyVector = FALSE)
  base <- 8 + hl; out <- list()
  for (nm in names(h$blocks)) { b <- h$blocks[[nm]]; sz <- WIRE_SIZE[[b$type]]; len <- b$length
    if (len == 0) { out[[nm]] <- if (b$type %in% c("f32", "f64")) numeric(0) else integer(0); next }
    r <- raw[(base + b$offset + 1):(base + b$offset + len * sz)]
    out[[nm]] <- switch(b$type,
      f32 = readBin(r, "double", n = len, size = 4, endian = "little"),
      f64 = readBin(r, "double", n = len, size = 8, endian = "little"),
      i32 = readBin(r, "integer", n = len, size = 4, endian = "little"),
      u8 = as.integer(r),
      i8 = readBin(r, "integer", n = len, size = 1, signed = TRUE),
      q16 = { k <- readBin(r, "integer", n = len, size = 2, signed = FALSE, endian = "little"); v <- (k - 1) / 1000 - 10; v[k == 0] <- NA; v }) }
  h$blocks <- NULL
  list(header = h, blocks = out)
}

# blocks: named list of list(type, data); matrices are written row by row
wire_pack <- function(header, blocks) {
  meta <- list(); parts <- list(); off <- 0L
  for (nm in names(blocks)) { b <- blocks[[nm]]; x <- b$data
    if (is.matrix(x)) x <- as.vector(t(x))
    r <- switch(b$type,
      f32 = writeBin(as.double(x), raw(), size = 4, endian = "little"),
      f64 = writeBin(as.double(x), raw(), size = 8, endian = "little"),
      i32 = writeBin(as.integer(x), raw(), size = 4, endian = "little"),
      u8 = as.raw(as.integer(x)),
      i8 = writeBin(as.integer(x), raw(), size = 1),
      q16 = { k <- round((as.double(x) + 10) * 1000) + 1; k[is.na(k)] <- 0; writeBin(as.integer(pmin(pmax(k, 1), 65535) * (k > 0)), raw(), size = 2, endian = "little") })
    pad <- (8L - length(r) %% 8L) %% 8L; if (pad) r <- c(r, raw(pad))
    meta[[nm]] <- list(type = b$type, offset = off, length = length(x)); parts[[length(parts) + 1]] <- r; off <- off + length(r) }
  header$blocks <- if (length(meta)) meta else structure(list(), names = character(0))
  j <- charToRaw(enc2utf8(as.character(jsonlite::toJSON(header, auto_unbox = TRUE, digits = NA, null = "null", na = "null"))))
  pad <- (8L - length(j) %% 8L) %% 8L; if (pad) j <- c(j, rep(as.raw(32L), pad))
  c(writeBin(length(j), raw(), size = 4, endian = "little"), raw(4), j, unlist(parts, use.names = FALSE))
}

# the browser's input message -> the chain's input
wire_input <- function(msg) {
  h <- msg$header; b <- msg$blocks; n <- h$n; m <- h$m
  groups <- lapply(h$groups, function(g) list(name = g$name, spqc = isTRUE(g$spqc), cols = unlist(g$cols) + 1L))
  ns <- list(); for (nm in grep("^ns\\.", names(b), value = TRUE)) ns[[sub("^ns\\.", "", nm)]] <- b[[nm]]
  rt <- b$rt; rt[is.nan(rt)] <- NA
  list(Q = matrix(b$Q, n, m, byrow = TRUE), n = n, m = m, groups = groups, prot = b$prot, nProt = h$nProt, rt = rt,
       normSubsets = ns, contam = b$contam, test = b$test, version = h$version, id = h$id)
}

# a chain result -> the browser's result message (the same fields as the JS worker's result)
wire_result <- function(r, extra = list(), compact = FALSE) {   # compact: precursor tables as q16 (saved files)
  s <- r$stats; R <- r$prot
  hdr <- c(extra, list(steps = r$steps, noiseCut = r$noiseCut, noiseAuto = r$noiseAuto, misCut = r$misCut, off = r$off, tmm = r$tmm, tmmIn = r$tmmIn,
                       nSubset = r$nSubset, dpc = r$dpc, t = r$t, engine = "R"))
  lt <- if (compact) "q16" else "f32"
  bl <- list(keep = list(type = "i32", data = r$keep - 1L), Lf = list(type = lt, data = r$Lf), Ln = list(type = lt, data = r$Ln),
             Li = list(type = lt, data = r$Li), imp = list(type = "u8", data = 1L * r$imp),
             prot.rows = list(type = "i32", data = R$rows), prot.M = list(type = if (is.null(R$se)) "f32" else "f64", data = R$M), prot.np = list(type = "i32", data = R$np),
             meas = list(type = "u8", data = 1L * r$meas))
  # DPC-Quant: values and standard errors in full precision, so the browser's dpcDE (limpa.js, saved files) matches R (float32 moves p by ~2e-5)
  if (!is.null(R$se)) bl$prot.se <- list(type = "f64", data = unname(as.matrix(R$se)))
  if (!is.null(s)) {
    hdr$stats <- s[c("num", "den", "test", "up", "down", "upA", "downA", "tested")]
    for (k in c("fc", "p", "padj", "mf", "cvN", "cvD")) bl[[paste0("stats.", k)]] <- list(type = "f64", data = s[[k]])
    bl$stats.keepMF <- list(type = "u8", data = 1L * s$keepMF); bl$stats.call <- list(type = "i8", data = s$call)
  }
  hdr$comps <- lapply(seq_along(r$comps), function(k) { c <- r$comps[[k]]   # Compare: one entry per comparison (valid = FALSE: groups not usable)
    if (is.null(c)) return(list(valid = FALSE))
    for (x in c("fc", "p", "padj", "mf", "cvN", "cvD")) bl[[sprintf("c%d.%s", k - 1, x)]] <<- list(type = "f64", data = c[[x]])
    bl[[sprintf("c%d.keepMF", k - 1)]] <<- list(type = "u8", data = 1L * c$keepMF); bl[[sprintf("c%d.call", k - 1)]] <<- list(type = "i8", data = c$call)
    c(c[c("num", "den", "test", "up", "down", "upA", "downA", "tested")], list(valid = TRUE)) })
  wire_pack(hdr, bl)
}
