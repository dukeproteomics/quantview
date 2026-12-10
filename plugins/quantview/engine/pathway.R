# QuantView Pathway (user, 2026-12-09: "build the Pathway view and whatever else we came up with, stringDB is very important").
# Copied from the DPDP pipeline (never edited there): pipeline/string_api.R (the STRING client, the annotation files, GO slim,
# GO ancestors) and pipeline/steps/11_pathway.R + options/11_pathway.R (the analysis, chosen with the user on 2026-11-13):
#   - over-representation through STRING for the Up and the Down proteins of each comparison separately, against the proteins
#     tested in that comparison (the measured proteome, not the genome);
#   - the STRING network of the hits, Louvain clusters on the confidence scores and what each cluster is enriched for;
#   - GSEA (fgsea): every tested protein ranked by sign(FC) x -log10(p), STRING's annotation file of the species;
#   - GO with the hierarchy (topGO weight01) and similar terms grouped (GOSemSim, Wang);
#   - the GO slim profile (GO Consortium's generic slim) with Fisher's test of Up / Down v the tested proteins;
#   - term members among the tested proteins for the drill-down (volcano, heatmap, table on the page).
# QuantView addition (Scaffold's GO annotation columns and GO filter, from the manuals): every protein's GO slim categories.
# Only accessions / STRING ids go to string-db.org (the version's stable address); no intensities. Runs as a background job
# (engine/server.R /api/pathway); proteins are referred to by their QuantView index (pi) in the result.

STRING_CALLER <- "quantview"
`%||%` <- function(a, b) if (is.null(a) || !length(a) || identical(a, "")) b else a

string_version <- function() {
  r <- httr::GET("https://string-db.org/api/json/version", httr::timeout(30))
  httr::stop_for_status(r)
  v <- jsonlite::fromJSON(httr::content(r, "text", encoding = "UTF-8"))
  list(version = v$string_version[1], base = v$stable_address[1])
}

string_post <- function(base, path, body, tries = 3) {
  body$caller_identity <- STRING_CALLER
  for (k in seq_len(tries)) {
    r <- tryCatch(httr::POST(paste0(base, "/api/json/", path), body = body, encode = "form", httr::timeout(180)), error = function(e) e)
    Sys.sleep(1)   # STRING: one request at a time, short pause
    if (!inherits(r, "error") && httr::status_code(r) == 200) {
      txt <- httr::content(r, "text", encoding = "UTF-8")
      return(if (nzchar(txt)) jsonlite::fromJSON(txt) else data.frame())
    }
    if (!inherits(r, "error") && httr::status_code(r) == 404 && grepl("nothing found", httr::content(r, "text", encoding = "UTF-8"))) return(data.frame())   # none of the ids is known
    msg <- if (inherits(r, "error")) conditionMessage(r) else paste("HTTP", httr::status_code(r), substr(httr::content(r, "text", encoding = "UTF-8"), 1, 200))
    if (k == tries) stop("STRING ", path, " failed: ", msg, call. = FALSE)
    Sys.sleep(5 * k)
  }
}

string_map <- function(base, accessions, species, chunk = 1000) {
  acc <- unique(accessions[!is.na(accessions) & nzchar(accessions)])
  out <- list()
  for (s in split(acc, ceiling(seq_along(acc) / chunk))) {
    r <- string_post(base, "get_string_ids", list(identifiers = paste(s, collapse = "\r"), species = species, limit = 1, echo_query = 1))
    if (NROW(r)) out[[length(out) + 1]] <- data.frame(query = r$queryItem, string_id = r$stringId, name = r$preferredName, stringsAsFactors = FALSE)
  }
  m <- if (length(out)) do.call(rbind, out) else data.frame(query = character(0), string_id = character(0), name = character(0))
  m[!duplicated(m$query), ]
}

string_enrich <- function(base, ids, background, species) {
  r <- string_post(base, "enrichment", list(identifiers = paste(ids, collapse = "\r"), background_string_identifiers = paste(background, collapse = "\r"),
                                            species = species))
  if (!NROW(r)) return(data.frame())
  r
}

string_network <- function(base, ids, species, required_score = 400, network_type = "functional") {
  r <- string_post(base, "network", list(identifiers = paste(ids, collapse = "\r"), species = species, required_score = required_score,
                                          network_type = network_type))
  if (!NROW(r)) return(data.frame(a = character(0), b = character(0), score = numeric(0)))
  data.frame(a = r$stringId_A, b = r$stringId_B, score = r$score, stringsAsFactors = FALSE)
}

string_link <- function(base, ids, species, required_score = 400, network_type = "functional") {
  r <- tryCatch(string_post(base, "get_link", list(identifiers = paste(ids, collapse = "\r"), species = species, required_score = required_score,
                                                   network_flavor = "confidence", network_type = network_type)), error = function(e) NULL)
  if (is.null(r) || !length(r)) return(NA_character_)
  as.character(unlist(r))[1]
}

STRING_TAXA <- c("Homo sapiens" = 9606, "Mus musculus" = 10090, "Rattus norvegicus" = 10116, "Saccharomyces cerevisiae" = 4932,
                 "Escherichia coli" = 511145, "Cryptococcus neoformans" = 214684, "Cryptococcus deneoformans" = 214684,
                 "Arabidopsis thaliana" = 3702, "Drosophila melanogaster" = 7227, "Danio rerio" = 7955, "Caenorhabditis elegans" = 6239,
                 "Bos taurus" = 9913, "Sus scrofa" = 9823, "Gallus gallus" = 9031, "Macaca mulatta" = 9544, "Xenopus laevis" = 8355,
                 "Schizosaccharomyces pombe" = 4896, "Bacillus subtilis" = 224308, "Pseudomonas aeruginosa" = 208964,
                 "Staphylococcus aureus" = 93061, "Mycobacterium tuberculosis" = 83332, "Candida albicans" = 237561, "Plasmodium falciparum" = 36329)
org2 <- function(o) vapply(strsplit(trimws(sub(" \\(.*$", "", ifelse(is.na(o), "", o))), " "), function(w) paste(head(w, 2), collapse = " "), "")

STRING_FILE_CATEGORIES <- c("Biological Process (Gene Ontology)" = "Process", "Molecular Function (Gene Ontology)" = "Function",
  "Cellular Component (Gene Ontology)" = "Component", "Reactome Pathways" = "RCTM", "WikiPathways" = "WikiPathways",
  "Annotated Keywords (UniProt)" = "Keyword", "Local Network Cluster (STRING)" = "NetworkNeighborAL", "Protein Domains (Pfam)" = "Pfam",
  "Protein Domains and Features (InterPro)" = "InterPro", "Protein Domains (SMART)" = "SMART", "Subcellular localization (COMPARTMENTS)" = "COMPARTMENTS",
  "Tissue expression (TISSUES)" = "TISSUES", "Disease-gene associations (DISEASES)" = "DISEASES", "KEGG Pathways" = "KEGG")
string_terms <- function(species, cache_dir, categories, version = "12.0", prog = function(...) NULL) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cache_dir, sprintf("%s.protein.enrichment.terms.v%s.txt.gz", species, version))
  if (!file.exists(f) || file.size(f) < 1000) {
    url <- sprintf("https://stringdb-downloads.org/download/protein.enrichment.terms.v%s/%s.protein.enrichment.terms.v%s.txt.gz", version, species, version)
    prog(sprintf("Downloading STRING's annotation of species %s (once; kept in %s)", species, cache_dir))
    tmp <- paste0(f, ".part"); r <- httr::GET(url, httr::write_disk(tmp, overwrite = TRUE), httr::timeout(900))
    if (httr::status_code(r) != 200) { unlink(tmp); stop("STRING annotation download failed (HTTP ", httr::status_code(r), "): ", url, call. = FALSE) }
    file.rename(tmp, f)
  }
  d <- data.table::fread(f, sep = "\t", header = TRUE, quote = "", showProgress = FALSE)
  names(d) <- c("id", "category", "term", "description")
  d$category <- unname(STRING_FILE_CATEGORIES[d$category])
  as.data.frame(d[!is.na(d$category) & d$category %in% categories, ])
}

goslim_generic <- function(cache_dir) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cache_dir, "goslim_generic.obo")
  if (!file.exists(f) || file.size(f) < 1000) {
    r <- httr::GET("https://current.geneontology.org/ontology/subsets/goslim_generic.obo", httr::write_disk(paste0(f, ".part"), overwrite = TRUE), httr::timeout(120))
    if (httr::status_code(r) != 200) { unlink(paste0(f, ".part")); stop("GO slim download failed (HTTP ", httr::status_code(r), ")", call. = FALSE) }
    file.rename(paste0(f, ".part"), f)
  }
  x <- readLines(f, warn = FALSE)
  starts <- which(x == "[Term]"); ends <- c(starts[-1] - 1, length(x))
  t <- do.call(rbind, lapply(seq_along(starts), function(k) { b <- x[starts[k]:ends[k]]
    g <- function(tag) sub(paste0("^", tag, ": "), "", grep(paste0("^", tag, ": "), b, value = TRUE)[1])
    data.frame(term = g("id"), name = g("name"), ns = g("namespace"), obsolete = any(b == "is_obsolete: true"), stringsAsFactors = FALSE) }))
  t <- t[!t$obsolete & grepl("^GO:", t$term) & !t$term %in% c("GO:0008150", "GO:0003674", "GO:0005575"), ]
  t$ont <- c(biological_process = "BP", molecular_function = "MF", cellular_component = "CC")[t$ns]
  t[!is.na(t$ont), c("term", "name", "ont")]
}

go_propagate <- function(an) {
  if (!NROW(an)) return(an)
  anc <- list(Process = GO.db::GOBPANCESTOR, Function = GO.db::GOMFANCESTOR, Component = GO.db::GOCCANCESTOR)
  out <- lapply(names(anc), function(cat_) { a <- an[an$category == cat_, c("id", "term")]; if (!nrow(a)) return(NULL)
    u <- unique(a$term); m <- AnnotationDbi::mget(u, anc[[cat_]], ifnotfound = NA)
    lk <- data.frame(term = rep(u, lengths(m)), anc = unlist(m, use.names = FALSE), stringsAsFactors = FALSE)
    lk <- lk[!is.na(lk$anc) & lk$anc != "all", ]
    e <- merge(a, lk, by = "term")
    r <- unique(rbind(a, data.frame(id = e$id, term = e$anc, stringsAsFactors = FALSE)))
    cbind(r, category = cat_) })
  do.call(rbind, out)[, c("id", "category", "term")]
}

PATHWAY_CATEGORY_NAMES <- c(Process = "GO process", Function = "GO function", Component = "GO component", KEGG = "KEGG", RCTM = "Reactome",
  WikiPathways = "WikiPathways", Keyword = "UniProt keyword", NetworkNeighborAL = "STRING cluster", Pfam = "Pfam", InterPro = "InterPro",
  SMART = "SMART", COMPARTMENTS = "Compartments", TISSUES = "Tissues", DISEASES = "Diseases", HPO = "Human phenotype", PMID = "Publications")
tf <- function(x) isTRUE(x) || identical(x, "true") || identical(x, 1L) || identical(x, 1)
pathway_categories <- function(s) c(
  if (tf(s$go)) c("Process", "Function", "Component"), if (tf(s$kegg)) "KEGG", if (tf(s$reactome)) "RCTM", if (tf(s$wiki)) "WikiPathways",
  if (tf(s$keywords)) "Keyword", if (tf(s$clusters)) "NetworkNeighborAL", if (tf(s$domains)) c("Pfam", "InterPro", "SMART"),
  if (tf(s$other)) c("COMPARTMENTS", "TISSUES", "DISEASES", "HPO", "PMID"))

# q: list(settings, prot = list(pi, acc, gene, org, added), comps = list(list(name, rows (0-based into prot), fc, p, padj, call)))
qv_pathway <- function(q, cache_dir, prog = function(msg) cat(msg, "\n")) {
  s <- q$settings; pr <- q$prot; taxon <- as.integer(s$species); cats <- pathway_categories(s)
  if (!length(cats)) stop("Pick at least one database.")
  fdr_cut <- as.numeric(s$fdr %||% 0.05); min_genes <- as.integer(s$minGenes %||% 3)
  v <- string_version(); sv <- gsub("[^0-9.]", "", v$version)
  prog(sprintf("STRING %s, species %d", v$version, taxon))
  acc1 <- sub("[;,].*", "", pr$acc)
  ot <- unname(STRING_TAXA[org2(pr$org)])
  keep_p <- rep(TRUE, length(acc1))
  if (tf(s$speciesOnly)) keep_p <- keep_p & (!nzchar(org2(pr$org)) | (!is.na(ot) & ot == taxon))
  if (tf(s$leaveAdded)) keep_p <- keep_p & !as.logical(pr$added)
  # STRING ids of every protein sent (cached per species and version)
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  cf <- file.path(cache_dir, sprintf("string_ids_%d_%s.csv", taxon, sv))
  m <- if (file.exists(cf)) utils::read.csv(cf, stringsAsFactors = FALSE) else data.frame(query = character(0), string_id = character(0), name = character(0))
  todo <- setdiff(unique(acc1[keep_p]), m$query)
  if (length(todo)) { prog(sprintf("Mapping %d accessions to STRING", length(todo))); m <- rbind(m, string_map(v$base, todo, taxon))
    miss <- setdiff(todo, m$query); if (length(miss)) m <- rbind(m, data.frame(query = miss, string_id = NA_character_, name = NA_character_))   # not in STRING: not asked again
    utils::write.csv(m, cf, row.names = FALSE) }
  sid_of_acc <- setNames(m$string_id, m$query); mm_ <- m[!is.na(m$string_id), ]; sname <- setNames(mm_$name, mm_$string_id)
  sid <- unname(sid_of_acc[acc1]); sid[!keep_p] <- NA
  code <- grepl("^[A-Z0-9]+_[A-Z0-9]+$", sname)   # STRING has only a UniProt code: show the gene from the data
  g_by <- setNames(pr$gene, sid); fix <- names(sname)[code]; fix <- fix[!is.na(g_by[fix]) & nzchar(g_by[fix])]; sname[fix] <- g_by[fix]
  prog(sprintf("STRING ids: %d of %d proteins", sum(!is.na(sid)), sum(keep_p)))

  # annotation file (GSEA, topGO, GO slim, term members); KEGG is not in STRING's downloads
  need_go <- tf(s$go) && (tf(s$topgo) || tf(s$goslim))
  ann <- tryCatch(string_terms(taxon, cache_dir, setdiff(union(cats, if (need_go) c("Process", "Function", "Component")), "KEGG"), sv, prog),
                  error = function(e) { prog(paste("STRING annotation file not available:", conditionMessage(e))); NULL })
  GOC <- c("Process", "Function", "Component")
  ann_go <- if (!is.null(ann) && any(ann$category %in% GOC)) { suppressPackageStartupMessages(library(GO.db)); go_propagate(ann[ann$category %in% GOC, ]) } else NULL
  slim <- if (tf(s$goslim) && !is.null(ann_go)) tryCatch(goslim_generic(cache_dir), error = function(e) { prog(paste("GO slim:", conditionMessage(e))); NULL }) else NULL
  onts <- c(BP = "Process", MF = "Function", CC = "Component")
  # every protein's GO slim categories (QuantView: Scaffold's GO columns and filter)
  slim_all <- if (!is.null(slim)) lapply(setNames(names(onts), names(onts)), function(o) { s_ <- slim[slim$ont == o, ]
    a <- ann_go[ann_go$category == onts[[o]] & ann_go$term %in% s_$term, ]
    lapply(seq_len(nrow(s_)), function(j) list(term = s_$term[j], name = s_$name[j], members = sort(unique(pr$pi[which(sid %in% a$id[a$term == s_$term[j]])])))) |>
      Filter(f = function(x) length(x$members) > 0) }) else NULL

  enrich_table <- function(ids, bg, i2pi) {
    if (length(ids) < 3) return(list(terms = list(), note = sprintf("%d mapped hit%s: too few to test (3 or more needed).", length(ids), if (length(ids) == 1) "" else "s")))
    e <- string_enrich(v$base, ids, bg, taxon)
    if (!NROW(e)) return(list(terms = list(), note = "No term is enriched (FDR < 0.05 in STRING)."))
    e <- e[e$category %in% cats & e$fdr <= fdr_cut & e$number_of_genes >= min_genes, ]
    if (!nrow(e)) return(list(terms = list(), note = "No term passes the FDR and minimum-hits cutoffs."))
    n <- length(ids); N <- length(bg)
    e <- e[order(e$fdr, -(e$number_of_genes / n) / (e$number_of_genes_in_background / N)), ]
    terms <- lapply(seq_len(nrow(e)), function(j) { h <- unlist(strsplit(paste(unlist(e$inputGenes[[j]]), collapse = ","), ","))
      list(category = e$category[j], source = unname(PATHWAY_CATEGORY_NAMES[e$category[j]]), term = e$term[j], description = e$description[j],
           hits = e$number_of_genes[j], size = e$number_of_genes_in_background[j],
           fold = round((e$number_of_genes[j] / n) / (e$number_of_genes_in_background[j] / N), 2), p = signif(e$p_value[j], 3), fdr = signif(e$fdr[j], 3),
           ids = unname(i2pi[h[h %in% names(i2pi)]])) })
    list(terms = terms, note = sprintf("%d terms (FDR <= %s, >= %d hits).", length(terms), fdr_cut, min_genes))
  }

  semd <- list(); nc <- length(q$comps)
  out <- lapply(seq_len(nc), function(i) {
    cp <- q$comps[[i]]; rows <- as.integer(cp$rows) + 1L
    fc <- as.numeric(cp$fc); pv <- as.numeric(cp$p); pa <- as.numeric(cp$padj); call <- as.integer(cp$call)
    if (identical(s$hits, "custom")) { pp <- if (identical(s$pType, "raw")) pv else pa
      call <- ifelse(!is.na(pp) & pp <= s$pCut & fc >= s$fcCut, 1L, ifelse(!is.na(pp) & pp <= s$pCut & fc <= -s$fcCut, -1L, 0L)) }
    d <- data.frame(row = rows, pi = pr$pi[rows], sid = sid[rows], fc = fc, p = pv, call = call, stringsAsFactors = FALSE)
    left_out <- sum(!keep_p[rows]); d <- d[keep_p[rows], ]
    d <- d[order(d$p), ]   # one row per STRING id: the most significant
    dm <- d[!is.na(d$sid) & !duplicated(d$sid), ]
    i2pi <- setNames(dm$pi, dm$sid)
    bg <- dm$sid; up <- dm$sid[dm$call > 0]; dn <- dm$sid[dm$call < 0]
    prog(sprintf("%s: %d tested (%d in STRING), %d Up, %d Down: over-representation", cp$name, nrow(d), length(bg), sum(d$call > 0), sum(d$call < 0)))
    eu <- enrich_table(up, bg, i2pi); ed <- enrich_table(dn, bg, i2pi)
    res <- list(name = cp$name, tested = nrow(d), mapped = length(bg), left_out = left_out,
                up = list(n = sum(d$call > 0), mapped = length(up), terms = eu$terms, note = eu$note),
                down = list(n = sum(d$call < 0), mapped = length(dn), terms = ed$terms, note = ed$note))
    # network of the hits (the smallest p first when there are more than the maximum)
    hits <- head(dm[dm$call != 0, ], as.integer(s$netMax %||% 300))
    if (nrow(hits) >= 2) {
      prog(sprintf("%s: STRING network of %d hits", cp$name, nrow(hits)))
      ids <- hits$sid
      e_ <- string_network(v$base, ids, taxon, s$score %||% 400, s$netType %||% "functional")
      e_ <- e_[e_$a %in% ids & e_$b %in% ids & e_$a != e_$b, ]
      if (nrow(e_)) e_ <- e_[!duplicated(t(apply(e_[, c("a", "b")], 1, sort))), , drop = FALSE]
      g <- igraph::graph_from_data_frame(e_, directed = FALSE, vertices = data.frame(name = ids))
      set.seed(1)
      cl <- if (igraph::ecount(g)) igraph::membership(igraph::cluster_louvain(g, weights = igraph::E(g)$score)) else setNames(seq_along(ids), ids)
      sizes <- table(cl); cl_rank <- match(as.character(cl), names(sort(sizes, decreasing = TRUE)))
      deg <- igraph::degree(g)
      xy <- matrix(0, length(ids), 2); con <- deg > 0
      if (sum(con) >= 2) { set.seed(1); g2 <- igraph::induced_subgraph(g, which(con)); xy[con, ] <- igraph::layout_with_fr(g2, weights = igraph::E(g2)$score) }
      if (any(!con)) { k <- which(!con); rng <- if (any(con)) range(xy[con, 1]) else c(0, 10); per <- max(1, ceiling(sqrt(length(k) * 3)))
        y0 <- if (any(con)) min(xy[con, 2]) - 0.08 * diff(range(xy[con, 2]) + c(0, 1)) - 1 else 0
        xy[k, 1] <- rng[1] + ((seq_along(k) - 1) %% per) * diff(rng + c(0, 1e-9)) / max(1, per - 1)
        xy[k, 2] <- y0 - ((seq_along(k) - 1) %/% per) * max(0.5, diff(rng) / per) }
      big <- sort(unique(cl_rank[cl_rank %in% which(as.integer(sort(sizes, decreasing = TRUE)) >= 5)]))
      clusters <- lapply(head(big, 8), function(k) { mem <- ids[cl_rank == k]
        e <- tryCatch(string_enrich(v$base, mem, bg, taxon), error = function(e) data.frame())
        top <- if (NROW(e)) { e <- e[e$category %in% cats & e$fdr <= fdr_cut, ]; head(e[order(e$fdr), ], 3) } else data.frame()
        list(cluster = k, size = length(mem), members = unname(i2pi[mem]),
             terms = if (NROW(top)) paste0(top$description, " (", unname(PATHWAY_CATEGORY_NAMES[top$category]), ", FDR ", signif(top$fdr, 2), ")") else list()) })
      cl_out <- ifelse(deg[ids] == 0, 0L, cl_rank)
      res$network <- list(nodes = list(pi = hits$pi, name = unname(sname[ids]), fc = signif(hits$fc, 4), p = signif(hits$p, 3), call = hits$call,
                                       cluster = as.integer(cl_out), degree = as.integer(deg[ids]), x = round(xy[, 1], 3), y = round(xy[, 2], 3)),
                          edges = list(a = match(e_$a, ids) - 1L, b = match(e_$b, ids) - 1L, score = e_$score), clusters = clusters,
                          link = string_link(v$base, ids, taxon, s$score %||% 400, s$netType %||% "functional"),
                          shown = nrow(hits), of = sum(dm$call != 0), score = s$score %||% 400, type = s$netType %||% "functional")
    }
    # GSEA
    if (tf(s$gsea) && !is.null(ann)) {
      prog(sprintf("%s: GSEA", cp$name))
      gcats <- setdiff(cats, "KEGG"); tt <- ann[ann$category %in% gcats, ]
      tdesc <- tt[!duplicated(tt$term), c("term", "category", "description")]
      dd <- dm[!is.na(dm$p) & !is.na(dm$fc), ]; ids <- dd$sid
      l2 <- sign(dd$fc) * log2(pmax(abs(dd$fc), 1))
      stat <- setNames(sign(dd$fc) * -log10(pmax(dd$p, 1e-300)) + l2 * 1e-6, ids)
      sets <- lapply(split(tt$id, tt$term), function(x) intersect(x, ids))
      gmin <- as.integer(s$gseaMin %||% 10); gmax <- as.integer(s$gseaMax %||% 500)
      sets <- sets[lengths(sets) >= gmin & lengths(sets) <= gmax]
      set.seed(1)
      # eps = 1e-10, not DPDP's 0: with strong data (11504: 1,336 hits) eps = 0 refines p-values far below 1e-10 for many sets and ran
      # past 16 minutes; p below 1e-10 is reported as 1e-10, which changes no FDR call
      g <- suppressWarnings(fgsea::fgseaMultilevel(sets, stat, minSize = gmin, maxSize = gmax, eps = 1e-10, nproc = 1))
      g <- g[!is.na(g$padj), ]; g <- g[order(g$padj, -abs(g$NES)), ]
      mt <- match(g$pathway, tdesc$term); ord <- order(stat, decreasing = TRUE); ranked <- names(stat)[ord]
      top <- head(seq_len(nrow(g)), 300)
      res$gsea <- list(n = length(stat), sets_tested = nrow(g), ranked_stat = round(unname(stat[ord]), 3), ranked_pi = unname(i2pi[ranked]),
        terms = lapply(top, function(j) list(category = tdesc$category[mt[j]], source = unname(PATHWAY_CATEGORY_NAMES[tdesc$category[mt[j]]]), term = g$pathway[j],
          description = tdesc$description[mt[j]], size = g$size[j], NES = round(g$NES[j], 3), p = signif(g$pval[j], 3), fdr = signif(g$padj[j], 3),
          leading = unname(i2pi[g$leadingEdge[[j]]]), ranks = sort(match(sets[[g$pathway[j]]], ranked) - 1L))),
        note = sprintf("%d of %d gene sets with FDR <= %s (%d up, %d down).", sum(g$padj <= fdr_cut), nrow(g), fdr_cut, sum(g$padj <= fdr_cut & g$NES > 0), sum(g$padj <= fdr_cut & g$NES < 0)))
    }
    # GO with the hierarchy (topGO weight01) and similar terms grouped
    if (tf(s$topgo) && tf(s$go) && !is.null(ann)) {
      prog(sprintf("%s: GO (topGO)", cp$name))
      suppressPackageStartupMessages({ library(topGO); library(GOSemSim) })
      hl <- list(up = up, down = dn); res_go <- list()
      for (o in names(onts)) {
        an <- ann[ann$category == onts[[o]] & ann$id %in% bg, ]
        g2go <- split(an$term, an$id); uni <- names(g2go)
        res_go[[o]] <- lapply(hl, function(h) {
          h <- intersect(h, uni)
          if (length(h) < 3) return(list(terms = list(), note = sprintf("%d annotated hits: too few to test.", length(h))))
          allg <- factor(as.integer(uni %in% h), levels = c(0, 1)); names(allg) <- uni
          gd <- suppressMessages(new("topGOdata", ontology = o, allGenes = allg, annot = annFUN.gene2GO, gene2GO = g2go, nodeSize = 5))
          rw <- suppressMessages(runTest(gd, algorithm = "weight01", statistic = "fisher")); rc <- suppressMessages(runTest(gd, algorithm = "classic", statistic = "fisher"))
          pw <- score(rw); pc <- score(rc)[names(pw)]; stt <- termStat(gd, names(pw))
          k <- names(pw)[pw <= as.numeric(s$topgoP %||% 0.01) & stt[names(pw), "Significant"] >= min_genes]
          if (!length(k)) return(list(terms = list(), note = sprintf("No GO term with weight01 p <= %s.", s$topgoP %||% 0.01)))
          t <- data.frame(term = k, description = unname(vapply(k, function(x) tryCatch(AnnotationDbi::Term(GO.db::GOTERM[[x]]), error = function(e) x), "")),
                          annotated = stt[k, "Annotated"], hits = stt[k, "Significant"], expected = round(stt[k, "Expected"], 2),
                          fold = round(stt[k, "Significant"] / pmax(stt[k, "Expected"], 1e-9), 2), p = signif(pw[k], 3), p_classic = signif(pc[k], 3), stringsAsFactors = FALSE)
          t <- t[order(t$p, -t$fold), ]
          mem <- genesInTerm(gd, t$term); t$group <- seq_len(nrow(t)); t$representative <- TRUE
          if (nrow(t) >= 2) {
            if (is.null(semd[[o]])) semd[[o]] <<- suppressMessages(godata(ont = o, computeIC = FALSE))
            mm <- suppressWarnings(mgoSim(t$term, t$term, semData = semd[[o]], measure = "Wang", combine = NULL)); mm[is.na(mm)] <- 0; diag(mm) <- 1
            cl <- cutree(hclust(as.dist(1 - mm[t$term, t$term]), method = "average"), h = 1 - as.numeric(s$topgoSim %||% 0.7))
            rep_of <- tapply(seq_len(nrow(t)), cl, min); t$group <- match(cl, unique(cl)); t$representative <- seq_len(nrow(t)) %in% rep_of
          }
          terms <- lapply(seq_len(nrow(t)), function(j) c(as.list(t[j, ]), list(ids = unname(i2pi[intersect(mem[[t$term[j]]], h)]),
                                                                              members = unname(i2pi[mem[[t$term[j]]]]))))
          list(terms = terms, note = sprintf("%d GO terms with weight01 p <= %s in %d groups (%d annotated hits of %d tested proteins).",
                                             nrow(t), s$topgoP %||% 0.01, length(unique(t$group)), length(h), length(uni)))
        })
      }
      res$go <- res_go
    }
    # GO slim profile
    if (!is.null(slim)) {
      up_i <- dm$sid[dm$call > 0]; dn_i <- dm$sid[dm$call < 0]
      res$slim <- lapply(setNames(names(onts), names(onts)), function(o) {
        a <- ann_go[ann_go$category == onts[[o]] & ann_go$id %in% bg, ]; annot <- unique(a$id)
        N <- length(annot); nU <- sum(up_i %in% annot); nD <- sum(dn_i %in% annot)
        s_ <- slim[slim$ont == o, ]
        rows_ <- lapply(seq_len(nrow(s_)), function(j) { m_ <- unique(a$id[a$term == s_$term[j]])
          if (!length(m_)) return(NULL)
          list(term = s_$term[j], description = s_$name[j], tested = length(m_), up = sum(up_i %in% m_), down = sum(dn_i %in% m_), members = unname(i2pi[m_])) })
        rows_ <- Filter(Negate(is.null), rows_)
        if (!length(rows_)) return(list(annotated = N, up = nU, down = nD, terms = list()))
        fp <- function(a_, n_, tt) if (!n_) NA else stats::fisher.test(matrix(c(a_, n_ - a_, tt - a_, N - n_ - tt + a_), 2), alternative = "greater")$p.value
        pu <- vapply(rows_, function(x) fp(x$up, nU, x$tested), 0); pd <- vapply(rows_, function(x) fp(x$down, nD, x$tested), 0)
        fu <- p.adjust(pu, "BH"); fd <- p.adjust(pd, "BH")
        for (j in seq_along(rows_)) rows_[[j]] <- c(rows_[[j]], list(p_up = signif(pu[j], 3), p_down = signif(pd[j], 3), fdr_up = signif(fu[j], 3), fdr_down = signif(fd[j], 3),
          pct_tested = round(100 * rows_[[j]]$tested / max(N, 1), 2), pct_up = round(100 * rows_[[j]]$up / max(nU, 1), 2), pct_down = round(100 * rows_[[j]]$down / max(nD, 1), 2)))
        rows_ <- rows_[order(-vapply(rows_, function(x) x$tested, 0))]
        list(annotated = N, up = nU, down = nD, terms = rows_)
      })
    }
    # term members among the tested proteins (drill-down): STRING's annotation file; STRING's own hits always count; KEGG (not in the
    # downloads) and terms the file misses: only the hits (partial)
    want <- unique(c(vapply(res$up$terms, `[[`, "", "term"), vapply(res$down$terms, `[[`, "", "term"), if (!is.null(res$gsea)) vapply(res$gsea$terms, `[[`, "", "term")))
    a <- if (!is.null(ann) && length(want)) ann[ann$term %in% want & ann$id %in% bg, ] else NULL
    members <- if (NROW(a)) lapply(split(a$id, a$term), function(x) sort(unique(unname(i2pi[x])))) else list()
    partial <- character(0)
    for (dd_ in c("up", "down")) for (tm in res[[dd_]]$terms) { f <- members[[tm$term]] %||% integer(0)
      if (!length(f) || mean(tm$ids %in% f) < 0.9) { members[[tm$term]] <- sort(unique(tm$ids)); partial <- c(partial, tm$term) } else members[[tm$term]] <- sort(unique(c(f, tm$ids))) }
    res$members <- members; res$partial <- unique(partial)
    res
  })
  list(made = format(Sys.time(), "%Y-%m-%d %H:%M"), string = v, species = taxon, categories = cats, category_names = as.list(PATHWAY_CATEGORY_NAMES[cats]),
       settings = s, names = { ok <- !is.na(sid); setNames(as.list(unname(sname[sid[ok]])), pr$pi[ok]) }, mapped = sum(!is.na(sid)), sent = sum(keep_p), comps = out, slim_all = slim_all,
       annotation = !is.null(ann))
}
