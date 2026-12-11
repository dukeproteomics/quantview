---
name: quantview
description: Build and open a QuantView file (the Scaffold-style quantitative DIA proteomics app) from a Spectronaut report and a DPDP SampleList. Use when an analyst wants to "make a QuantView", "QC my quant data", or look at groups, intensities, CVs, PCA, missing values and spike-ins of a new project.
---

# QuantView (Load, Organize, QC, Process)

```bash
cd <plugin>/   # the folder holding quantview/ and viewer/
python3 -m quantview start  [--dir <folder>]                       # the end user's way in: New Experiment page in the browser
                                                                  #   (1 report, 2 PAMLIMS sample list, 3 groups, 4 build)
python3 -m quantview detect --report <Report.tsv>                 # format + data level from the columns
python3 -m quantview lims   --report <Report.tsv> [--order <n>]    # step 1: project number from the report -> PAMLIMS order
                                                                  #   -> order_<n>_sample_details.xlsx next to the report
python3 -m quantview lims-login                                   # once per account: the analyst runs it in their own terminal
python3 -m quantview new    --report <Report.tsv> --samples <SampleList.xlsx> --dir <experiments/<name>>
python3 -m quantview build  --dir <experiments/<name>>            # -> <name>.quantview.html (offline, all data inside)
python3 -m quantview serve  --dir <experiments/<name>>            # R engine: opens http://127.0.0.1:8790/ (processing in R)
# In the page: Save results into the file (Process) -> the .html shows those R results to anyone, without the engine.
# build keeps saved results (--drop-results removes them).
```

- Step 1, `lims`: reads the project number from the run names (`..._OA10034_11504_092226`) and the file name, searches PAMLIMS,
  keeps the orders whose project number matches (order number ≠ project number: 11504 = order 11528), and writes the sample
  list in the LIMS export layout (same cells as the "download sample list" file). Read only; the LIMS Excel buttons are not
  called. An export already in the folder is not overwritten. Several orders: ask the analyst, rerun with `--order`. No login
  file: ask the analyst to type `! python3 -m quantview lims-login` (never ask for the password in the chat).
- Step 3 (New Experiment page): the DPDP Step 0 draft (`engine/samplesheet.R`, copied): one row per run, groups from the LIMS
  Name/Notes (`<group>_<n>` or repeats, cleaned to letters/digits/_), SPQC injections last, Replicate/Label in ID order, lab casein
  layout (1, 2, 1, 2 in ID order, SPQC 1.5). The analyst renames groups, sets a group for a LIMS # range, orders the groups; Load's
  checks run as they type, Save is blocked until they pass. Saves `<project>_SampleList_<mmddyy>.xlsx` next to the report.
  11504: the draft gives 9_14_51 / 9_14_55; renamed 51C / 55Ex it is identical to the hand-made sheet.
- Step 4 (New Experiment page): `make` (= new + build) writes `<name>.quantview.html` + setup.json (default: a QuantView folder
  next to the report; asks before replacing, and a rebuild drops results saved in the old file). Open in QuantView: the engine then
  serves that file at / (the New Experiment page stays at /new; File > New Experiment goes back).
- Group names / labels are never only in the browser: step 3 saves every change into its sheet once it passes the checks
  (after the first Save), and starts from a saved sheet next to the report instead of the PAMLIMS draft. Organize (with the
  engine) writes changes at once into setup.json, the sample sheet and the file (block qn-design, kept by `build`, dropped by
  `make`); samples matched by report column. Labels `<group>_<n>` follow a group rename; typed labels are kept.
- `new` matches every sheet row to its report column (Raw_Order) and checks the ID is in the run name; it prints problems.
  Fix the sheet (or make one with the DPDP Step 0 sample sheet) before building.
- Open the html in Chrome / Edge / Firefox (`xdg-open`). Views: Load (checks + Approve settings), Organize (drag samples
  between groups, colours, include, design matrix), QC (counts, distributions, correlation, CV, PCA, missing, spike-ins, RT).
- Process: the DPDP chain (filter, normalize, impute, roll up, statistics preview), computed by the R engine (`serve`; vsn and the limpa quantification only there) or, with the file opened directly, by the in-page fallback. Each step card has
  settings, a recommendation with its reason and before/after plots; the strip shows the effect on the final results. Pin A,
  change a setting, compare. "Compare all methods" runs the chain once per method. QC can show raw or processed data.
- Every Process step edits a draft (`st.pdraft`, one for the whole chain because limpa couples impute, roll up and test):
  steps with changes say "changes not applied"; **Apply** (in the step, or "Apply changes" in the pane title) recomputes once,
  Discard drops the draft. Go back to A and Restore saved apply at once.
- Saved results opened without the engine (user, 2026-12-11; the base of the customer file): the processing (filter to roll up) is
  the saved R result and read-only (`PROC.readOnly` = upstream settings as saved, `upstreamAsSaved`); comparisons, test and
  cutoffs stay live and are recomputed in the browser from the saved protein table (`savedResult`, `QP.stats`).
  - dpcDE runs offline via `viewer/limpa.js` (LIMPA.dpcDE, ported from limpa 1.4.2 / limma). It uses the saved DPC-Quant values,
    standard errors and measured flags (= limpa's n.observations > 0). wire.R saves DPC-Quant values and SEs as f64 (float32
    moved p by ~2e-5).
  - Moderated t (page and worker) uses LIMPA.moderated (limma lmFit + eBayes, zero variances floored, unequal df ->
    fitFDistUnequalDF1).
  - Checked on 11504 against R: dpcDE p within 1e-9 relative on 6 comparisons (2 v 3, merged groups, shuffled labels,
    no / single imputed, 300 proteins), identical prior df and calls. Browser offline = engine for dpcDE (999 / 347; swapped
    347 / 999) and moderated (330 / 1,021, BH 1,187).
  - Rows with identical values in a group: R's QR leaves ~1e-31 variance, so p can differ by ~1e-6 relative there.
  - "Try other processing settings in the browser" leaves this mode (JS chain, no limpa).
- No shared ("lab") defaults: each analyst's own, for every step ("My defaults: Use / Save these" in the steps pane; engine:
  `~/.config/quantview/defaults.json` key `proc`). Without saved defaults: filters off, factors from every precursor.
- Normalize "Factors from" (Choose…): Leave-out rules and Use-only rules (DPDP norm_exclude / norm_include), each a field
  (accession, gene, name, description with org=, peptide sequence, modification, contaminant list) + a case-insensitive pattern.
  A word search ("casein") ticks only the added material (contaminant list, spike-ins), not the sample's own proteins that share
  the word (casein kinases), and stores the ticked accessions exactly. Enrichment runs (>= 30% of precursors phospho / GlyGly /
  acetyl-K) start with "use only the modified precursors". The rule set's mask is sent with the chain input (`norm.subset` = its key).
- SL + TMM is one Normalize step: SL factors from the Factors-from precursors, then TMM factors from their SL-scaled measured
  values (missing = 0, edgeR drops those pairs); the total factor is applied before imputation (no "TMM after imputation", no
  TMM-from-imputed option: user, 2026-12-09). The factor plot's tooltip splits SL and TMM.
- Accept (every step): the analyst confirms a step as applied, also when nothing changed (e.g. impute None); "accepted" with
  the time in the step, logged as {"accepted": step, "setting", "warnings"}. Holds for the applied settings of that step and the
  earlier ones on this data and design: changing an earlier step or the design clears it. Disabled while changes are pending.
- Impute names: "limpa: no imputation; missing values handled by the detection model (DPC-Quant)" vs "None: leave missing values empty".
- Settings survive a reload and a rebuild: the browser keeps them under quantview:<name>:<precursors>x<samples> (not the build
  time; older build-time keys are read once), and with the engine also in <file>.state.json beside the .html (/api/state); the
  newer copy wins. Results are not kept there; the chain reruns on open.
- Compare (viewer/compare.js, spliced into viewer.js by build.py): comparisons in `stats.comps` ([{num: [groups], den: [groups]}];
  several groups on a side are pooled; SPQC is never a side), same draft / Apply / Accept as Process, computed in the same chain run
  (R qv_stats per comparison; JS the same). Left: builder (+ Add, + Every pair, swap, remove), test and cutoffs, summary (tested,
  up, down, BH, expected by chance from the flat p level, flagged added material, measured on one side only), checks. Tabs:
  volcano (hover, click; diamonds = added material, rings = one side only, stars), scatter (X / Y = a group mean, one sample or a
  comparison's log2 FC; coloured by the selected comparison's calls; x = y line, Pearson r), proteins table (filter, search, sort, star),
  heatmap (z-scores, average-linkage rows and samples, <= 400 proteins), Venn (2-3 comparisons, click a count for its proteins);
  the protein view (every comparison, value per sample, grey = no measured precursor) sits next to them, with the peptide plot of
  the DPDP app / pipeline 10e: each peptide's mean +- SD per group as log2 intensity or z-score (per peptide over the shown
  samples, as the app's peptide_zscore), in protein position order (PEP.PeptidePosition, packed as prec.pos) or by intensity, for
  the comparison's samples (+ SPQC) or all; or its precursors per sample. A peptide = sum of its normalized measured precursors.
  Zoom: drag across the peptides to show only that range (st.ppZoom, per protein and order); double-click or Reset zoom. The bar
  per sample zooms with the shared sample range (st.sZoom, below).
- Pop-out (compare.js): ⤢ on the volcano, scatter, heatmap, Venn (st.pop = "cmp": the tab with its protein view, tabs in the window
  header) and the protein view (st.pop = "prot") opens a big window in the page, redrawn at that size; ⤡ Back, Esc or a click on
  the backdrop puts it back. While popped out the plot is drawn only in the window (unique element ids); render() closes the
  window when no view filled it. Box zoom on the volcano and the scatter: drag a rectangle; double-click or Reset zoom goes back
  (st.zoom, keyed by plot, axes and comparison; not saved).
- QC tabs and Process plots: every card gets ⤢ (viewer.js cardPops; st.pop = "card:qc:<tab>:<n>" or "card:proc:<step>:<n>"):
  the tab's cards are drawn again in the big window with BIG = its size (plotW and the Process W return BIG.w, PH(h) the height)
  and only card n is shown; the page shows a placeholder. Box zoom (compare.js boxZoom, st.zoom) also on the QC pair plot, the CV
  scatter and the Process volcano; QC_.scatter clips its lines to the plot area.
- Zoom everywhere it makes sense: one shared sample range (st.sZoom; SZ(n) in viewer.js, charts.js zwrap/.czoom) on every
  per-sample bar and box plot (QC, Process, protein view): drag across samples in any of them and all show that range. Numeric
  x range (st.xZoom[key]; XZ(key), charts.js nwrap/.nzoom) on the density, missing-by-intensity, complete-vs-incomplete, RT drift,
  Process density, DPC curve and imputed histogram. Box zoom on the PCA scores. Row range on the Compare heatmap (vertical drag,
  st.hmZoom; a drag is not a cell click). bindZooms() runs after every render; double-click or Reset zoom goes back; not saved.
- Organize: the Samples table (editable in the window too) and the design matrix pop out (st.pop = "org:samples" / "org:dm").
- Detected_Imputed (DPDP's column; publish.js detCount/detStr): per protein, the measured precursors in each sample after the
  filters, "n.n.n" in sample order, "-" = none measured (that value is imputed or modelled). In the Final data table, after
  Precursors on the Normalized Data sheet (all samples) and on each comparison sheet (its own samples, as add_imputed_df), and as
  "k of n precursors measured" in the protein-view bar tips. The Raw Peptide Data sheet has it per peptide too (same rule: measured
  precursors after the filters, so a peptide the filters removed is all "-" even where it has raw values).
- Normalized Peptide Data sheet (export option ppep), as DPDP's peptide_<norm>: the filtered, normalized, imputed precursors (r.Li)
  summed per peptide (protein + stripped sequence; publish.js pepTable, cached on the result), with Precursors, Detected_Imputed and
  Position; after Normalized Data. The same table is Publish > Peptide data (pubPep): search (sequence too), filter (selected
  protein, of called / starred proteins, added material), sort, 100 per page, grey = no measured precursor, a row opens its
  protein view; pops out (st.pop = "pub:pep"). Counted in the browser from r.keep / r.Lf, so R and offline agree.
- Publish: the Final data table pops out with its protein view (st.pop = "pub:data"); search, filter, sort, star and paging work there.
- Pathway (viewer/pathway.js at the PATHWAY marker; engine/pathway.R, copied from DPDP pipeline/string_api.R + steps/11_pathway.R;
  user 2026-12-09: "stringDB is very important"): per applied comparison, Up and Down separately against the proteins tested in it:
  STRING over-representation (GO, KEGG, Reactome, WikiPathways, keywords, STRING clusters; options as DPDP's options/11_pathway.R),
  the STRING network of the hits (<= netMax by p; Louvain clusters with their top terms; box zoom; link to string-db.org), GSEA
  (fgsea, sign(FC) x -log10 p; eps 1e-10, not DPDP's 0, which ran past 16 min on 11504), topGO weight01 with GOSemSim groups, the
  GO slim profile, an overview across comparisons, and a drill-down of any term / cluster (volcano with box zoom, z-score heatmap,
  member table, protein view). Pop-out: st.pop = "pw". Only accessions go to STRING. Runs as a callr job (POST /api/pathway; the
  page polls GET /api/pathway; Stop cancels); job stdout/stderr go to files (an unread pipe blocked fgsea's progress bar). Result:
  <file>.pathway.json and the block qn-pathway in the file (kept by rebuilds), so it opens offline. Caches (STRING ids incl.
  unmapped, the species' annotation file, GO slim) in tools::R_user_dir("quantview", "cache"). STRING's keyword annotation online
  is richer than its download file, so keyword (and KEGG) term members are the hits only ("partial"). Organism detected from the
  protein groups each time (st.pw keeps only what the analyst changed). 11504 55Ex v 51C: 189 s; Down = mitochondrion / transit
  peptide, Up = phosphoprotein / cytosol / stress granule; 887 GSEA sets at FDR 0.05.
  Publish: Excel sheets Pathway About, C<n> Up / Down / GSEA / GO topGO / GO slim / network (export option pw); a Pathway paragraph
  in the methods; the Final data table gets a GO slim column and a GO category filter (Scaffold's GO columns and GO filter).
- Phospho (viewer/phospho.js at the PHOSPHO marker; engine/phospho.R, copied from DPDP pipeline/phospho_motifs.R + steps/12_phospho.R +
  options/12_phospho.R, and engine/kinase_library_run.py from pipeline/kinase_library_run.py; user 2026-12-10: "build the phospho step
  like DPDP"). Needs a phospho report: build reads EG.ProteinPTMLocations (first protein, S/T/Y entries = prec.site) and
  EG.PTMProbabilities [Phospho (STY)] (per phospho residue the highest probability over the runs = prec.lp; DPDP app localize_summary).
  Phospho files are a phosphopeptide analysis (user, 2026-12-10): viewer.js PHOS (prec.site present) turns the rows (P) into
  peptides (protein group + modified sequence; PROTS = the protein groups, prec.protOf the old index); each row keeps its protein's
  fields, gene = the label "GENE S48" (gname = the gene), site, mod, seq, loc (min over sites of the max over runs and precursors;
  DPDP Local2 = Y at >= 0.75), phos. The chain rolls precursors up to these rows and tests only the phosphopeptides (input block
  "test"; R qv_stats tst / JS stats test: untested rows get p NA, so adj p is over the phosphopeptides only; DPDP's PTM rule).
  Normalization defaults to the phospho precursors (ptmRun is always phospho when PHOS). Publish lists only the phosphopeptides
  (repRows) with Sites, Modified sequence, Localization; the methods say so. Pathway is off in phospho files (user: pathway analysis
  doesn't make sense for phosphopeptides) and points to Phospho. Settings key gets ":pep"; stars reset when rows change kind.
  No protein rollup (user, 2026-12-10: "precursors should get rolled up to peptide by summing only"): in PHOS the rollup is
  fixed to sum (ROLL_OPTS; coupleLimpa forces it, also on restored settings), limpa is not offered (IMP_OPTS; DPC-Quant is a
  protein model), defaults Perseus + sum + moderated t (engine and offline), no rollup "Compare all methods", PHOS texts in the
  recommendations. Labels go through ROW (one / many / Many / rollTo) and rowName(q) (gene + site + modified sequence +
  localization): Process metrics, CV / precursors-per plots and the metrics (rowUse) count phosphopeptides only; Compare table,
  tooltips, panel (precursors of the peptide, no peptide plot), heatmap, Venn say phosphopeptide; LEVELS = Peptides (modified /
  stripped sequence); Publish has no Peptide data tab or ppep sheet, methods "Phosphopeptide quantities". The step is named "Roll up to
  peptides" (STEPS; card "4. Roll up to peptides (peptide-centric)") in the log, Publish settings and Export.
  Localization per site (user, 2026-12-10; the DPDP app's Local / Local2, max over runs kept): each phosphopeptide row has
  sites [{s, p}] (EG.ProteinPTMLocations names paired with prec.lp in peptide order; without protein positions "S12 (peptide)"),
  cls Y / P / N at LOC_CUT 0.75, locTxt; loc = min (sorting). Shown by locHTML (green >= 0.75, red below) in tooltips, the Compare
  table + panel (filter any / Y / Y or P, st.cmpLoc), the Venn list, Publish (Site localization = numbers only, in Sites order,
  sorts by the lowest (user: the site has its own column); Localized; filters locY / locYP) and Excel (Site localization
  (lowest) numeric + (per site) text). All phosphopeptides are still tested (as DPDP; the user kept this). The Phospho step judges each site on its own
  (peps.lp per site; phospho.R keeps sites with p >= locMin, so good sites of P peptides count; site_table has loc; "localized"
  = tested phosphopeptides with a kept site). 11485: 71,693 sites, 53,105 at >= 0.75; Y / P / N 46,112 / 1,840 / 16,448; per-site
  rule 34,943 unique sites (was 34,861), 678 Up / 954 Down; Down still GCN2, DSTYK, PLK3, TLK1, GRK2.
  The cutoff is a setting (user, 2026-12-10; DPDP ptm_local): Load "Site localization ≥" (#ap-loc, phospho files only) sets
  st.locCut (persisted, in session files, run log "setting"), setLocCut() recomputes every class; LOC_CUT drives the colours,
  Compare / Publish filters and labels, locTip(), the methods, the Publish settings and the Parameters sheet
  (site_localization_cutoff). The Phospho view's locMin starts from it (phDefaults); changing it in Load clears st.ph.locMin.
  11485: Y = 46,112 at 0.75, 43,218 at 0.9; sites localized 53,105 at 0.75, 50,154 at 0.9.
  The Phospho view POSTs /api/phospho {settings, peps (tested phosphopeptides: id, acc, gene, site, loc), comps (per applied
  comparison the tested phosphopeptides' fc, p, padj, call)}; the job makes the sites (one per site, most significant peptide),
  UniProt windows (only accessions sent; cache uniprot.fasta in R_user_dir("quantview", "cache")), Kinase Library (Python with
  kinase_library: QUANTVIEW_KL_PYTHON, DPDP_KL_PYTHON, <repo>/.venv-kl (git-ignored; python3 -m venv .venv-kl &&
  .venv-kl/bin/pip install kinase-library), /srv/dpdp/venv), logos and motif-x. Result: <file>.phospho.json and block qn-phospho
  (kept by rebuilds). Tabs: Kinases (volcano by family + table, Up/Down, Ser/Thr / Tyr; click = the kinase's predicted substrates
  (sites whose top-rank kinases include it, from site_kinases) on the site volcano), Sites (volcano + table + site view: the site's
  phosphopeptides v the protein from its non-phospho peptides, per sample, centred), Logo (residue x position heatmap), Motifs, Overview. Pop-out st.pop = "ph".
  Publish: Excel Phospho About, C<n> Up/Down kin ST/Y, motifs, sites (export option ph; the phosphopeptides are the Final data sheets); methods.
  11485 (1050 v DMSO, limpa chain): 64,400 phosphopeptides, 34,853 localized sites (682 Up, 1,014 Down), 84 s; Down = GCN2, GRK2/3/4,
  PLK3 (acidophilic), logo R at +1 / P depleted, motif-x sR; Up: no kinase at FDR 0.1.
  Build fix found on 11485: some exports have no PG.ProteinGroups column; load.py falls back to PG.ProteinAccessions (before, every
  precursor was one protein group).
- Publish (viewer/publish.js, spliced at the PUBLISH marker): Final data (the protein table of the applied chain: info, precursors,
  sample values log2 / intensity, FC, p, BH p and call per comparison; search, filter, sort, star, paging; the protein view),
  Methods (text written from the applied settings and the result; copy / .txt), Settings (tree of every step with its Accept
  status; session file download / open), Export (R engine: POST /api/export writes <name>_QuantView_<time>.xlsx next to the
  .html with openxlsx, sheets as the DPDP app's Final stats workbook: Sample Info, Raw Precursor Data, Raw Peptide Data,
  Normalized Data + group CVs, one per comparison with _FC _log2FC _pval _adjpval _MF _CV_N _CV_D _Stats, Parameters, Methods;
  offline: one .tsv per sheet). 11504: 43 MB, 16 s. Exports are logged to the run log.
- Toolbar: one short line of counts at the right (tooltip has the rest); no info box in the nav corner (user, 2026-12-09).
- Monitoring: every applied run is appended to `<file>.log.jsonl` next to the .html (what changed, settings, results, checks);
  the checks also show under the effect strip. Claude reads this log while the analyst works and points out problems.
- Filter step: every filter starts off; one row per filter (switch, summary, removed count, Settings… window with the
  explanation and options, opened when a filter is switched on). Changes are a draft: nothing recomputes until **Apply filters**
  (Discard drops the draft). "Save these as my defaults" stores the analyst's own set (engine: `~/.config/quantview/defaults.json`
  via `/api/defaults`, override with `$QUANTVIEW_DEFAULTS`; offline: browser storage); new experiments start from it.
- Show the analyst every QC tab and the Process plots, say what you see; the analyst decides. Before Export, check the run log and that every step is accepted; say what is not.
- Reads Spectronaut pivot (wide) reports in phase 1; DIA-NN and long reports come later.
