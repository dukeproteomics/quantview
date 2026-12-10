# QuantView plan and status

See docs/DESIGN.md for the design and the user's decisions; docs/manual_findings.md for the manuals.

| Phase | What | Status |
|---|---|---|
| 1 | Skeleton: builder (`python3 -m quantview new / build`), data packing, viewer chrome; Load, Organize, QC views on 11488 | first version built 2026-12-08, waiting for user review |
| 2 | Live processing chain (filter, normalize, impute, rollup) in a worker; before/after; downstream-effect strip; A/B compare | first version built 2026-12-08, waiting for user review |
| 3 | Comparisons, tests, volcano / scatter / heatmap / Venn, protein view | built 2026-12-09 (scatter added the same day), waiting for user review |
| 5 | Pathway (DPDP Step 11: STRING ORA, network, GSEA, topGO, GO slim, drill-down; Excel; GO column / filter) | built 2026-12-09, waiting for user review |
| 5b | Phospho (DPDP Step 12: phosphopeptide stats, sites, UniProt windows, Kinase Library, logos, motif-x; site volcano, kinase substrates, site view; Excel) | built 2026-12-10, waiting for user review |
| 2b | R engine: processing in R (filter, normalize incl. vsn, impute, rollup, stats, limpa), page = interface | built 2026-12-08, waiting for user review |
| 4 | Peptide / PTM level, Publish, Claude recommendations, LIMS sample sheet, sessions | results saved into the file: built 2026-12-08; Publish (final table, methods, settings, Excel, session file) and the peptide plot built 2026-12-09, waiting for user review |

## Pilot data
- 11488: `/home/user/Claude_Shiny/data/input/11488/20261104_140253_11488_Enkbayar_103126_Report.tsv` (Spectronaut precursor
  pivot: 131,975 precursors, 9 runs; per run EG.ApexRT, EG.Qvalue, EG.IsImputed, EG.TotalQuantity), design
  `11488_SampleList_110226.xlsx` (A x3, B x3, SPQC x3; casein spike 1/2/1.5; ADH constant).

## Phase 1 notes (2026-12-08)
- Build: `cd plugins/quantview && python3 -m quantview new --report .. --samples .. --dir ../../experiments/11488`, then `build`.
  11488: 2.5 s, 11.3 MB html (precursor matrix float32, RT uint16, q-value / imputed codes uint8, annotation JSON).
- Protein / peptide values in QC are raw sums of the precursors that pass the q cutoff (rollup choices come in Process).
- 11488 finding: casein does not follow the 1 / 2 / 1.5 design. A_2 has ~25x the casein of the other samples, B_1 and B_3
  (level 2) are at the level-1 amount, and SPQC is ~5x (consistent with a pool that includes A_2). ADH is constant (CV 4-6%).

## Phase 2 notes (2026-12-08): everything computes in the browser (user: "compute it all in the browser like QualView")
- `viewer/process.js` = the chain, run in a Web Worker (`worker.js`; inlined as a text/plain block, started from a Blob URL;
  falls back to the page if workers are unavailable). Stages are cached (3 entries each), so changing a later step is instant.
  A second worker runs "Compare all methods". 11488 chain in Chrome: ~0.7 s; loess 5 s, RT + loess 8.5 s.
- Ported from the DPDP app/pipeline (spec from reading the code): noise (inflection), filters (min measured, % of a group,
  misaligned, re-min, group CV, app precursor quality, SPQC ratio), normalizations (sl, sltmm, tmm = edgeR TMM sumTrim 0.1,
  median, medianratio, loess / rt / rt_loess = R clowess port, rlr = MASS rlm Huber, quantile), imputation (duke + bottom-X,
  bottom-X, perseus, minprob, qrilc by inversion instead of R's Gibbs sampler, none), rollup (sum, MaxLFQ, top-N, medpolish),
  stats (Welch t = DPDP default, moderated t = limma legacy eBayes, BH, missing factor, Up/Down). R's set.seed(123) MT RNG and
  rnorm inversion are reproduced exactly.
- Verified against R: runif/rnorm, TMM, lowess, medpolish, MaxLFQ, ntile, Welch p / BH, limma (legacy) moderated p exact.
  Against the app's 11488 reference db (data/reference_shiny/11488_110226.db; its settings: misaligned 51, precursor quality
  and SPQC ratio on, old exclude rule, sltmm with TMM from the imputed table, duke, MaxLFQ + scale): same 127,756 precursors,
  imputed values within 6e-6, protein values within 1e-6 log2.
- App quirk kept on purpose: duke bin SDs are sqrt(SS/k) (sd() ran after the average column was added). sltmm TMM: default =
  pipeline (measured values); the app's version (imputed table) is an option.
- Not in the browser: vsn, limpa (need R: local server, phase 4); pipeline "profile" precursor quality.
- Default chain (recommended): lab filters, sltmm, perseus (benchmark FDR), sum, Welch / FC 1.5 / p 0.05 raw / mf 0.6.
- 11488 observations: normalization methods barely differ (SPQC CV 5.6-6.0%, rt / rt_loess lowest); duke gives more raw-p calls
  (206 vs 92) and higher group separation than perseus, the pattern the benchmark flagged as inflated false calls; 0-2 BH hits.

## Phase 2b notes (2026-12-08): R is the engine (user: "make R the engine, browser the interface")
- Why (measured on 11488): R is not faster for the ported methods (whole JS chain ~0.7 s; TMM 0.57 s in R), but it gives one
  reference implementation, every R method (limpa, vsn, current limma, later Bioconductor), big studies, and server-side state.
- `python3 -m quantview serve --dir experiments/11488` -> http://127.0.0.1:8790/. The page pings `api/ping`; if there, the chain
  runs in R through a Worker-like transport (one request at a time; a newer run replaces a waiting one). Input sent once per
  data + design (stable id, so a reload reuses the engine's cache); 6 cached entries per stage. Host header checked, no CORS.
- Parity R vs JS on 11488 (`scratchpad par.js / par.R`), 22 configs: same kept precursors and imputed cells, values within 1e-6
  (float32), p within 1e-4 in log10, same Up/Down counts; except quantile (preprocessCore, 0.01 log2) and QRILC (R's Gibbs
  sampler), as expected. App-reference settings: 127,756 precursors, as the app.
- limpa = impute "None: limpa detection model", rollup DPC-Quant, test dpcDE, linked (choosing one sets the others). Default
  when the engine is there. 11488: 17 s first run (DPC-Quant 15.8 s), then later steps instant. Impute step shows the DPC.
- 11488 limpa vs Perseus / sum / moderated: SPQC CV 8.2 vs 6.0%, Up/Down 124/103 vs 119/81, BH 1 vs 3, casein error 1.89 vs
  2.42 log2 (but the casein design does not hold on 11488), ADH CV 9.4 vs 9.7%.

## Results saved into the file (2026-12-08)
- "Save results into the file" (Process pane, File menu; engine only) -> POST api/save: the engine writes the current result,
  its settings, the design and the engine versions into the .html (block `qn-results`, zlib + base64, before the data blocks;
  temp file + rename; a new save replaces the old one). Precursor tables are stored as q16 (uint16, 0.0005 log2), the rest full.
  11488 with limpa: 11.5 -> 21.1 MB.
- Opening a saved file: the first time a given save is seen in a browser, its settings and design replace the browser's own
  (localStorage `savedSeen`). Without the engine the saved R results are shown read-only (banner; "Try other settings in the
  browser" runs the JS fallback; "Back to the saved results"). With the engine: "Restore the saved settings".
- `build` keeps a saved block when it rewrites the file (`--drop-results` removes it).
- Checked headless on 11488: saved limpa metrics identical offline (fresh profile), explore and back, re-save, rebuild.

## New Experiment page (2026-12-09): the end user's way in (user: "the plugin will run from the html view")
- `python3 -m quantview start [--dir <folder>]` -> the engine in start mode (engine/start.R) serves a 4-step page (viewer/start.html,
  start.js): 1 search report (file chooser; format, level, runs, project number), 2 PAMLIMS sample list (engine/pamlims.R copied from
  DPDP: login, search, order page; writes order_<n>_sample_details.xlsx next to the report in the export's layout, cell-identical to
  the real 11504 export; never overwrites without asking), 3 samples and groups (engine/samplesheet.R copied from DPDP Step 0: draft,
  Load's checks, writer; rows stay put while groups are assigned, Sort rows puts groups in blocks, SPQC last), 4 build and open
  (`make`; then the engine serves the file at /, the page stays at /new).
- 11504 from only the TSV: project 11504 -> order 11528 -> groups 9_14_51 / 9_14_55 + SPQC x3; renamed 51C / 55Ex = the hand-made sheet.
  Built 14.8 MB in 4 s; default chain in R (limpa) 30 s first run (DPC-Quant 28 s).

## Filter step: Apply button, all off, own defaults (2026-12-09)
User: "should not reprocess on each change ... a button to accept changes. All Filters should start off. a user should have a set
of defaults that are specific to them." Filter edits are a draft (`st.fdraft`) applied with Apply filters; `filterOff()` = all off;
per-account defaults in `~/.config/quantview/defaults.json` (`/api/defaults`, server.R). Measured-in-N and %-of-one-group got
on/off switches (`minOn`, `groupOn`) in chain.R and process.js; R and JS agree on 11504 (min 2 + misaligned: 456 / 204 / 0 removed,
169,704 kept). Each filter has a Settings window (explanation + options), opened when it is switched on.
Same Apply / Discard on Normalize, Impute, Roll up and Statistics (user, 2026-12-09): one draft for the whole chain (`st.pdraft`);
changing two steps and applying runs the chain once (11504: median + Perseus -> 1006 up / 306 down only after Apply).

## Normalize: no lab defaults, Factors from rules, run log (2026-12-09)
User: no overall defaults (each analyst's own, now for every step); pick the precursors to leave out or to use only; "casein"
means the bovine spike, not casein kinases (the word search ticks only added material and stores exact accessions); PTM runs
normalize on the modified precursors only (11485 phospho: detected, 82,581 of 195,025). Checked: ADH-only factors identical in R and JS.
User: "the code does the heavy lifting but Claude should be monitoring": runChecks() + `<file>.log.jsonl` (POST /api/log).
TMM moved into Normalize (user, 2026-12-09: the after-imputation TMM was a workaround for zeros; never liked it): SL + TMM both
at Normalize, TMM from measured values only; tmmFrom removed. 11504 (added material, Perseus): factors unchanged vs the old
measured-values option (51C_1 x1.544 = SL x1.256 x TMM x1.229), R = JS.
Accept button on every step and clearer impute names (user, 2026-12-09: "None is still a choice"): st.accepted[step] = signature
of the applied settings up to that step + design; logged to the run log.

## Compare, first version (2026-12-09)
Comparisons in stats.comps (pooled sides, DPDP rules: SPQC not tested, calls on raw p unless BH chosen, MF filter, flagged not
removed), computed with the chain (R and JS). Views: volcano, proteins, heatmap, Venn, protein view; code checks per comparison
(raw-p calls with no BH, flagged calls leaning one way, many one-side calls). 11504 55Ex v 51C (limpa): 6,987 tested, 999 up /
347 down, 1,186 BH; check: 7 flagged calls, all down. Swap gives the mirror. Corner info box replaced by a toolbar line.
