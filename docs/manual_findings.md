# Framework from the four manuals (read 2026-12-08)

## Perseus 1.5 tutorial (105-slide deck; label-free/phospho/imputation/PCA not covered)
- Order: load (column types: expression/numerical/categorical/text) -> remove contaminants/reverse/only-by-site -> log2 ->
  multi-scatter + Pearson (reproducibility) -> histograms -> median-subtract normalize -> categorical annotation row = groups ->
  valid-values filter (min N in total / in at least one group) -> t-test (permutation FDR 250 rand, FDR 0.05, S0 0) -> volcano.
- Every operation makes a NEW matrix in a tree (go back to any stage); row counts after each step; before/after histograms side
  by side; results stored as categorical columns (Significant, Keep/Discard) that combine and colour plots; plot side tables
  select/label points; tooltips explain every function.

## Scaffold Q+S 5.2 (DDA isobaric/SILAC/label-free)
- Experimental Design Wizard: analysis type (intensity / ratio) -> experiment type (independent groups / pooled reference /
  repeated measures) -> names + categories (colour pickers) -> drag-drop organize (group as technical replicates) ->
  APPROVE SETTINGS table (recommended defaults by design, editable) -> finish. Re-enter via Update Experimental Design.
- Views: Samples (protein x sample table, cells coloured by legend, Display Options switch metric, Min FC, Req Mods, regex search,
  4 star sets, Visible), Proteins (peptides, spectra, KDE category chart, box/bar/trend per peptide, sequence coverage coloured by
  FC), Statistics 2x2 (ranked FC bars, protein scatter / volcano, weighting + CV boxes, pre/post normalization boxes with % missing,
  intensity histogram), Publish (parameter tree + auto methods text + supplemental exports).
- Selected protein yellow in every plot; hover a trend line selects its peptide; per-plot right-click copy image/data.
- Settings tabs open with a yellow help box. Minimum dynamic range: slider on histogram, dashed cutoff moves live.
- Tests offered by design + mean/median (t/ANOVA, Mann-Whitney/KW, paired/Wilcoxon/Friedman, permutation); assumption checks
  (KS normality, Brown-Forsythe); BH/Bonferroni/Holm/Hochberg. p-cells green (sig, assumptions ok) / orange (sig, assumption failed).
- Weak spot: effect of a setting only after Apply, no side-by-side comparison of settings.

## Scaffold DIA 6.0
- Workflow dialog with tabs; yellow triangle until complete, green check when done; Load disabled until complete; .workflow file
  (also CLI). Search-time settings fixed vs display-time settings live (stated in the dialog). Imports Spectronaut / DIA-NN results.
- Organize: categories (factors) + attributes (levels) with colours; filter box + bulk assign; attributes CSV export/import;
  bulk rename with before/after preview. Configure dialog: design type (basic / repeated / two-way / block), drag categories into
  roles (studied, biological samples, technical replicates, fractions), live Design Matrix with checkboxes that include/exclude
  groups and unlock tests (2 groups -> t-test, volcano). Reference dropdown (all / matched samples).
- Main window: left nav (Organize, Samples, Proteins, Visualize, Inspect, Publish), Summarization dropdown (sample / replicate /
  group, re-rolls every view), filter bar (stars, search, p-value filter, GO, advanced), FDR dashboard bottom-left.
- QC (Inspect): TIC overlay + RT deviation, missed cleavages, sampling quality (peak width, points per peak), RT residuals,
  quantification coverage (identified vs quantified per sample), transitions per precursor.
- Visualize: volcano (green corrected / yellow uncorrected), scatter X vs Y with r, trend box/violin, pre/post normalization
  boxes with % missing, CV vs intensity (sliding window median + 50% band + intensity density), significance Venn (2-4),
  PCA (PC-pair overview, scree, scores with ellipses, loadings that add stars), heatmap (<=1000, dendrograms, drag region ->
  details), protein view (box/violin per group with % missing, peptide share bars, chromatograms, RT boundaries).
- Processing is thin: one normalization (quartile mapping), QRILC only imputation, median rollup above tech reps, imputed values
  shown in (parentheses). Tests as Q+S; Holm/Hochberg/BH. No fold-change cutoff. Auto methods text; SQL tab; free Viewer.
- Stars = selection bus across views (brush in volcano/scatter/loadings -> filter table -> heatmap of starred).

## Scaffold DDA 7.0
- No linear wizard after load: everything live from Summarization Bar, Display Type, Normalized, Ref, filter bar. Every view
  recomputed from what the Samples table shows; tests run on the proteins currently shown.
- Same Organize / Configure / Design Matrix / roles as DIA; Exclusivity dots (green/yellow/red); colour cells by a different
  metric than shown; batched manual validation (Apply Pending Changes); Venn variants (present/absent, significant, peptides).
- Tests list greys out unavailable tests with the reason; yellow box states H0/Ha; P / NP badges.
- Exports: samples report (choice of display types, parameter header), statistical test report with the values used, heatmap,
  mzTab, subset FASTA, workflow file, right-click Excel/PNG/SVG on any table or plot.

## QualView (our Scaffold-style qualitative viewer, /home/user/Claude_Scaffold) - why it feels good
- Desktop-app chrome: title bar, menus, threshold toolbar, left icon nav, blue counts dashboard, dense linked panes, info panels.
- One self-contained HTML; all data inside; client-side recalc() on every threshold change (instant). Vanilla JS, own SVG charts
  (no Plotly, no framework), deep links (#view=...&acc=...&tab=...), CSV exports, help + glossary dialogs.

## Post-analysis in the manuals (read 2026-12-09, for the Pathway view)
- Scaffold DIA / Q+S: GO annotations from a GOA database shown as coloured dots in extra protein-table columns (high-level terms;
  closed circle = curated evidence, open = computational), a GO filter in the control bar, "Apply GO terms" per taxonomy; Q+'s
  Quantitative Clustering column (up / down per category at |mean log2 ratio| > 0.5). No enrichment test, no pathways or networks.
  QuantView: GO slim column + GO category filter in Publish > Final data (from STRING's annotation; it has no evidence codes, so no
  open / closed circles).
- Scaffold DIA: two-factor ANOVA (primary, secondary, interaction effect) with an interaction chart: a statistics idea, not built.
- Perseus 1.5 tutorial: filter, log, t-test, volcano only; no annotation enrichment in this tutorial.
- Everything else (STRING ORA, network, GSEA, topGO, GO slim) comes from DPDP's Step 11, chosen with the user on 2026-11-13.
