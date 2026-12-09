# QuantView design (agreed direction, 2026-12-08)

## What the user wants (their words, condensed)
- A new plugin, much more user friendly and high quality than the Shiny-based DPDP plugin, visually and in performance; the
  look and feel of QualView (the Scaffold-style qualitative viewer) is the standard.
- Set the stage: the data and its sample descriptions. Define the type of samples: protein level or peptide level (auto-guess
  from the report's columns).
- Process all the way through to where the user defines the comparison groups, with all the plots needed to QC the dataset.
- Claude recommends how to filter, normalize and impute (if necessary). The user changes any one step and sees how the END
  data is affected.
- Framework: the Scaffold Q+S, Scaffold DIA, Scaffold DDA and Perseus manuals (docs/manual_findings.md).

## Decisions (user, 2026-12-08)
- Delivery: hybrid. Browser computes live, offline-capable file; local server for saving sessions / decisions and heavy R methods.
- Changed 2026-12-08: R is the processing engine (local server, the pipeline's methods + limpa / vsn), the browser is the
  interface; the in-page JS chain stays only as the offline fallback.
- Pilot dataset: 11488. New repo /home/user/Claude_Quant. Name: QuantView.

## Gap QuantView fills
Scaffold has the UX but almost no processing choice (one normalization, QRILC only) and shows a setting's effect only after
Apply, with no side-by-side; Perseus has methods but no guidance. Nobody shows the effect of a processing choice on the final
results live, or compares two settings side by side. The DPDP pipeline already has the methods (filters, 12 normalizations,
duke / bottom-X / perseus / minprob / qrilc / limpa imputation, sum / median / MaxLFQ rollups, stats) and benchmark knowledge.

## Shape
1. **Load** (setup with Scaffold DIA's triangles / checks; Load disabled until complete): report (Spectronaut, DIA-NN), sample sheet
   (DPDP Step 0 logic: from the LIMS order or the export), auto-detected level (protein / peptide / PTM site from the columns),
   ends with Q+S's "Approve settings" table of recommended defaults.
2. **Organize**: drag-drop samples to groups, colours, bulk rename, SPQC; live design matrix (which comparisons / tests are possible).
3. **QC** (raw): counts and missingness per sample, intensity distributions, multi-scatter / correlation, CV vs intensity, PCA
   (scree, scores, loadings), clustered heatmap, spike-ins (casein by level, ADH constant), identified vs quantified coverage.
4. **Process**: Perseus' step chain made visual: Filter, Normalize, Impute, Rollup cards; each with settings, Claude's
   recommendation and reason, before/after plots, and a downstream-effect strip (proteins kept, median CV, group separation,
   number significant, spike recovery). A/B: pin a version, change a setting, see both side by side.
5. **Compare**: comparisons, tests (moderated / limma-style default, t-test, permutation; BH), volcano, scatter, heatmap, Venn,
   protein view with peptide plots; significance colours consistent everywhere (green corrected, yellow uncorrected only);
   imputed values in (parentheses); stars as a selection shared across views.
6. **Publish**: auto methods text, parameter tree, Excel exports, session file.

## Phases
1. Skeleton (chrome, data packing, builder) + Load + Organize + QC views on 11488.
2. Live processing chain + before/after + A/B compare.
3. Comparisons and stats views.
4. Peptide / PTM level, Publish, Claude recommendations, LIMS sample sheet, local server.
