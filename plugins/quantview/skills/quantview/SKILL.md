---
name: quantview
description: Build and open a QuantView file (the Scaffold-style quantitative DIA proteomics app) from a Spectronaut report and a DPDP SampleList. Use when an analyst wants to "make a QuantView", "QC my quant data", or look at groups, intensities, CVs, PCA, missing values and spike-ins of a new project.
---

# QuantView (Load, Organize, QC, Process)

```bash
cd <plugin>/   # the folder holding quantview/ and viewer/
python3 -m quantview detect --report <Report.tsv>                 # format + data level from the columns
python3 -m quantview new    --report <Report.tsv> --samples <SampleList.xlsx> --dir <experiments/<name>>
python3 -m quantview build  --dir <experiments/<name>>            # -> <name>.quantview.html (offline, all data inside)
python3 -m quantview serve  --dir <experiments/<name>>            # R engine: opens http://127.0.0.1:8790/ (processing in R)
# In the page: Save results into the file (Process) -> the .html shows those R results to anyone, without the engine.
# build keeps saved results (--drop-results removes them).
```

- `new` matches every sheet row to its report column (Raw_Order) and checks the ID is in the run name; it prints problems.
  Fix the sheet (or make one with the DPDP Step 0 sample sheet) before building.
- Open the html in Chrome / Edge / Firefox (`xdg-open`). Views: Load (checks + Approve settings), Organize (drag samples
  between groups, colours, include, design matrix), QC (counts, distributions, correlation, CV, PCA, missing, spike-ins, RT).
- Process: the DPDP chain (filter, normalize, impute, roll up, statistics preview), computed by the R engine (`serve`; limpa and vsn only there) or, with the file opened directly, by the in-page fallback. Each step card has
  settings, a recommendation with its reason and before/after plots; the strip shows the effect on the final results. Pin A,
  change a setting, compare. "Compare all methods" runs the chain once per method. QC can show raw or processed data.
- Show the analyst every QC tab and the Process plots, say what you see; the analyst decides. Compare / Publish come next.
- Reads Spectronaut pivot (wide) reports in phase 1; DIA-NN and long reports come later.
