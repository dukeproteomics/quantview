# QuantView (Scaffold-style quantitative DIA proteomics app)

A NEW program, not a rewrite of the DPDP pipeline in /home/user/Claude_Shiny (that pipeline stays as it is; code from it may be
copied here, never edited from here). Before building something DPDP already does (PAMLIMS lookup, sample sheet, filters,
normalization, ...), check the DPDP skills (`dpdp:*`) and `/home/user/Claude_Shiny/pipeline/` first and reuse that code.
Read `PLAN.md` (phases, status) and `docs/DESIGN.md` (what the user wants and why) first.
Framework: the Scaffold Q+S / DIA / DDA and Perseus manuals (findings in `docs/manual_findings.md`; PDFs in
/home/user/Claude_Shiny, not in git) and the look and feel of QualView (/home/user/Claude_Scaffold), which the user loves.

- R is the engine, the browser is the interface (user, 2026-12-08, replacing "compute it all in the browser"): `python3 -m quantview
  serve --dir <exp>` starts `engine/server.R` (httpuv, 127.0.0.1 only), which serves the page and runs the chain
  (`engine/chain.R`; binary messages `engine/wire.R` <-> `viewer/engine.js`). New methods go in R. The JS chain (`viewer/process.js`)
  is the offline fallback when the file is opened directly, frozen and verified against R; R-only methods (vsn, limpa) show as
  "needs the R engine" there. Data stays embedded in the HTML, so the file still opens without the server.
- Repo = plugin marketplace: `.claude-plugin/marketplace.json`, plugin `plugins/quantview/`: Python package `quantview/`
  (`cd plugins/quantview && python3 -m quantview <command>`), viewer sources `viewer/` (html + css + js inlined by `build.py`),
  skill `skills/quantview/`.
- Vanilla JS and hand-made SVG charts (no Plotly, no framework), like QualView. Desktop-app chrome: title bar, menus, toolbar,
  left icon nav, dashboard, linked panes. Everything recomputes when a setting changes.
- Pilot dataset: 11488 (`/home/user/Claude_Shiny/data/input/11488/`: Spectronaut report + SampleList). Results can be checked
  against the R pipeline's 11488 run. Test data only from data/input folders; don't search network shares.
- Data and outputs (`data/`, `experiments/`, *.quantview.html) are git-ignored; never commit data.
- The analyst makes every decision; Claude recommends and explains. Show all the plots a step makes.
- Preview: `google-chrome --headless=new --window-size=1600,1000 --virtual-time-budget=30000 --screenshot=x.png "file://<html>#view=qc"`.
- Commit only when the user asks. Repo: https://github.com/dukeproteomics/quantview (public). Commit as the repo-local identity
  `dukeproteomics`; push uses the repo-local gh credential helper (as in Claude_Shiny), never the global one.
