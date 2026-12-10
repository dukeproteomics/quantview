/* ---------- Publish (phase 4; user, 2026-12-09): the final data table (sortable, searchable, with the protein view and its peptides),
   the methods text written from the settings actually applied, the settings tree with what was accepted, and the exports (Excel through
   the R engine, laid out like the DPDP app's Final_<norm>_stats.xlsx; tab-separated files offline; the session file).
   Spliced into viewer.js by build.py at the PUBLISH marker; shares its state and helpers. ---------- */
// phospho file: the Final data rows are the (phospho)peptides already, so there is no separate Peptide data table (user, 2026-12-10: no protein rollup)
const PUB_TABS = [["data", "Final data"], ...(PHOS ? [] : [["pep", "Peptide data"]]), ["methods", "Methods"], ["settings", "Settings"], ["export", "Export"]];

/* phospho files: Publish reports only the phosphopeptides (DPDP: "test and report only the PTM peptides"); the same result with the
   other peptide rows taken out (cached per result) */
function repRows(r) {
  if (!PHOS || !r?.prot) return r; if (r._rep) return r._rep;
  const rows = Array.from(r.prot.rows), ii = []; rows.forEach((pi, i) => { if (P[pi].phos) ii.push(i); });
  const mm = INPUT.m, sub = (a, w = 1) => { if (!a) return a; const o = new a.constructor(ii.length * w); ii.forEach((i, k) => { for (let j = 0; j < w; j++) o[k * w + j] = a[i * w + j]; }); return o; };
  const sc = c => c && { ...c, fc: sub(c.fc), p: sub(c.p), padj: sub(c.padj), mf: sub(c.mf), keepMF: sub(c.keepMF), call: sub(c.call), cvN: sub(c.cvN), cvD: sub(c.cvD) };
  return (r._rep = { ...r, prot: { ...r.prot, rows: sub(r.prot.rows), M: sub(r.prot.M, mm), np: sub(r.prot.np), se: r.prot.se ? sub(r.prot.se, mm) : null },
    meas: sub(r.meas, mm), stats: sc(r.stats), comps: (r.comps || []).map(sc) });
}
const ROWW = () => PHOS ? "phosphopeptides" : "protein groups";
function renderPublish() {
  const v = $("#view-publish"), r = repRows(PROC.res);
  if (!PUB_TABS.some(t => t[0] === st.pubTab)) st.pubTab = "data";
  const warn = anyPending() ? `<div class="yellowbox small" style="margin:6px 10px">Some Process or Compare settings are changed but not applied: everything here shows the <b>applied</b> settings and their results. <button class="btn primary" data-act="p-apply">Apply changes</button></div>` : "";
  v.innerHTML = `<div class="pane grow"><div class="tabs">${PUB_TABS.map(([k, l]) => `<div class="tab ${k === st.pubTab ? "active" : ""}" data-ptab="${k}">${l}</div>`).join("")}</div>
    ${warn}<div id="pubbody" style="padding:10px;overflow:auto;flex:1"></div></div>`;
  $$("[data-ptab]", v).forEach(el => el.onclick = () => { st.pubTab = el.dataset.ptab; persist(); render(); });
  let box = $("#pubbody");
  if (st.pop === "pub:data" && st.pubTab === "data" && r) { box.innerHTML = popHere(); box = popBox("Final data"); }   // the table in the big window
  if (st.pop === "pub:pep" && st.pubTab === "pep" && r) { box.innerHTML = popHere(); box = popBox("Peptide data"); }
  if (!r) { box.innerHTML = `<div class="empty">Computing the chain…</div>`; return; }
  ({ data: pubData, pep: pubPep, methods: pubMethods, settings: pubSettings, export: pubExport })[st.pubTab](box, r);
}

/* ---------- the final data: one row per protein group, its processed values and every comparison ---------- */
/* Detected_Imputed (as DPDP's reduce_imputed_df / add_detected_column): per protein, the number of measured precursors in each sample
   after the filters, joined with "." in sample order, "-" = none measured (the value is imputed or modelled). Comparison sheets list
   only their own samples. Counted from the filtered precursors (r.keep, r.Lf: NaN = not measured), so it works with or without R. */
function detCount(r) {
  if (r._det) return r._det;
  const m = INPUT.m, rows = r.prot.rows, pos = new Int32Array(INPUT.nProt || P.length).fill(-1), c = new Int32Array(rows.length * m);
  for (let i = 0; i < rows.length; i++) pos[rows[i]] = i;
  for (let t = 0; t < r.keep.length; t++) { const i = pos[INPUT.prot[r.keep[t]]]; if (i < 0) continue;
    for (let a = 0; a < m; a++) { const x = r.Lf[t * m + a]; if (x === x) c[i * m + a]++; } }
  return (r._det = c);
}
const detStr = (r, i, as) => { const c = detCount(r), m = INPUT.m; return as.map(a => c[i * m + a] ? String(c[i * m + a]) : "-").join("."); };
/* processed peptides, as DPDP's peptide_<norm> (Rollup: precursor_impute_<norm> summed per peptide): the filtered, normalized, imputed
   precursors (r.Li) summed per peptide (protein + stripped sequence); d = measured precursors per sample (Detected_Imputed). Cached on r;
   used by the Peptide data table and the Normalized Peptide Data sheet. v = linear sums, 0 = nothing there to sum (limpa, none). */
function pepTable(r) {
  if (r._pep) return r._pep;
  const mm = INPUT.m, key = new Map(), list = [];
  for (let t = 0; t < r.keep.length; t++) { const ki = r.keep[t], kk = PR.p[ki] + ":" + PR.s[ki]; let e = key.get(kk);
    if (!e) { e = { p: PR.p[ki], s: PR.s[ki], v: new Float64Array(mm), d: new Int32Array(mm), n: 0 }; key.set(kk, e); list.push(e); }
    e.n++; for (let a = 0; a < mm; a++) { const x = r.Li[t * mm + a]; if (x === x) e.v[a] += 2 ** x; if (r.Lf[t * mm + a] === r.Lf[t * mm + a]) e.d[a]++; } }
  list.forEach(e => e.det = Array.from(e.d, c => c ? String(c) : "-").join("."));
  return (r._pep = list);
}
const pubComps = r => (st.proc.stats.comps || []).map((cp, k) => ({ cp, k, c: r.comps?.[k] })).filter(x => x.c);
function pubCols(r) {   // the table's columns: {id, h, num, get(i), fmt(v), tip}
  const rows = r.prot.rows, M = r.prot.M, mm = INPUT.m, cols = INPUT.cols, lin = st.pubScale === "int", out = [];
  const txt = (id, h, f) => out.push({ id, h, num: false, get: i => f(P[rows[i]]) || "" });
  txt("acc", "Accession", q => q.acc); txt("gene", "Gene", q => PHOS ? q.gname : q.gene);
  if (PHOS) { txt("site", "Sites", q => q.site); txt("mod", "Modified sequence", q => q.mod);
    // numbers only, in the order of the Sites column (user, 2026-12-10: the site is already in its own column; numeric so it sorts);
    // sorted by the lowest site, so a multi-site peptide sorts by its weakest site
    out.push({ id: "loc", h: "Site localization", num: true, get: i => P[rows[i]].loc, show: i => (P[rows[i]].sites || []).map(x => x.p.toFixed(2)).join("; "),
      tip: locTip() + ". One value per site, in the order of the Sites column; sorts by the lowest" });
    txt("cls", "Localized", q => q.cls); }
  txt("desc", "Description", q => q.desc); txt("org", "Organism", q => q.org);
  out.push({ id: "np", h: "Precursors", num: true, get: i => r.prot.np[i], fmt: v => v, tip: "precursors used for this protein after the filters" });
  { const all = cols.map((_, a) => a);
    out.push({ id: "det", h: "Detected_Imputed", num: false, get: i => detStr(r, i, all), tip: "measured precursors per sample, in sample order; - = none measured, so that value is imputed or modelled (DPDP's Detected_Imputed)" }); }
  { const sb = pwSlimBy(), o = st.pubGO || "BP";   // Scaffold's GO annotation columns, from the Pathway run (GO slim)
    if (sb) out.push({ id: "go", h: `GO slim (${o})`, num: false, get: i => (sb[o].get(rows[i]) || []).join("; "), tip: "the protein's GO slim categories (GO Consortium generic slim, from the Pathway run); choose the ontology and filter by a category above the table" }); }
  if (st.pubSamples !== false) cols.forEach((j, a) => out.push({ id: "s" + a, h: sLabel(j), num: true, color: sColor(j), get: i => { const x = M[i * mm + a]; return x === x ? (lin ? 2 ** x : x) : NaN; },
    fmt: v => v !== v ? "" : lin ? Math.round(v).toLocaleString() : fmt(v, 2), tip: `${esc(sGroup(j).name)}; ${lin ? "intensity" : "log2"}, processed${r.meas ? "; grey = no measured precursor" : ""}`, meas: a }));
  pubComps(r).forEach(({ cp, k, c }) => { const n = compName(cp);
    out.push({ id: `c${k}fc`, h: `${n} FC`, num: true, get: i => c.keepMF[i] ? c.fc[i] : NaN, fmt: fmtFC, tip: "fold change (negative: lower in the numerator, as -1/ratio)" });
    out.push({ id: `c${k}p`, h: `${n} p`, num: true, get: i => c.keepMF[i] ? c.p[i] : NaN, fmt: fmtP });
    out.push({ id: `c${k}q`, h: `${n} BH p`, num: true, get: i => c.keepMF[i] ? c.padj[i] : NaN, fmt: fmtP });
    out.push({ id: `c${k}call`, h: `${n} call`, num: true, get: i => c.call[i] || 0, fmt: v => v > 0 ? "Up" : v < 0 ? "Down" : "", html: v => callTxt(v) }); });
  return out;
}
function pubData(box, r) {
  const rows = r.prot.rows, n = rows.length, stars = starred(), comps = pubComps(r), C2 = pubCols(r);
  const f = st.pubFilter || "all", q = (st.pubQ || "").toLowerCase().trim();
  const anyCall = i => comps.some(({ c }) => c.call[i]);
  const sb = pwSlimBy(), gont = st.pubGO || "BP", gterm = sb && st.pubGOf ? PA(PWR.slim_all[gont]).find(t => t.term === st.pubGOf) : null, gset = gterm ? new Set(PA(gterm.members)) : null;
  let idx = [];
  for (let i = 0; i < n; i++) { const pi = rows[i], p = P[pi];
    if (gset && !gset.has(pi)) continue;
    if (f === "called" && !anyCall(i)) continue; if (f === "starred" && !stars.has(pi)) continue;
    if (f === "added" && !addedWhy(pi)) continue; if (f === "noadded" && addedWhy(pi)) continue;
    if (f === "locY" && p.cls !== "Y") continue; if (f === "locYP" && p.cls !== "Y" && p.cls !== "P") continue;
    if (q && !`${p.acc} ${p.g} ${p.gene} ${p.n} ${p.desc} ${p.org} ${p.mod || ""}`.toLowerCase().includes(q)) continue;
    idx.push(i); }
  const sc = C2.find(c => c.id === st.pubSort) || null, dir = st.pubDir || 1;
  if (sc) { const val = i => sc.get(i); idx.sort((a, b) => { const x = val(a), y = val(b);
    if (sc.num) { const nx = x !== x, ny = y !== y; if (nx || ny) return nx - ny; return (x - y) * dir; }
    return String(x).localeCompare(String(y)) * dir; }); }
  const PER = 100, pages = Math.max(1, Math.ceil(idx.length / PER)), pg = Math.min(st.pubPage || 0, pages - 1), show = idx.slice(pg * PER, pg * PER + PER);
  const fl = [["all", "All"], ["called", "Called in any comparison"], ["starred", "Starred"], ["added", "Added material only"], ["noadded", "Without added material"],
    ...(PHOS ? [["locY", `Localized: every site ≥ ${LOC_CUT} (Y)`], ["locYP", `At least one site ≥ ${LOC_CUT} (Y or P)`]] : [])];
  const head = `<tr><th></th>${C2.map(c => `<th data-psort="${c.id}" style="cursor:pointer;${c.color ? `color:${c.color}` : ""}" ${c.tip ? `data-tip="${esc(c.tip)}"` : ""}>${esc(c.h)}${sc === c ? (dir > 0 ? " ▲" : " ▼") : ""}</th>`).join("")}</tr>`;
  const body = show.map(i => { const pi = rows[i];
    return `<tr data-prow="${pi}" style="cursor:pointer;${pi === st.cmpProt ? "background:#e6f0fb" : ""}"><td data-pstar="${pi}" style="color:#d35400;cursor:pointer">${stars.has(pi) ? "★" : "☆"}</td>${C2.map(c => { const v = c.get(i);
      if (!c.num) return `<td ${c.id === "desc" ? `style="max-width:280px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap" title="${esc(v)}"` : ""}>${esc(v)}${c.id === "acc" && addedWhy(pi) ? ` <span style="color:#8e44ad" title="${esc(addedWhy(pi))}">◆</span>` : ""}</td>`;
      const grey = c.meas != null && r.meas && !r.meas[i * INPUT.m + c.meas];
      return `<td class="num" ${grey ? `style="color:#aaa"` : ""}>${c.show ? c.show(i) : c.html ? c.html(v) : c.fmt(v)}</td>`; }).join("")}</tr>`; }).join("");
  const big = isBig(box);
  box.innerHTML = `<div style="display:flex;gap:10px;align-items:flex-start;${big ? "flex:1;min-width:0" : ""}">
    <div class="card" style="flex:1;min-width:0"><h4>Final data: ${r.prot.rows.length.toLocaleString()} ${ROWW()}<span class="help" data-tip="The processed ${PHOS ? "phosphopeptide" : "protein"} values of the applied chain (${esc(NORMS[st.proc.norm.method])}, ${esc(IMPS[st.proc.impute.method].split(";")[0])}, ${esc(ROLLS[st.proc.rollup.method])}) and the statistics of every comparison. Click a header to sort, a row for the ${PHOS ? "phosphopeptide" : "protein"} view; ★ stars a${PHOS ? " phosphopeptide" : " protein"}. The Export tab writes this table (and more) to Excel.">?</span>${big ? "" : popBtn("pub:data")}</h4>
      <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:center;padding:4px 10px">
        <input id="pubq" placeholder="Search accession, gene, description, organism" value="${esc(st.pubQ || "")}" style="width:300px">
        <select id="pubf">${fl.map(([k, l]) => `<option value="${k}" ${k === f ? "selected" : ""}>${l}</option>`).join("")}</select>
        ${sb ? `<select id="pubgo" data-tip="GO slim ontology of the GO column and the filter (from the Pathway run)">${[["BP", "GO process"], ["MF", "GO function"], ["CC", "GO component"]].map(([k, l]) => `<option value="${k}" ${k === gont ? "selected" : ""}>${l}</option>`).join("")}</select>
          <select id="pubgof" style="max-width:220px"><option value="">every GO category</option>${PA(PWR.slim_all[gont]).slice().sort((a, b) => a.name.localeCompare(b.name)).map(t => `<option value="${t.term}" ${t.term === st.pubGOf ? "selected" : ""}>${esc(t.name)} (${PA(t.members).length})</option>`).join("")}</select>` : ""}
        <label><input type="checkbox" id="pubs" ${st.pubSamples !== false ? "checked" : ""}> sample values</label>
        <select id="pubsc"><option value="log2">log2</option><option value="int" ${st.pubScale === "int" ? "selected" : ""}>intensity</option></select>
        <span class="ev">${idx.length.toLocaleString()} rows${idx.length > PER ? ` · page ${pg + 1} of ${pages}` : ""}</span>
        ${pages > 1 ? `<button class="btn" data-ppg="-1" ${pg ? "" : "disabled"}>◀</button><button class="btn" data-ppg="1" ${pg < pages - 1 ? "" : "disabled"}>▶</button>` : ""}
        ${comps.length ? "" : `<span class="ev">No comparison applied yet (Compare).</span>`}</div>
      <div style="overflow:auto;max-height:calc(${big ? "95vh - 190px" : "100vh - 260px"})"><table class="grid" id="pubtab" style="font-size:11px;white-space:nowrap">${head}${body}</table></div></div>
    <div id="pubprot" style="width:440px;flex:none"></div></div>`;
  const re = () => { st.pubPage = 0; persist(); render(); };
  $("#pubq").oninput = e => { clearTimeout(pubData.t); pubData.t = setTimeout(() => { st.pubQ = e.target.value; re(); const el = $("#pubq"); el.focus(); el.setSelectionRange(el.value.length, el.value.length); }, 300); };
  $("#pubf").onchange = e => { st.pubFilter = e.target.value; re(); };
  if ($("#pubgo")) { $("#pubgo").onchange = e => { st.pubGO = e.target.value; st.pubGOf = ""; re(); }; $("#pubgof").onchange = e => { st.pubGOf = e.target.value; re(); }; }
  $("#pubs").onchange = e => { st.pubSamples = e.target.checked; re(); };
  $("#pubsc").onchange = e => { st.pubScale = e.target.value; re(); };
  $$("[data-ppg]", box).forEach(b => b.onclick = () => { st.pubPage = pg + +b.dataset.ppg; render(); });
  $$("[data-psort]", box).forEach(th => th.onclick = () => { const id = th.dataset.psort; if (st.pubSort === id) st.pubDir = -(st.pubDir || 1); else { st.pubSort = id; st.pubDir = /p$|q$/.test(id) ? 1 : C2.find(c => c.id === id).num ? -1 : 1; } re(); });
  $$("[data-pstar]", box).forEach(td => td.onclick = e => { e.stopPropagation(); const pi = +td.dataset.pstar, s = starred(); s.has(pi) ? s.delete(pi) : s.add(pi); st.stars = [...s]; persist(); render(); });
  $$("[data-prow]", box).forEach(tr => tr.onclick = () => { st.cmpProt = +tr.dataset.prow; render(); });
  const k = comps.some(x => x.k === st.cmpSel) ? st.cmpSel : comps[0]?.k ?? null;
  protPanel($("#pubprot"), r, k);
}

/* ---------- the peptide data: one row per processed peptide (pepTable), searchable, sortable, paged; a row opens its protein ---------- */
function pubPep(box, r) {
  const list = pepTable(r), mm = INPUT.m, cols = INPUT.cols, lin = st.pubScale === "int", stars = starred(), comps = pubComps(r);
  const prow = new Map(); Array.from(r.prot.rows).forEach((pi, i) => prow.set(pi, i));
  const called = pi => { const i = prow.get(pi); return i != null && comps.some(({ c }) => c.call[i]); };
  const pv = (e, a) => e.v[a] > 0 ? (lin ? e.v[a] : Math.log2(e.v[a])) : NaN;
  const C2 = [{ id: "acc", h: "Accession", get: e => P[e.p].acc }, { id: "gene", h: "Gene", get: e => P[e.p].gene || "" }, { id: "seq", h: "Sequence", get: e => PR.seqs[e.s] },
    { id: "pos", h: "Position", num: true, get: e => PR.pos?.[e.s] || NaN, fmt: v => v !== v ? "" : v, tip: "start of the peptide in the protein (PEP.PeptidePosition)" },
    { id: "np", h: "Precursors", num: true, get: e => e.n, fmt: v => v, tip: "precursors of this peptide after the filters" },
    { id: "det", h: "Detected_Imputed", get: e => e.det, tip: "measured precursors per sample, in sample order; - = none measured, so that value is imputed, modelled or empty (DPDP's Detected_Imputed)" },
    { id: "desc", h: "Description", get: e => P[e.p].desc || "" }];
  if (st.pubSamples !== false) cols.forEach((j, a) => C2.push({ id: "s" + a, h: sLabel(j), num: true, color: sColor(j), get: e => pv(e, a), meas: a,
    fmt: v => v !== v ? "" : lin ? Math.round(v).toLocaleString() : fmt(v, 2), tip: `${esc(sGroup(j).name)}; ${lin ? "intensity" : "log2"}, sum of the processed precursors; grey = no measured precursor` }));
  const f = st.ppFilter || "all", q = (st.ppQ || "").toLowerCase().trim();
  let idx = [];
  for (let i = 0; i < list.length; i++) { const e = list[i], pi = e.p, p = P[pi];
    if (f === "called" && !called(pi)) continue; if (f === "starred" && !stars.has(pi)) continue;
    if (f === "added" && !addedWhy(pi)) continue; if (f === "noadded" && addedWhy(pi)) continue;
    if (f === "prot" && pi !== st.cmpProt) continue;
    if (q && !`${PR.seqs[e.s]} ${p.acc} ${p.g} ${p.gene} ${p.n} ${p.desc} ${p.org}`.toLowerCase().includes(q)) continue;
    idx.push(i); }
  const sc = C2.find(c => c.id === st.ppSort) || null, dir = st.ppDir || 1;
  if (sc) { const val = i => sc.get(list[i]); idx.sort((a, b) => { const x = val(a), y = val(b);
    if (sc.num) { const nx = x !== x, ny = y !== y; if (nx || ny) return nx - ny; return (x - y) * dir; }
    return String(x).localeCompare(String(y)) * dir; }); }
  const PER = 100, pages = Math.max(1, Math.ceil(idx.length / PER)), pg = Math.min(st.ppPage || 0, pages - 1), show = idx.slice(pg * PER, pg * PER + PER);
  const cur = st.cmpProt != null && P[st.cmpProt] ? (P[st.cmpProt].gene || P[st.cmpProt].acc) : null;
  const fl = [["all", "All"], ...(cur ? [["prot", `Selected protein (${cur})`]] : []), ["called", "Of proteins called in any comparison"], ["starred", "Of starred proteins"], ["added", "Added material only"], ["noadded", "Without added material"]];
  const head = `<tr><th></th>${C2.map(c => `<th data-qsort="${c.id}" style="cursor:pointer;${c.color ? `color:${c.color}` : ""}" ${c.tip ? `data-tip="${esc(c.tip)}"` : ""}>${esc(c.h)}${sc === c ? (dir > 0 ? " ▲" : " ▼") : ""}</th>`).join("")}</tr>`;
  const body = show.map(i => { const e = list[i], pi = e.p;
    return `<tr data-qrow="${pi}" style="cursor:pointer;${pi === st.cmpProt ? "background:#e6f0fb" : ""}"><td style="color:#d35400">${stars.has(pi) ? "★" : ""}</td>${C2.map(c => { const v = c.get(e);
      if (!c.num) return `<td ${c.id === "desc" ? `style="max-width:280px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap" title="${esc(v)}"` : ""}>${esc(v)}${c.id === "acc" && addedWhy(pi) ? ` <span style="color:#8e44ad" title="${esc(addedWhy(pi))}">◆</span>` : ""}</td>`;
      const grey = c.meas != null && !e.d[c.meas];
      return `<td class="num" ${grey ? `style="color:#aaa"` : ""}>${c.fmt(v)}</td>`; }).join("")}</tr>`; }).join("");
  const big = isBig(box), np = new Set(list.map(e => e.p)).size;
  box.innerHTML = `<div style="display:flex;gap:10px;align-items:flex-start;${big ? "flex:1;min-width:0" : ""}">
    <div class="card" style="flex:1;min-width:0"><h4>Peptide data: ${list.length.toLocaleString()} peptides of ${np.toLocaleString()} protein groups<span class="help" data-tip="The processed peptides of the applied chain, as DPDP's peptide table: each peptide's filtered, normalized (${esc(NORMS[st.proc.norm.method])}), imputed precursors summed per sample. With limpa or no imputation a sample with no measured precursor stays empty. Click a header to sort, a row for its protein's view. The Export tab writes this table as Normalized Peptide Data.">?</span>${big ? "" : popBtn("pub:pep")}</h4>
      <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:center;padding:4px 10px">
        <input id="ppq" placeholder="Search sequence, accession, gene, description" value="${esc(st.ppQ || "")}" style="width:300px">
        <select id="ppf">${fl.map(([k, l]) => `<option value="${k}" ${k === f ? "selected" : ""}>${esc(l)}</option>`).join("")}</select>
        <label><input type="checkbox" id="pps" ${st.pubSamples !== false ? "checked" : ""}> sample values</label>
        <select id="ppsc"><option value="log2">log2</option><option value="int" ${st.pubScale === "int" ? "selected" : ""}>intensity</option></select>
        <span class="ev">${idx.length.toLocaleString()} rows${idx.length > PER ? ` · page ${pg + 1} of ${pages}` : ""}</span>
        ${pages > 1 ? `<button class="btn" data-qpg="-1" ${pg ? "" : "disabled"}>◀</button><button class="btn" data-qpg="1" ${pg < pages - 1 ? "" : "disabled"}>▶</button>` : ""}</div>
      <div style="overflow:auto;max-height:calc(${big ? "95vh - 190px" : "100vh - 260px"})"><table class="grid" id="peptab" style="font-size:11px;white-space:nowrap">${head}${body}</table></div></div>
    <div id="pubprot" style="width:440px;flex:none"></div></div>`;
  const re = () => { st.ppPage = 0; persist(); render(); };
  $("#ppq").oninput = e => { clearTimeout(pubPep.t); pubPep.t = setTimeout(() => { st.ppQ = e.target.value; re(); const el = $("#ppq"); el.focus(); el.setSelectionRange(el.value.length, el.value.length); }, 300); };
  $("#ppf").onchange = e => { st.ppFilter = e.target.value; re(); };
  $("#pps").onchange = e => { st.pubSamples = e.target.checked; re(); };
  $("#ppsc").onchange = e => { st.pubScale = e.target.value; re(); };
  $$("[data-qpg]", box).forEach(b => b.onclick = () => { st.ppPage = pg + +b.dataset.qpg; render(); });
  $$("[data-qsort]", box).forEach(th => th.onclick = () => { const id = th.dataset.qsort; if (st.ppSort === id) st.ppDir = -(st.ppDir || 1); else { st.ppSort = id; st.ppDir = C2.find(c => c.id === id).num ? -1 : 1; } re(); });
  $$("[data-qrow]", box).forEach(tr => tr.onclick = () => { st.cmpProt = +tr.dataset.qrow; render(); });
  const k = comps.some(x => x.k === st.cmpSel) ? st.cmpSel : comps[0]?.k ?? null;
  protPanel($("#pubprot"), r, k);
}

/* ---------- methods text, from the applied settings and the result ---------- */
const NORM_TXT = {
  sltmm: "sample loading normalization (SL: each sample scaled to the same total intensity) followed by trimmed mean of M-values normalization (TMM, as in edgeR) on the SL-scaled values",
  sl: "sample loading normalization (SL: each sample scaled to the same total intensity)", tmm: "trimmed mean of M-values normalization (TMM, as in edgeR)",
  median: "median normalization (each sample's median log2 intensity set to the overall median)", medianratio: "median-ratio normalization",
  loess: "cyclic loess normalization on intensity", rt: "retention-time normalization", rt_loess: "retention-time normalization followed by loess normalization",
  rlr: "robust linear regression normalization", quantile: "quantile normalization", vsn: "variance stabilizing normalization (vsn)", none: "no normalization" };
function methodsText(r) {
  const p = st.proc, f = p.filter, cols = INPUT.cols, grs = INPUT.groups.map(g => ({ g, n: cols.filter(j => sGroup(j).name === g.name).length })).filter(x => x.n);
  const on = FILTERS.filter(x => x.on(f)), out = [], pl = (n, w) => `${n.toLocaleString()} ${w}${n === 1 ? "" : "s"}`;
  const strip = s => String(s).replace(/<[^>]+>/g, "");
  out.push(`Data. ${D.meta.format} ${D.meta.level}-level report (${D.meta.report}) with ${pl(N, "precursor")} of ${PHOS ? `${pl(PROTS.length, "protein group")} (${pl(P.filter(q => q.phos).length, "phosphopeptide")}, from Spectronaut's PTM localization)` : pl(P.length, "protein group")}, ${cols.length} samples in ${grs.length} groups (${grs.map(x => `${x.g.name} ${x.n}`).join(", ")}). A precursor was counted as measured in a sample when its q-value was at most ${st.qthr}.`);
  out.push(on.length ? `Filtering. ${on.map(x => strip(x.sum(f, r))).map(s => s[0].toUpperCase() + s.slice(1)).join("; ")}. ${pl(r.keep.length, "precursor")} of ${N.toLocaleString()} were kept.`
                     : `Filtering. No precursor filters were applied (${pl(r.keep.length, "precursor")} used).`);
  out.push(`Normalization. Precursor intensities (log2) were normalized by ${NORM_TXT[p.norm.method] || NORMS[p.norm.method]}${p.norm.method === "none" ? "" : `; the factors were computed from ${strip(normSummary(p.norm))}`}.`);
  const im = p.impute;
  out.push(im.method === "limpa" ? "Missing values. Missing values were not imputed; they were modelled by the detection probability curve (DPC) of limpa."
    : im.method === "none" ? "Missing values. Missing values were not imputed."
    : im.method === "perseus" ? `Missing values. Missing values were imputed from a normal distribution down-shifted by ${im.shift} SD with a width of ${im.width} SD of each sample's measured values (as in Perseus).`
    : `Missing values. Missing values were imputed with ${IMPS[im.method]}.`);
  const ro = p.rollup;
  if (PHOS) out.push(`Phosphopeptide quantities. The analysis was at the peptide level, with no protein rollup: each peptide, defined by protein group and modified sequence, is the sum of its precursors' intensities. Only phosphopeptides were tested and reported (${pl(r.prot.rows.filter(pi => P[pi].phos).length, "phosphopeptide")}; adjusted p over the phosphopeptides only). Each phosphosite has its own localization probability, the highest over runs and precursors (Spectronaut EG.PTMProbabilities); a site with at least ${LOC_CUT} is localized, and a phosphopeptide is classed Y (every site localized), P (some) or N (none).`);
  else out.push(`Protein quantities. ${ro.method === "limpa" ? "Protein quantities and their standard errors were estimated from the precursors with DPC-Quant (limpa)."
    : ro.method === "sum" ? "Protein intensities are the sum of their precursors' intensities." : ro.method === "topn" ? `Protein intensities are the mean of their ${ro.topn} most intense precursors.`
    : ro.method === "maxlfq" ? "Protein intensities were estimated with the MaxLFQ algorithm." : ro.method === "medpolish" ? "Protein intensities were estimated by median polish of their precursors." : `Protein intensities: ${ROLLS[ro.method]}.`} ${pl(r.prot.rows.length, "protein group")} were quantified.`);
  const s = p.stats, comps = pubComps(r);
  const test = s.test === "dpcde" ? "limma moderated t-tests with precision weights from the DPC-Quant standard errors (limpa dpcDE)" : s.test === "moderated" ? "limma moderated t-tests" : "Welch's t-tests";
  if (comps.length) out.push(`Statistics. Groups were compared with ${test}; p-values were adjusted for multiple testing with the Benjamini-Hochberg method. A ${PHOS ? "phosphopeptide" : "protein"} was tested when it was measured in at least ${Math.round(100 * s.mf)}% of the samples on at least one side (missing factor ${s.mf}), and called changed at a fold change of at least ${s.fc} and ${s.adj ? "a BH-adjusted" : "a"} p-value of at most ${s.p}. ` +
    comps.map(({ cp, c }) => { const sz = side => cols.filter(j => [].concat(side).includes(sGroup(j).name)).length;
      return `${compName(cp)} (${sz(cp.num)} v ${sz(cp.den)} samples): ${c.tested.toLocaleString()} tested, ${c.up.toLocaleString()} higher and ${c.down.toLocaleString()} lower in ${[].concat(cp.num).join("+")}`; }).join("; ") + ".");
  if (PWR) out.push(pwMethods());
  if (PHR) out.push(phMethods());
  out.push(`Software. Processed with QuantView ${D.meta.version}${ENGINE && !r.saved ? ` and its R engine (R ${ENGINE.r}; ${Object.entries(ENGINE.packages).map(([k, v]) => `${k} ${v}`).join(", ")})` : r.saved ? " (R engine results saved into the file)" : " (in-browser processing)"}.`);
  return out;
}
function pubMethods(box, r) {
  const t = methodsText(r);
  box.innerHTML = `<div class="card" style="max-width:900px"><h4>Methods<span class="help" data-tip="Written from the applied settings and this result. Edit it as you need; it is a draft, not a citation list: cite limma, edgeR and limpa as their authors ask (citation() in R).">?</span>
      <button class="btn" id="mcopy" style="margin-left:auto">Copy</button><button class="btn" id="mdl">Download .txt</button></h4>
    <div id="mtext" style="padding:8px 14px;line-height:1.5">${t.map(x => { const i = x.indexOf(". "); return `<p><b>${esc(x.slice(0, i))}.</b> ${esc(x.slice(i + 2))}</p>`; }).join("")}</div></div>`;
  const plain = t.join("\n\n");
  $("#mcopy").onclick = () => navigator.clipboard.writeText(plain).then(() => { $("#statusbar").textContent = "Methods text copied."; }, () => { $("#statusbar").textContent = "Copy failed: select the text and copy it."; });
  $("#mdl").onclick = () => download(`${D.meta.name}_methods.txt`, plain, "text/plain");
}

/* ---------- the settings tree ---------- */
function pubSettings(box, r) {
  const p = st.proc, val = v => v == null ? "" : typeof v === "object" ? JSON.stringify(v) : String(v);
  const step = (k, rows) => `<details open style="margin:4px 0"><summary><b>${esc(STEPS[k])}</b> ${isAccepted(k) ? `<span style="color:#2e7d32">✔ accepted ${esc(st.accepted[k].time)}</span>` : `<span style="color:#b36b00">not accepted</span>`}${pending(k) ? ` · <b style="color:#b36b00">changes not applied</b>` : ""}</summary>
    <table class="grid" style="margin:4px 0 6px 18px">${rows.map(([a, b]) => `<tr><td>${esc(a)}</td><td>${b}</td></tr>`).join("")}</table></details>`;
  const f = p.filter, F = FILTERS.map(x => [x.name, x.on(f) ? `<b>on</b>: ${x.sum(f, r)}` : "off"]);
  const s = p.stats;
  box.innerHTML = `<div class="card" style="max-width:1000px"><h4>Settings used<span class="help" data-tip="The applied settings of every step, and whether you accepted the step. Download the session file to keep them or to open the same analysis elsewhere.">?</span>
      <button class="btn" data-act="pub-session" style="margin-left:auto">Download session file</button><label class="btn" style="cursor:pointer">Open session file…<input type="file" id="sessin" accept=".json" style="display:none"></label></h4>
    <div style="padding:6px 12px">
      <details open style="margin:4px 0"><summary><b>Data</b></summary><table class="grid" style="margin:4px 0 6px 18px">
        <tr><td>Report</td><td>${esc(D.meta.report)} (${esc(D.meta.format)}, ${esc(D.meta.level)} level)</td></tr><tr><td>Sample sheet</td><td>${esc(D.meta.sample_sheet || "–")}</td></tr>
        <tr><td>File built</td><td>${esc(D.meta.built)} · QuantView ${esc(D.meta.version)}</td></tr><tr><td>q-value cutoff</td><td>${st.qthr}</td></tr>${PHOS ? `<tr><td>Site localization ≥</td><td>${LOC_CUT}</td></tr>` : ""}
        <tr><td>Samples</td><td>${INPUT.cols.length} of ${m} included: ${INPUT.groups.map(g => `${esc(g.name)}${g.spqc ? " (SPQC)" : ""}`).join(", ")}</td></tr>
        <tr><td>Contaminant list</td><td>${CONTAM.size} protein groups${st.contam.add.length || st.contam.remove.length ? ` (${st.contam.add.length} added, ${st.contam.remove.length} removed by you)` : ""}</td></tr>
        <tr><td>Engine</td><td>${esc(r.saved ? "saved R results" : ENGINE_NAME)}</td></tr></table></details>
      ${step("filter", F)}
      ${step("norm", [["Method", esc(NORMS[p.norm.method])], ["Factors from", normSummary(p.norm)]])}
      ${step("impute", [["Method", esc(IMPS[p.impute.method])], ...(p.impute.method === "perseus" ? [["Shift / width (SD)", `${p.impute.shift} / ${p.impute.width}`]] : []), ...(["duke", "bottomx"].includes(p.impute.method) ? [["Bottom X (%)", p.impute.bottomX], ["Missing cutoff (%)", p.impute.missCut]] : [])])}
      ${step("rollup", [["Method", esc(ROLLS[p.rollup.method])], ...(p.rollup.method === "topn" ? [["N", p.rollup.topn]] : [])])}
      ${step("stats", [["Test", esc(TESTS[s.test])], ["Fold change ≥", s.fc], ["p ≤", `${s.p} (${s.adj ? "BH-adjusted" : "raw"})`], ["Missing factor ≥", s.mf], ["Comparisons", (s.comps || []).map(c => esc(compName(c))).join("<br>") || "none"]])}
    </div></div>`;
  $("#sessin").onchange = e => { const fl = e.target.files[0]; if (fl) fl.text().then(openSession); };
}
function sessionData() {
  return { quantview: "session", version: D.meta.version, name: D.meta.name, precursors: N, samples: S.map(s => s.col), saved: new Date().toLocaleString(),
    design: st.design, contam: st.contam, qthr: st.qthr, ...(PHOS ? { locCut: LOC_CUT } : {}), proc: st.proc, accepted: st.accepted, stars: st.stars || [] };
}
function openSession(txt) {
  let j; try { j = JSON.parse(txt); } catch (e) { return modal("Session file", "<p>This is not a QuantView session file.</p>"); }
  if (j.quantview !== "session") return modal("Session file", "<p>This is not a QuantView session file.</p>");
  const same = j.name === D.meta.name && j.precursors === N && JSON.stringify(j.samples) === JSON.stringify(S.map(s => s.col));
  if (!same && !confirm(`This session was saved for ${j.name} (${(j.precursors || 0).toLocaleString()} precursors), not this file. Use its settings anyway?`)) return;
  if (same) Object.assign(st, { design: j.design, contam: j.contam, qthr: j.qthr });
  if (j.locCut != null) st.locCut = j.locCut;
  Object.assign(st, { proc: j.proc, pdraft: null, accepted: same ? j.accepted : {}, stars: same ? j.stars : st.stars });
  persist(); if (same) designChanged();
  $("#statusbar").textContent = `Opened the session saved ${j.saved}; reloading…`; setTimeout(() => location.reload(), 900);
}
function download(name, text, type) {
  const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], { type })); a.download = name; document.body.appendChild(a); a.click();
  setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
}

/* ---------- exports: the tables (as the DPDP app's Final_<norm>_stats.xlsx: sample info, raw precursors, raw peptides, the normalized
   data, one sheet per comparison) plus the settings and the methods ---------- */
function exportSheets(r, want) {
  const lin = st.expScale !== "log2", rows = Array.from(r.prot.rows), M = r.prot.M, mm = INPUT.m, cols = INPUT.cols, sheets = [];
  const S_ = (h, v) => ({ h, t: "s", v }), Nm = (h, v, t = "f") => ({ h, t, v: Array.from(v, x => x === x && x != null ? x : null) });
  const val = x => x === x ? (lin ? 2 ** x : x) : NaN, it = lin ? "i" : "f", unit = lin ? "" : " (log2)";
  const pinfo = idx0 => { const idx = Array.from(idx0); return [S_("Accession", idx.map(pi => P[pi].g)), S_("Genes", idx.map(pi => PHOS ? P[pi].gname : P[pi].gene)),
    ...(PHOS ? [S_("Sites", idx.map(pi => P[pi].site)), S_("Modified sequence", idx.map(pi => P[pi].mod || P[pi].seq)), Nm("Site localization (lowest)", idx.map(pi => P[pi].loc)), S_("Site localization (per site)", idx.map(pi => (P[pi].sites || []).map(x => x.p.toFixed(2)).join("; "))), S_("Localized (Y / P / N)", idx.map(pi => P[pi].cls || ""))] : []),
    S_("Description", idx.map(pi => P[pi].desc)), S_("Organism", idx.map(pi => P[pi].org))]; };
  sheets.push({ name: "Sample Info", cols: [S_("Label", cols.map(j => sLabel(j))), S_("Group", cols.map(j => sGroup(j).name)), S_("Run", cols.map(j => S[j].run || "")), S_("ID", cols.map(j => S[j].id || "")), Nm("Normalization factor", cols.map((j, a) => r.off?.[a] != null ? 2 ** -r.off[a] : NaN))] });
  const raw = (i, j) => { const x = Q[i * m + j]; return x === x && x > 0 ? x : NaN; };
  if (want.prec) { const ii = Array.from({ length: N }, (_, i) => i);
    sheets.push({ name: "Raw Precursor Data", cols: [...pinfo(ii.map(i => PR.p[i])), S_("Sequence", ii.map(i => PR.seqs[PR.s[i]])), S_("Modified sequence", ii.map(i => PR.mod[i] || PR.seqs[PR.s[i]])),
      Nm("Charge", ii.map(i => PR.z[i]), "i"), ...cols.map(j => Nm(sLabel(j), ii.map(i => raw(i, j)), "i"))] }); }
  if (want.pep) { const key = new Map(), list = [];
    for (let i = 0; i < N; i++) { const kk = PR.p[i] + ":" + PR.s[i]; let e = key.get(kk); if (!e) { e = { p: PR.p[i], s: PR.s[i], v: new Float64Array(cols.length).fill(NaN), n: 0 }; key.set(kk, e); list.push(e); }
      e.n++; cols.forEach((j, a) => { const x = raw(i, j); if (x === x) e.v[a] = (e.v[a] === e.v[a] ? e.v[a] : 0) + x; }); }
    // Detected_Imputed per peptide: its measured precursors per sample after the filters (as the protein column); filtered out = all "-"
    const pd = new Map(); for (let t = 0; t < r.keep.length; t++) { const ki = r.keep[t], kk = PR.p[ki] + ":" + PR.s[ki]; let c = pd.get(kk);
      if (!c) pd.set(kk, c = new Int32Array(mm)); for (let a = 0; a < mm; a++) { const x = r.Lf[t * mm + a]; if (x === x) c[a]++; } }
    const pdet = list.map(e => { const c = pd.get(e.p + ":" + e.s); return cols.map((_, a) => c && c[a] ? String(c[a]) : "-").join("."); });
    sheets.push({ name: "Raw Peptide Data", cols: [...pinfo(list.map(e => e.p)), S_("Sequence", list.map(e => PR.seqs[e.s])), S_("Position", list.map(e => PR.pos?.[e.s] ? String(PR.pos[e.s]) : "")),
      Nm("Precursors", list.map(e => e.n), "i"), S_("Detected_Imputed", pdet), ...cols.map((j, a) => Nm(sLabel(j), list.map(e => e.v[a]), "i"))] }); }
  const gcv = g => { const as = cols.map((j, a) => sGroup(j).name === g ? a : -1).filter(a => a >= 0);
    return rows.map((_, i) => { const x = as.map(a => M[i * mm + a]).filter(v => v === v).map(v => 2 ** v); if (x.length < 2) return NaN;
      const mu = x.reduce((s, v) => s + v, 0) / x.length; return 100 * Math.sqrt(x.reduce((s, v) => s + (v - mu) ** 2, 0) / (x.length - 1)) / mu; }); };
  const detCol = as => S_("Detected_Imputed", rows.map((_, i) => detStr(r, i, as)));
  if (want.final) sheets.push({ name: "Normalized Data", cols: [...pinfo(rows), Nm("Precursors", r.prot.np, "i"), detCol(cols.map((_, a) => a)), ...cols.map((j, a) => Nm(sLabel(j) + unit, rows.map((_, i) => val(M[i * mm + a])), it)),
    ...INPUT.groups.map(g => Nm(`${g.name} CV`, gcv(g.name)))] });
  // processed peptides, as DPDP's peptide_<norm> (Rollup: precursor_impute_<norm> summed per peptide): the filtered, normalized, imputed
  // precursors summed per peptide (protein + stripped sequence), with their count and Detected_Imputed; empty where nothing was there to sum
  if (want.ppep && !PHOS) { const list = pepTable(r);
    const pv = (e, a) => e.v[a] > 0 ? (lin ? e.v[a] : Math.log2(e.v[a])) : NaN;
    sheets.push({ name: "Normalized Peptide Data", cols: [...pinfo(list.map(e => e.p)), S_("Sequence", list.map(e => PR.seqs[e.s])), S_("Position", list.map(e => PR.pos?.[e.s] ? String(PR.pos[e.s]) : "")),
      Nm("Precursors", list.map(e => e.n), "i"), S_("Detected_Imputed", list.map(e => e.det)),
      ...cols.map((j, a) => Nm(sLabel(j) + unit, list.map(e => pv(e, a)), it))] }); }
  if (want.comps) pubComps(r).forEach(({ cp, c }) => { const nm = compName(cp).replace(/ v /, "_v_").replace(/\s+/g, ""), side = [...[].concat(cp.num), ...[].concat(cp.den)];
    const as = cols.map((j, a) => side.includes(sGroup(j).name) ? a : -1).filter(a => a >= 0), t = Array.from(c.keepMF);
    const ok = (arr) => Array.from(arr, (x, i) => t[i] ? x : NaN);
    sheets.push({ name: nm, cols: [...pinfo(rows), Nm("Precursors", r.prot.np, "i"), detCol(as), ...as.map(a => Nm(sLabel(cols[a]) + unit, rows.map((_, i) => val(M[i * mm + a])), it)),
      Nm(`${nm}_FC`, ok(c.fc)), Nm(`${nm}_log2FC`, ok(Array.from(c.fc, f => f > 0 ? Math.log2(f) : -Math.log2(-f)))), Nm(`${nm}_pval`, ok(c.p), "p"), Nm(`${nm}_adjpval`, ok(c.padj), "p"),
      Nm(`${nm}_MF`, c.mf), Nm(`${nm}_CV_N`, c.cvN), Nm(`${nm}_CV_D`, c.cvD), S_(`${nm}_Stats`, Array.from(c.call, x => x > 0 ? "Up" : x < 0 ? "Down" : ""))] }); });
  if (want.pw && PWR) sheets.push(...pwSheets(S_, Nm));   // Pathway (STRING, GSEA, topGO, GO slim, network)
  if (want.ph && PHR) sheets.push(...phSheets(S_, Nm));   // Phospho (Kinase Library, motif-x, sites, phosphopeptides)
  if (want.params) {
    const p = st.proc, kv = [];
    const walk = (pre, o) => Object.entries(o).forEach(([k, v]) => v && typeof v === "object" && !Array.isArray(v) ? walk(pre + k + ".", v) : kv.push([pre + k, typeof v === "object" ? JSON.stringify(v) : String(v)]));
    walk("", p); kv.push(["qvalue_cutoff", String(st.qthr)]); if (PHOS) kv.push(["site_localization_cutoff", String(LOC_CUT)]); Object.keys(STEPS).forEach(k => kv.push([`accepted.${k}`, isAccepted(k) ? st.accepted[k].time : "no"]));
    sheets.push({ name: "Parameters", cols: [S_("Setting", kv.map(x => x[0])), S_("Value", kv.map(x => x[1]))] });
    sheets.push({ name: "Methods", cols: [S_("Methods", methodsText(r))] });
  }
  return sheets;
}
function tsv(sheet) {
  const n = sheet.cols[0]?.v.length || 0, cell = (c, i) => { const v = c.v[i]; return v == null ? "" : c.t === "s" ? String(v).replace(/[\t\n\r]/g, " ") : String(c.t === "i" ? Math.round(v) : v); };
  const lines = [sheet.cols.map(c => c.h).join("\t")]; for (let i = 0; i < n; i++) lines.push(sheet.cols.map(c => cell(c, i)).join("\t"));
  return lines.join("\n");
}
function pubExport(box, r) {
  const W = { prec: true, pep: true, final: true, ppep: true, comps: true, pw: true, ph: true, params: true, ...(st.expWant || {}) }, comps = pubComps(r);
  const notAcc = Object.keys(STEPS).filter(k => !isAccepted(k));
  const ck = (k, l, tip) => `<label style="display:block;margin:3px 0" ${tip ? `data-tip="${esc(tip)}"` : ""}><input type="checkbox" data-ew="${k}" ${W[k] ? "checked" : ""}> ${l}</label>`;
  box.innerHTML = `<div class="card" style="max-width:820px"><h4>Export</h4><div style="padding:8px 14px">
    ${notAcc.length ? `<div class="yellowbox small">Not accepted yet: ${notAcc.map(k => STEPS[k]).join(", ")}. You can export anyway; the Parameters sheet records it.</div>` : `<div class="small" style="color:#2e7d32">✔ Every step is accepted.</div>`}
    <p><b>Tables</b> (as the DPDP app's Final stats workbook)</p>
    <label style="display:block;margin:3px 0"><input type="checkbox" checked disabled> Sample info (labels, groups, report columns, normalization factors)</label>
    ${ck("prec", `Raw precursor data (${N.toLocaleString()} rows, the report's values)`, "large: about 1 s per 10,000 rows to write")}
    ${ck("pep", PHOS ? "Raw peptide data by stripped sequence (sum of the raw precursors, phospho and not)" : "Raw peptide data (sum of the raw precursors)")}
    ${ck("final", `Normalized data (${r.prot.rows.length.toLocaleString()} ${ROWW()}, group CVs)`)}
    ${PHOS ? "" : ck("ppep", `Peptide data: the Peptide data table (${pepTable(r).length.toLocaleString()} peptides, sheet "Normalized Peptide Data"; processed precursors summed per peptide, with Detected_Imputed, as DPDP's peptide table)`)}
    ${ck("comps", `One sheet per comparison (${comps.length ? comps.map(x => esc(compName(x.cp))).join(", ") : "none applied"}): its samples, FC, p, BH p, MF, CVs, Up / Down`)}
    ${PWR ? ck("pw", `Pathway (${esc(PWR.made)}, STRING ${esc(PWR.string?.version)}): About, and per comparison the Up / Down terms, GSEA, GO topGO, GO slim and the network proteins (as DPDP's Pathway_STRING workbook)`) : `<label style="display:block;margin:3px 0" class="ev"><input type="checkbox" disabled> Pathway: not run yet (Pathway view)</label>`}
    ${PHR ? ck("ph", `Phospho (${esc(PHR.made)}, kinase-library ${esc(PHR.kinase_library?.version)}): About, and per comparison the Up / Down kinase tables (Ser/Thr, Tyr), motifs, sites and phosphopeptides (as DPDP's Phospho_motifs workbook)`) : PR.site ? `<label style="display:block;margin:3px 0" class="ev"><input type="checkbox" disabled> Phospho: not run yet (Phospho view)</label>` : ""}
    ${ck("params", "Parameters and methods text")}
    <p>Protein values as <select id="expsc"><option value="int">intensity (as DPDP)</option><option value="log2" ${st.expScale === "log2" ? "selected" : ""}>log2</option></select></p>
    <p>${ENGINE ? `<button class="btn primary" id="expx">Write the Excel file</button> <span class="ev">next to the .html, and downloaded here</span>`
                : `<span class="ev">Excel needs the R engine (python3 -m quantview serve). Offline: one tab-separated file per table.</span> <button class="btn primary" id="expt">Download the tables (.tsv)</button>`}</p>
    <div id="expmsg" class="small"></div>
    <p style="border-top:1px solid #ddd;padding-top:8px"><b>Also</b>: <button class="btn" data-act="pub-session">Download session file</button> <button class="btn" id="expm">Methods text (.txt)</button>
      ${ENGINE ? `<button class="btn" data-act="save-results" title="Write these results, their settings and the design into the .html file, so anyone who opens it sees them without the engine">Save results into the file</button>` : ""}</p></div></div>`;
  $$("[data-ew]", box).forEach(c => c.onchange = () => { st.expWant = { ...W, ...(st.expWant || {}), [c.dataset.ew]: c.checked }; persist(); });   // on top of the earlier ticks, not the ones drawn
  $("#expsc").onchange = e => { st.expScale = e.target.value; persist(); };
  $("#expm").onclick = () => download(`${D.meta.name}_methods.txt`, methodsText(r).join("\n\n"), "text/plain");
  const msg = t => { $("#expmsg").innerHTML = t; };
  if ($("#expt")) $("#expt").onclick = () => { const sh = exportSheets(r, { ...W, ...(st.expWant || {}) }); sh.forEach((s, z) => setTimeout(() => download(`${D.meta.name}_${s.name.replace(/\W+/g, "_")}.tsv`, tsv(s), "text/tab-separated-values"), z * 400)); msg(`${sh.length} files downloaded.`); };
  if ($("#expx")) $("#expx").onclick = async () => {
    msg("Collecting the tables…"); await new Promise(res => setTimeout(res, 30));
    try { const sh = exportSheets(r, { ...W, ...(st.expWant || {}) }), t0 = performance.now(); msg(`Writing ${sh.length} sheets in R…`);
      const res = await fetch("api/export", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ name: D.meta.name, sheets: sh }) });
      const j = await res.json(); if (!res.ok) throw new Error(j.error || res.statusText);
      msg(`Wrote <b>${esc(j.file)}</b> (${fmt(j.size / 1e6, 1)} MB, ${fmt((performance.now() - t0) / 1000, 1)} s) next to the .html: ${esc(j.path)}`);
      const a = document.createElement("a"); a.href = "api/export?f=" + encodeURIComponent(j.file); a.download = j.file; document.body.appendChild(a); a.click(); a.remove();
      fetch("api/log", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ time: new Date().toISOString(), event: "export", file: j.file, sheets: sh.map(s => s.name), notAccepted: notAcc }) }).catch(() => {});
    } catch (e) { msg(`<b style="color:#c00">Could not write the Excel file:</b> ${esc(e.message)}`); }
  };
}
