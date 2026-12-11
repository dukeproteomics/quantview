/* QuantView viewer: a Scaffold-style app for quantitative DIA proteomics. All data is embedded (gzip + base64).
   Processing runs in the R engine (engine/server.R) when the page is opened from it; without it, the in-page JS chain
   (process.js, verified against R) is the offline fallback, without the R-only methods (vsn, limpa). */
(async function () {
"use strict";
const $ = (s, el = document) => el.querySelector(s);
const $$ = (s, el = document) => Array.from(el.querySelectorAll(s));
const { esc, f: fmt } = QC_;

async function inflate(id, fmt = "gzip") {
  const s = $("#" + id).textContent.trim();
  if (!s) return new ArrayBuffer(0);
  const bin = atob(s), u = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) u[i] = bin.charCodeAt(i);
  return await new Response(new Blob([u]).stream().pipeThrough(new DecompressionStream(fmt))).arrayBuffer();
}
let D, Q, RT16, U8;
try {
  D = JSON.parse(new TextDecoder().decode(await inflate("qn-data")));
  Q = new Float32Array(await inflate("qn-f32")); RT16 = new Uint16Array(await inflate("qn-u16")); U8 = new Uint8Array(await inflate("qn-u8"));
} catch (e) {
  $("#loading").textContent = "Could not open this file (" + e.message + "). Please use a current Chrome, Edge, Firefox or Safari.";
  return;
}
const ENGINE = await QW.ping();   // the R engine, when the page came from it
// this computer account's own defaults (the engine keeps them in ~/.config/quantview/defaults.json; without it, this browser's)
let UDEF = null;
try { UDEF = ENGINE ? (await (await fetch("api/defaults", { cache: "no-store" })).json()).defaults : JSON.parse(localStorage.getItem("quantview:defaults") || "null"); } catch (e) { }
$("#loading").remove();

/* phospho files (Spectronaut localization columns; user, 2026-12-10: "the app can assume that we are staying at the peptide level for a
   phosphopeptide analysis"): the rows of the analysis are peptides (protein group + modified sequence), as DPDP's Peptide output for
   PTM runs; only the phosphopeptides are tested (DPDP's PTM rule). Each row keeps its protein's fields (acc, desc, org, flag, g),
   gene = the label shown everywhere ("GENE S48"; the gene alone in gname), prot = its protein group (PROTS), site, mod, seq, loc
   (localization: the lowest over its sites of the highest probability over runs and precursors; DPDP Local2 = Y at >= 0.75). */
const PHOS = !!D.prec.site, PROTS = D.proteins;
let LOC_CUT = 0.75;   // the site localization cutoff (DPDP ptm_local); the analyst sets it in Load (st.locCut), setLocCut applies it
if (PHOS) {
  const pr = D.prec, key = new Map(), ent = [], lp = [], idx = new Array(pr.n);
  for (let i = 0; i < pr.n; i++) {
    const md = pr.mod[i] || "", ph = /\[Phospho/.test(md), kk = pr.p[i] + "|" + (md || pr.seqs[pr.s[i]]);
    let k = key.get(kk);
    if (k == null) { k = ent.length; key.set(kk, k); const q = PROTS[pr.p[i]];
      ent.push({ ...q, gname: q.gene, prot: pr.p[i], seq: pr.seqs[pr.s[i]], mod: md, site: ph ? (pr.site[i] || "") : "", phos: ph }); lp.push(ph ? (pr.lp[i] || []).slice() : null); }
    else if (ph) { const a = lp[k], b = pr.lp[i] || []; for (let t = 0; t < b.length; t++) a[t] = Math.max(a[t] ?? 0, b[t]); if (!ent[k].site && pr.site[i]) ent[k].site = pr.site[i]; }
    idx[i] = k;
  }
  // per site (user, 2026-12-10, as the DPDP app's Local / Local2): each phospho residue keeps its own probability (highest over runs and
  // precursors); class Y = every site >= 0.75, P = some, N = none. loc = the lowest (sorting). Sites come from EG.ProteinPTMLocations
  // (protein positions, in peptide order); without them (150 of 82,581 precursors in 11485) the residue and its place in the peptide.
  ent.forEach((e, k) => { const l = lp[k];
    if (l) { let names = (e.site || "").split(",").filter(Boolean);
      if (names.length !== l.length) { names = []; const s = (e.mod || "").replace(/^_|_$/g, ""); let n = 0;
        for (let j = 0; j < s.length; j++) { if (s[j] === "[") { const t = s.indexOf("]", j); if (s.slice(j, t + 1) === "[Phospho (STY)]") names.push(`${s[j - 1] || "?"}${n} (peptide)`); j = t; continue; } n++; } }
      e.sites = l.map((p, t) => ({ s: names[t] || "?", p }));
      e.locTxt = e.sites.map(x => `${x.s} ${x.p.toFixed(2)}`).join("; "); }
    e.loc = l ? (l.length ? Math.min(...l) : 0) : NaN;
    e.gene = `${e.gname || e.n || e.acc} ${e.phos ? (e.site || "phospho") : e.seq}`; });
  pr.protOf = pr.p; pr.p = idx; D.proteins = ent;
}
const S = D.samples, m = S.length, N = D.prec.n, P = D.proteins, PR = D.prec;
// the words for a row of the analysis (user, 2026-12-10: in a phospho file the labels say phosphopeptides, not protein groups)
const ROW = PHOS ? { one: "phosphopeptide", many: "phosphopeptides", Many: "Phosphopeptides", rollTo: "peptides" } : { one: "protein", many: "proteins", Many: "Protein groups", rollTo: "proteins" };
/* a row's name for tooltips and titles: phospho files show the phosphopeptide (gene + site, modified sequence, localization), not
   the protein accessions (user: "on the volcanos I care about the phospho peptides not protein accessions") */
const locTip = () => `per site: the highest localization probability over runs and precursors (EG.PTMProbabilities); class Y = every site ≥ ${LOC_CUT}, P = some, N = none (set the cutoff in Load)`;
// class of each phosphopeptide at the cutoff: Y = every site at or above it, P = some, N = none
function setLocCut(v) { LOC_CUT = v; for (const e of D.proteins) if (e.sites) e.cls = !e.sites.length ? "N" : e.sites.every(x => x.p >= v) ? "Y" : e.sites.some(x => x.p >= v) ? "P" : "N"; }
const locHTML = q => q.sites ? `${q.sites.map(x => `<span style="color:${x.p >= LOC_CUT ? "#2e7d32" : "#c0392b"}">${esc(x.s)} ${x.p.toFixed(2)}</span>`).join("; ")} <b>${q.cls}</b>` : "";
const rowName = q => PHOS ? `<b>${esc(q.gname || q.n || q.acc)} ${esc(q.phos ? q.site || "phospho" : "")}</b> <span style="font-family:monospace;font-size:.92em">${esc(q.mod || q.seq || "")}</span>${q.sites ? ` · <span data-tip="${esc(locTip())}">localization ${locHTML(q)}</span>` : ""}` : `<b>${esc(q.gene || q.acc)}</b> ${esc(q.g)}`;
const QCODE = U8.subarray(0, N * m), IMP = U8.subarray(N * m, 2 * N * m);
const PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647", "#8c564b", "#17becf"];
const SPQC_COL = "#7f7f7f";
// phospho file: the analysis rows are peptides by modified sequence (phospho or not); the "peptide" level is the stripped sequence
const LEVELS = PHOS ? { protein: "Peptides (modified sequence)", peptide: "Peptides (stripped sequence)", precursor: "Precursors" } : { protein: "Protein groups", peptide: "Peptides", precursor: "Precursors" };
/* the browser's copy of the analyst's settings: keyed by the experiment and its data, not the build time, so a rebuilt file keeps them
   (until 2026-12-09 the key held the build time and every rebuild started over) */
const KEY = "quantview:" + (D.meta.name || "") + ":" + N + "x" + m + (PHOS ? ":pep" : "");   // phospho files: rows are peptides, so their own settings
function oldKeyState() {   // the newest copy under a former (build-time) key of this experiment
  const pre = "quantview:" + (D.meta.name || "") + ":", ks = [];
  for (let i = 0; i < localStorage.length; i++) { const k = localStorage.key(i); if (k.startsWith(pre) && /\d{4}-\d\d-\d\d \d\d:\d\d$/.test(k)) ks.push(k); }
  ks.sort(); return ks.length ? localStorage.getItem(ks[ks.length - 1]) : null;
}

/* ---------- state ---------- */
function sheetDesign() {
  const names = [...new Set(S.map(s => s.group))];
  const nonQ = names.filter(g => !/spqc|pool/i.test(g)), q = names.filter(g => /spqc|pool/i.test(g));
  return { groups: [...nonQ, ...q].map((g, i) => ({ name: g, color: /spqc|pool/i.test(g) ? SPQC_COL : PAL[i % PAL.length], spqc: /spqc|pool/i.test(g) })),
           samples: S.map(s => ({ group: s.group, label: s.label, include: true })) };
}
const st = { stage: "raw", view: "load", tab: "overview", level: "protein", qthr: 0.01, showSPQC: true, hideContam: false, pair: [0, 1],
             pcx: 0, pcy: 1, approved: false, design: sheetDesign(), contam: { add: [], remove: [] } };
try { const sv = JSON.parse(localStorage.getItem(KEY) || oldKeyState() || "null"); if (sv) Object.assign(st, sv); } catch (e) { }
/* with the engine the settings are also kept in <file>.state.json next to the .html (any browser, a cleared cache, a rebuild);
   the newer of the two copies wins */
if (ENGINE) try { const j = await (await fetch("api/state", { cache: "no-store" })).json();
  if (j.state && (j.state.savedAt || 0) > (st.savedAt || 0)) Object.assign(st, j.state); } catch (e) { }
if (PHOS) setLocCut(st.locCut ?? 0.75);
if ((st.rows || "prot") !== (PHOS ? "pep" : "prot")) { st.stars = []; st.cmpProt = null; st.rows = PHOS ? "pep" : "prot"; }   // stars made on proteins don't apply to peptide rows
/* results saved into this file by the R engine ("Save results into the file"): the result, its settings and the design.
   The first time a saved version is opened here, its settings and design replace the browser's own; later edits are kept. */
let SAVED = null;
if ($("#qn-results")) try { const { h, b } = QW.unpack(await inflate("qn-results", "deflate")); const res = QW.toResult(h, b); delete res.saved; SAVED = { meta: h.saved, res }; }
  catch (e) { console.error("saved results could not be read", e); }
if (SAVED && st.savedSeen !== SAVED.meta.time) { const s = SAVED.meta.state;
  Object.assign(st, { design: s.design, qthr: s.qthr, contam: s.contam || { add: [], remove: [] }, stage: s.stage || "proc", proc: JSON.parse(JSON.stringify(SAVED.meta.params)), savedSeen: SAVED.meta.time, approved: true }); }
/* the analyst's design (groups, names, labels, colours) and contaminant list, written into this file by the engine (block qn-design)
   whenever they change; samples matched by report column. Newer than the browser's copy -> it replaces it. */
let DSAVED = null;
if ($("#qn-design")) try { DSAVED = JSON.parse($("#qn-design").textContent); } catch (e) { console.error("design block could not be read", e); }
if (DSAVED && st.designSeen !== DSAVED.time) {
  const ks = S.map(s => DSAVED.cols.indexOf(s.col)), names = new Set((DSAVED.design.groups || []).map(g => g.name));
  if (ks.every(k => k >= 0) && ks.every(k => names.has(DSAVED.design.samples[k].group))) {
    st.design = { groups: DSAVED.design.groups, samples: ks.map(k => DSAVED.design.samples[k]) };
    if (DSAVED.contam) st.contam = { add: [].concat(DSAVED.contam.add || []), remove: [].concat(DSAVED.contam.remove || []) };
    st.designSeen = DSAVED.time;
  }
}
/* a design or contaminant-list change: kept in this browser at once and, with the engine, written into the file, its setup.json and
   the sample sheet (debounced), so a reload, another browser or a rebuild shows the same names */
let designTimer = null, designNoEngineSaid = false;
function designChanged() {
  persist();
  if (!ENGINE) { if (!designNoEngineSaid) { designNoEngineSaid = true;
    $("#statusbar").textContent = "Group and label changes are kept in this browser only. Open the file with the QuantView engine to save them into the file and the sample sheet."; } return; }
  clearTimeout(designTimer);
  designTimer = setTimeout(async () => {
    $("#statusbar").textContent = "Saving the groups and labels into the file and the sample sheet" + (PROC.busy ? " (after the calculation that is running)..." : "...");
    try {
      const r = await fetch("api/design", { method: "POST", headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ design: st.design, cols: S.map(s => s.col), contam: st.contam }) });
      const j = await r.json(); if (!r.ok) throw new Error(j.error || r.statusText);
      st.designSeen = j.time; persist();
      const pr = [].concat(j.problems || []);
      $("#statusbar").textContent = `Saved the groups and labels into ${j.wrote.join(", ")} (${j.time}).` + (pr.length ? ` Note for the DPDP pipeline: ${pr.join(" ")}` : "");
    } catch (e) { $("#statusbar").textContent = "Could not save the groups: " + e.message; }
  }, 500);
}
let stateTimer = null;
function persist() {
  st.savedAt = Date.now();
  const keep = { rows: st.rows, level: st.level, qthr: st.qthr, locCut: st.locCut, showSPQC: st.showSPQC, hideContam: st.hideContam, approved: st.approved, design: st.design, proc: st.proc, pdraft: st.pdraft, accepted: st.accepted, stars: st.stars, cmpTab: st.cmpTab, pp: st.pp, pubTab: st.pubTab, scX: st.scX, scY: st.scY, stage: st.stage, pw: st.pw, pwTab: st.pwTab, pwComp: st.pwComp, pwOnt: st.pwOnt, ph: st.ph, phTab: st.phTab, phComp: st.phComp, phDir: st.phDir, phKt: st.phKt, savedSeen: st.savedSeen, contam: st.contam, designSeen: st.designSeen, savedAt: st.savedAt };
  try { localStorage.setItem(KEY, JSON.stringify(keep)); } catch (e) { }
  if (ENGINE) { clearTimeout(stateTimer); stateTimer = setTimeout(() => fetch("api/state", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(keep) })
    .catch(e => console.error("settings not saved next to the file", e)), 400); }
}
(location.hash.slice(1) || "").split("&").forEach(kv => { const [k, v] = kv.split("="); if (!v) return;
  if (k === "view") st.view = v; if (k === "tab") st.tab = v; if (k === "level" && LEVELS[v]) st.level = v; });

const grp = name => st.design.groups.find(g => g.name === name) || { name, color: "#999", spqc: false };
const sGroup = j => grp(st.design.samples[j].group);
const sColor = j => sGroup(j).color;
const sLabel = j => st.design.samples[j].label;

/* ---------- computing ---------- */
let C = {};   // current results
function rollup(valid, keyOf, nKeys) {
  const lin = new Float64Array(nKeys * m), cnt = new Uint16Array(nKeys * m);
  for (let i = 0; i < N; i++) {
    const k = keyOf(i); if (k < 0) continue;
    for (let j = 0; j < m; j++) if (valid[i * m + j]) { lin[k * m + j] += Q[i * m + j]; cnt[k * m + j]++; }
  }
  const M = new Float32Array(nKeys * m);
  for (let x = 0; x < M.length; x++) M[x] = cnt[x] ? Math.log2(lin[x]) : NaN;
  return M;
}
/* ---------- the contaminant list: the built-in rules (build: quantview/load.py flag_protein) plus the analyst's changes ---------- */
let CONTAM = new Set();
const ruleContam = p => p.flag === "contaminant";
function contamCalc() {
  const add = new Set(st.contam.add), off = new Set(st.contam.remove);
  CONTAM = new Set(); P.forEach((p, i) => { if ((ruleContam(p) && !off.has(p.g)) || add.has(p.g)) CONTAM.add(i); });
}
const contamWhy = p => !ruleContam(p) ? "added by you" : /trypsin/i.test(p.desc) ? `built-in rule: trypsin, the digestion enzyme (pig or cow)`
  : `built-in rule: human keratin (skin, dust), and the samples are ${D.meta.sample_org || "not human"}`;
let PSTAT = null;   // precursors and summed raw intensity per protein group (for the list)
function protStats() {
  if (PSTAT) return PSTAT;
  const np = new Int32Array(P.length), sum = new Float64Array(P.length);
  for (let i = 0; i < N; i++) { const pi = PR.p[i]; np[pi]++; for (let j = 0; j < m; j++) { const v = Q[i * m + j]; if (v > 0) sum[pi] += v; } }
  const rank = new Int32Array(P.length); Array.from(sum.keys()).sort((a, b) => sum[b] - sum[a]).forEach((pi, r) => rank[pi] = r + 1);
  return PSTAT = { np, rank };
}
function contamDialog(keep = {}) {
  const ps = protStats(), so = D.meta.sample_org || "", inList = [...CONTAM].sort((a, b) => ps.rank[a] - ps.rank[b]);
  const special = i => P[i].flag === "spike" || P[i].flag === "constant";
  const sp2 = so.split(" ").slice(0, 2).join(" ");   // genus + species: subspecies and strains count as the sample organism
  const cand = P.map((p, i) => i).filter(i => !CONTAM.has(i) && !special(i) && P[i].org && !P[i].org.startsWith(sp2)).sort((a, b) => ps.rank[a] - ps.rank[b]);
  const q = (keep.q || "").trim().toLowerCase();
  const found = q.length < 2 ? [] : P.map((p, i) => i).filter(i => !CONTAM.has(i) && `${P[i].gene} ${P[i].g} ${P[i].n} ${P[i].desc} ${P[i].org}`.toLowerCase().includes(q)).sort((a, b) => ps.rank[a] - ps.rank[b]).slice(0, 25);
  const tbl = (ids, on, why) => ids.length ? `<table class="grid" style="width:100%;margin:4px 0 12px"><tr><th>On the list</th><th>Gene</th><th>Protein group</th><th>Description</th><th>Organism</th>${why ? "<th>Why</th>" : ""}<th>Precursors</th><th title="By summed raw intensity, of ${P.length.toLocaleString()} protein groups">Intensity rank</th></tr>
    ${ids.map(i => `<tr><td><input type="checkbox" data-ct="${i}" ${on ? "checked" : ""}></td><td>${esc(P[i].gene)}</td><td>${esc(P[i].g)}</td><td>${esc(P[i].desc)}</td><td>${esc(P[i].org)}</td>${why ? `<td class="ev">${esc(contamWhy(P[i]))}</td>` : ""}<td class="num">${ps.np[i]}</td><td class="num">${ps.rank[i].toLocaleString()}</td></tr>`).join("")}</table>` : `<p class="ev">none</p>`;
  const sp = P.map((p, i) => i).filter(special);
  modal("Contaminant list", `<div style="max-width:1150px">
    <p>Proteins added to the samples during preparation, not part of the biology. Proteins on this list are <b>flagged</b> and stay in the data.
    Process → Filter → <i>Contaminants: remove</i> takes their precursors out before the other filters; View → <i>Hide Contaminants</i> hides them in the plots.
    The list is saved with the experiment (and into the file with the results).</p>
    <p class="ev">Built-in rules (when the file is built): trypsin from pig or cow (the digestion enzyme; not trypsin inhibitors), and human keratins when the
    samples are not human (sample organism here: <b>${esc(so)}</b>, the most common organism in the report). Tick or untick any protein to change the list.</p>
    <h3>On the list (${inList.length})</h3>${tbl(inList, true, true)}
    <h3>Not from ${esc(so)} and not on the list (${cand.length})</h3><p class="ev">Possible additions: proteins from other organisms, e.g. beads, enzymes or blocking reagents.</p>${tbl(cand, false, false)}
    <h3>Add any protein</h3><input id="ctq" placeholder="gene, accession, name or description" size="44" value="${esc(keep.q || "")}"> <span class="ev">${q.length >= 2 ? `${found.length}${found.length === 25 ? "+" : ""} matches not on the list` : "type 2 or more letters"}</span>
    ${q.length >= 2 ? tbl(found, false, false) : ""}
    ${sp.length ? `<p class="ev">Spike-ins (${sp.map(i => esc(P[i].gene || P[i].acc)).join(", ")}) are QC standards with their own plots, never contaminants.</p>` : ""}
    <div class="acts" style="margin-top:10px"><button class="btn" id="ctreset" ${st.contam.add.length || st.contam.remove.length ? "" : "disabled"}>Back to the built-in rules</button>
    <span class="ev">${st.contam.add.length} added, ${st.contam.remove.length} taken off by you</span></div></div>`);
  $(".modal-box").style.width = "min(1250px, 96vw)";   // this list needs the room; other dialogs reset it
  $$("#modal-body [data-ct]").forEach(c => c.onchange = () => {
    const p = P[+c.dataset.ct], rule = ruleContam(p);
    st.contam.add = st.contam.add.filter(g => g !== p.g); st.contam.remove = st.contam.remove.filter(g => g !== p.g);
    if (c.checked && !rule) st.contam.add.push(p.g);
    if (!c.checked && rule) st.contam.remove.push(p.g);
    designChanged(); refresh(); contamDialog({ q: $("#ctq").value });
  });
  const ctq = $("#ctq"); ctq.oninput = () => { clearTimeout(ctq._t); ctq._t = setTimeout(() => { contamDialog({ q: ctq.value }); const n = $("#ctq"); n.focus(); n.setSelectionRange(n.value.length, n.value.length); }, 250); };
  $("#ctreset").onclick = () => { st.contam = { add: [], remove: [] }; designChanged(); refresh(); contamDialog({ q: $("#ctq").value }); };
}

function recalc() {
  const t0 = performance.now();
  contamCalc();
  const code = Math.round(-Math.log10(st.qthr) * 20);
  const valid = new Uint8Array(N * m);
  const drop = new Uint8Array(N);
  if (st.hideContam) for (let i = 0; i < N; i++) if (CONTAM.has(PR.p[i])) drop[i] = 1;
  for (let i = 0; i < N; i++) {
    if (drop[i]) continue;
    for (let j = 0; j < m; j++) { const x = i * m + j, v = Q[x], c = QCODE[x]; valid[x] = v === v && (c === 255 || c >= code) ? 1 : 0; }
  }
  const prec = new Float32Array(N * m);
  for (let x = 0; x < N * m; x++) prec[x] = valid[x] ? Math.log2(Q[x]) : NaN;
  const pep = rollup(valid, i => PR.s[i], PR.seqs.length), prot = rollup(valid, i => PR.p[i], P.length);
  const mats = { precursor: prec, peptide: pep, protein: prot };
  // only rows measured somewhere
  const rowsOf = M => { const r = []; const n = M.length / m; for (let i = 0; i < n; i++) { for (let j = 0; j < m; j++) if (M[i * m + j] === M[i * m + j]) { r.push(i); break; } } return r; };
  const counts = {}; for (const L in mats) { counts[L] = new Array(m).fill(0); const M = mats[L], n = M.length / m; for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) if (M[i * m + j] === M[i * m + j]) counts[L][j]++; }
  const rows = {}; for (const L in mats) rows[L] = rowsOf(mats[L]);
  C = { valid, mats, counts, rows, M: mats[st.level], R: rows[st.level], ms: 0 };
  // samples used by plots
  C.inc = st.design.samples.map((s, j) => s.include ? j : -1).filter(j => j >= 0);
  C.cols = C.inc.filter(j => st.showSPQC || !sGroup(j).spqc);
  // the processing chain restarts when what it reads changes: q cutoff, which samples, which groups
  const sig = JSON.stringify([st.qthr, st.design.samples.map(s => [s.group, s.include]), st.design.groups.map(g => [g.name, g.spqc]), st.contam]);
  if (sig !== PROC.sig) { PROC.sig = sig; PROC.res = null; procInit(); }
  if (st.stage === "proc" && PROC.res) useProcessed();
  C.ms = performance.now() - t0;
}
/* QC on the processed data: precursors = normalized + imputed, peptides = their sums, proteins = the chosen rollup */
function useProcessed() {
  const r = PROC.res, k = INPUT.m, cols = INPUT.cols;
  const prec = new Float32Array(N * m).fill(NaN);
  r.keep.forEach((i, a) => { for (let b = 0; b < k; b++) prec[i * m + cols[b]] = r.Li[a * k + b]; });
  const lin = new Float64Array(PR.seqs.length * m), pep = new Float32Array(PR.seqs.length * m).fill(NaN);
  r.keep.forEach(i => { const s2 = PR.s[i]; for (const j of cols) { const v = prec[i * m + j]; if (v === v) lin[s2 * m + j] += 2 ** v; } });
  for (let x = 0; x < lin.length; x++) if (lin[x] > 0) pep[x] = Math.log2(lin[x]);
  const prot = new Float32Array(P.length * m).fill(NaN);
  r.prot.rows.forEach((pi, a) => { for (let b = 0; b < k; b++) prot[pi * m + cols[b]] = r.prot.M[a * k + b]; });
  const mats = { precursor: prec, peptide: pep, protein: prot };
  const rowsOf = M => { const out = [], n2 = M.length / m; for (let i = 0; i < n2; i++) for (let j = 0; j < m; j++) if (M[i * m + j] === M[i * m + j]) { out.push(i); break; } return out; };
  C.mats = mats; C.rows = {}; C.counts = {};
  for (const L in mats) { C.rows[L] = rowsOf(mats[L]); C.counts[L] = new Array(m).fill(0); for (const i of C.rows[L]) for (let j = 0; j < m; j++) if (mats[L][i * m + j] === mats[L][i * m + j]) C.counts[L][j]++; }
  C.M = mats[st.level]; C.R = C.rows[st.level];
}
const featName = (L, i) => L === "protein" ? (P[i].gene || P[i].n || P[i].acc) : L === "peptide" ? PR.seqs[i] : (PR.mod[i] || PR.seqs[PR.s[i]]) + "/" + PR.z[i] + "+";
const featTip = (L, i) => L === "protein" ? `<b>${esc(P[i].gene || P[i].n)}</b> ${esc(P[i].acc)}<br>${esc(P[i].desc)}<br><i>${esc(P[i].org)}</i>` : esc(featName(L, i));
function colOf(M, j, rows) { const o = new Float32Array(rows.length); rows.forEach((i, k) => o[k] = M[i * m + j]); return o; }
function groupsInPlay() {
  const gs = st.design.groups.map(g => ({ ...g, cols: C.cols.filter(j => st.design.samples[j].group === g.name) })).filter(g => g.cols.length);
  return gs;
}

/* ---------- chrome ---------- */
function fillSel(sel, opts, val) { sel.innerHTML = opts.map(([v, l]) => `<option value="${v}" ${v == val ? "selected" : ""}>${l}</option>`).join(""); }
fillSel($("#level"), Object.entries(LEVELS).filter(([k]) => D.meta.level !== "protein" || k === "protein"), st.level);
fillSel($("#qthr"), [[0.001, "0.001"], [0.005, "0.005"], [0.01, "0.01"], [0.05, "0.05"], [1, "any"]], st.qthr);
$("#stage").onchange = e => { st.stage = e.target.value; persist(); refresh(); };
$("#level").onchange = e => { st.level = e.target.value; persist(); refresh(); };
$("#qthr").onchange = e => { st.qthr = +e.target.value; persist(); refresh(); };

document.addEventListener("click", e => {
  const mnu = e.target.closest(".menu");
  $$(".menu").forEach(x => { if (x !== mnu) x.classList.remove("open"); });
  if (mnu && !e.target.closest(".dropdown")) mnu.classList.toggle("open");
  const a = e.target.closest("[data-act]");
  if (a) { $$(".menu").forEach(x => x.classList.remove("open")); action(a.dataset.act, a); }
  const nb = e.target.closest(".navbtn"); if (nb) show(nb.dataset.view);
  const tb = e.target.closest(".tab[data-tab]"); if (tb) { st.tab = tb.dataset.tab; hash(); render(); }
});
function action(a, el) {
  if (a.startsWith("view-")) return show(a.slice(5));
  if (procAction(a)) return;
  if (a.startsWith("pair:")) { const [, i, j] = a.split(":"); st.pair = [+i, +j]; return render(); }
  ({
    "print": () => window.print(), "export-matrix": exportMatrix, "export-design": exportDesign,
    "toggle-spqc": () => { st.showSPQC = !st.showSPQC; persist(); refresh(); },
    "toggle-contam": () => { st.hideContam = !st.hideContam; persist(); refresh(); },
    "reset-design": () => { st.design = sheetDesign(); designChanged(); refresh(); },
    "approve": () => { st.approved = true; persist(); show("organize"); },
    "contam-list": () => contamDialog(), "help": helpDialog, "glossary": glossaryDialog, "about": aboutDialog,
  })[a]?.();
}
const TITLES = { load: "Load Data", organize: "Organize", qc: "Quality Control", process: "Process", compare: "Compare", pathway: "Pathway", phospho: "Phospho", publish: "Publish" };
function hash() { history.replaceState(null, "", `#view=${st.view}${st.view === "qc" ? "&tab=" + st.tab : ""}&level=${st.level}`); }
function show(v) {
  st.view = v; hash();
  $$(".navbtn").forEach(b => b.classList.toggle("active", b.dataset.view === v));
  $$(".view").forEach(b => b.classList.toggle("active", b.id === "view-" + v));
  $("#wintitle").textContent = `QuantView - ${TITLES[v]} - ${D.meta.name || ""}`;
  render();
}
function refresh() { recalc(); render(); }
function render() {
  $("#chk-spqc").textContent = st.showSPQC ? "✓" : "";
  $("#chk-contam").textContent = st.hideContam ? "✓" : "";
  $("#level").value = st.level; $("#stage").value = st.stage === "proc" && PROC.res ? "proc" : "raw";
  $("#legend").innerHTML = st.design.groups.filter(g => st.design.samples.some(s => s.group === g.name && s.include))
    .map(g => `<span><i class="swatch" style="background:${g.color}"></i>${esc(g.name)}</span>`).join("");
  dashboard(); POPN = 0;
  ({ load: renderLoad, organize: renderOrganize, qc: renderQC, process: renderProcess, compare: renderCompare, pathway: renderPathway, phospho: renderPhospho, publish: renderPublish })[st.view]();
  popDone(); bindZooms();
  $("#statusbar").textContent = `${D.meta.name} · ${D.meta.format} · ${D.meta.level}-level report · ${C.inc.length} of ${m} samples included · ` +
    `${LEVELS[st.level].toLowerCase()} shown, ${st.stage === "proc" && PROC.res ? "processed values (" + esc(NORMS[PROC.res.params.norm.method]) + ", " + esc(IMPS[PROC.res.params.impute.method]) + ", " + esc(ROLLS[PROC.res.params.rollup.method]) + ")" : "raw values"} · ` +
    (PROC.readOnly ? `saved R results (${SAVED.meta.time})${PROC.res?.liveStats ? ", statistics recomputed in the browser" : ""} · ` : `engine: ${ENGINE_NAME} · `) + (PROC.res ? `chain: filter ${PROC.res.t.filter.toFixed(0)} · normalize ${PROC.res.t.norm.toFixed(0)} · impute ${PROC.res.t.impute.toFixed(0)} · roll up ${PROC.res.t.rollup.toFixed(0)} · stats ${PROC.res.t.stats.toFixed(0)} ms` : "chain: computing…");
}
function dashboard() {
  const pc = C.rows.protein.length, pp = C.rows.peptide.length, pr = C.rows.precursor.length;
  const M = C.M, R = C.R; let miss = 0; for (const i of R) for (const j of C.inc) if (M[i * m + j] !== M[i * m + j]) miss++;
  const ng = new Set(C.inc.map(j => st.design.samples[j].group)).size;
  // one short line in the toolbar (user, 2026-12-09: no info box in the corner); the rest in its tooltip
  const mp = fmt(100 * miss / Math.max(1, R.length * C.inc.length), 1), el = $("#tbstats");
  el.innerHTML = PHOS ? `${C.rows.protein.filter(i => P[i].phos).length.toLocaleString()} phosphopeptides (of ${pc.toLocaleString()} peptides) · ${pr.toLocaleString()} precursors · ${mp}% missing`
    : `${pc.toLocaleString()} proteins · ${pr.toLocaleString()} precursors · ${mp}% missing`;
  el.dataset.tip = `<b>${esc(D.meta.name)}</b><br>${C.inc.length} samples in ${ng} groups<br>${PHOS ? `${C.rows.protein.filter(i => P[i].phos).length.toLocaleString()} phosphopeptides (of ${pc.toLocaleString()} peptides)` : `${pc.toLocaleString()} protein groups`} · ${pp.toLocaleString()} peptides · ${pr.toLocaleString()} precursors<br>${mp}% of the ${esc(st.level)} values missing (raw, at the q-value cutoff)`;
}
/* tooltip */
const tip = $("#tip");
document.addEventListener("mousemove", e => {
  const t = e.target.closest?.("[data-tip]");
  if (!t || !t.dataset.tip) return tip.classList.add("hidden");
  tip.innerHTML = t.dataset.tip; tip.classList.remove("hidden");
  tip.style.left = Math.min(e.clientX + 14, innerWidth - tip.offsetWidth - 8) + "px";
  tip.style.top = Math.min(e.clientY + 14, innerHeight - tip.offsetHeight - 8) + "px";
});
function modal(title, html) { $(".modal-box").style.width = ""; $("#modal-title").textContent = title; $("#modal-body").innerHTML = html; $("#modal").classList.remove("hidden"); }
$("#modal-close").onclick = () => $("#modal").classList.add("hidden");
$("#modal").addEventListener("click", e => { if (e.target.id === "modal") $("#modal").classList.add("hidden"); });

/* ---------- Load view: setup checklist + Approve Settings ---------- */
function missingStats(L) {
  const M = C.mats[L], R = C.rows[L], cols = C.inc;
  let miss = 0, onoff = 0;
  const gs = st.design.groups.map(g => cols.filter(j => st.design.samples[j].group === g.name && !g.spqc)).filter(c => c.length);
  for (const i of R) {
    for (const j of cols) if (M[i * m + j] !== M[i * m + j]) miss++;
    const full = gs.map(c => c.every(j => M[i * m + j] === M[i * m + j])), none = gs.map(c => c.every(j => M[i * m + j] !== M[i * m + j]));
    if (full.some(x => x) && none.some(x => x)) onoff++;
  }
  return { pct: 100 * miss / Math.max(1, R.length * cols.length), onoff, n: R.length };
}
function loadingSpread() {
  const tot = C.inc.map(j => { let s = 0; for (let i = 0; i < N; i++) if (C.valid[i * m + j]) s += Q[i * m + j]; return s; });
  const med = QS.median(tot); return { tot, med, lo: Math.min(...tot) / med, hi: Math.max(...tot) / med };
}
function renderLoad() {
  const v = $("#view-load"), meta = D.meta;
  const probs = meta.problems || [], flags = { spike: 0, constant: 0, contaminant: 0 };
  P.forEach(p => { if (flags[p.flag] != null) flags[p.flag]++; });
  const spqc = S.filter(s => s.spqc).length, groups = [...new Set(S.filter(s => !s.spqc).map(s => s.group))];
  const ms = missingStats(st.level), ls = loadingSpread();
  const row = (ok, k, val, ev) => `<div class="steprow"><span class="ic ${ok === true ? "ok" : ok === false ? "bad" : "warn"}">${ok === true ? "✔" : ok === false ? "✖" : "▲"}</span><span class="k">${k}</span><span>${val}${ev ? `<div class="ev">${ev}</div>` : ""}</span></div>`;
  const lvl = { precursor: PHOS ? "Precursor level (phospho localization columns: a phosphopeptide analysis; precursors sum to peptides)" : "Precursor level (peptide-level data: rolls up to peptides and proteins)", protein: "Protein level", ptm: "PTM site level" }[meta.level];
  const minRep = Math.min(...groups.map(g => S.filter(s => s.group === g).length));
  v.innerHTML = `<div class="pane grow"><div class="pane-title">Experiment setup</div><div class="pane-body setup">
    <h2>${esc(meta.name)} ${meta.project ? `<span class="badge">project ${esc(meta.project)}</span>` : ""}</h2>
    ${row(true, "Search report", `<b>${esc(meta.report)}</b>`, `${esc(meta.format)} · ${meta.n_columns} columns · ${N.toLocaleString()} rows · built ${esc(meta.built)}`)}
    ${row(true, "Data type (auto-detected)", `<b>${esc(lvl)}</b>`, meta.evidence.map(esc).join(" · "))}
    ${meta.sample_sheet ? row(probs.length ? false : true, "Sample sheet", `<b>${esc(meta.sample_sheet)}</b>: ${m} samples matched to ${m} report columns`, probs.length ? probs.map(esc).join("<br>") : "every sample ID is in its run name")
      : row(null, "Sample sheet", `none: ${m} samples made from the ${m} report columns (S1–S${m}, IDs from the run names)`, "set groups, labels and SPQC in Organize")}
    ${row(groups.length >= 2 ? true : null, "Groups", groups.map(g => `<span class="badge">${esc(g)} ×${S.filter(s => s.group === g).length}</span>`).join(" ") + (spqc ? ` + <span class="badge">SPQC ×${spqc}</span>` : ""), groups.length >= 2 ? `${groups.length} groups to compare; smallest has ${minRep} replicates` : "fewer than two groups: comparisons need two")}
    ${row(flags.spike || flags.constant ? true : null, "Spike-ins", `casein (by level): ${flags.spike} protein groups · ADH (constant): ${flags.constant}`, "design levels from the sheet's QC Spike Level: " + [...new Set(S.map(s => s.spike))].join(", "))}
    ${row(true, "Contaminants", `${CONTAM.size} protein groups on the contaminant list <button class="btn" data-act="contam-list">See / edit the list</button>`, `built-in rules: trypsin (pig, cow), human keratin (sample organism: ${esc(meta.sample_org)})${st.contam.add.length || st.contam.remove.length ? `; ${st.contam.add.length} added, ${st.contam.remove.length} taken off by you` : ""}; flagged, not removed`)}
    <h2 style="margin-top:14px">Approve settings</h2>
    <div class="yellowbox">These are the recommended starting settings for this dataset. Change any of them here or later in the toolbar;
    every view recomputes at once. Filtering, normalization and imputation are chosen in <b>Process</b>, where each choice shows its effect on the final results.</div>
    <table class="approve"><tr><th>Setting</th><th>Recommended</th><th>Why</th></tr>
      <tr><td>Analysis level</td><td><select id="ap-level">${Object.entries(LEVELS).map(([k, l]) => `<option value="${k}" ${k === st.level ? "selected" : ""}>${l}</option>`).join("")}</select></td><td class="why">${PHOS ? `The report has phosphosite localization, so the analysis stays at the peptide level: each modified peptide is the sum of its precursors, and the questions are about phosphopeptides.` : `The report has precursors, so proteins (sum of their precursors) and peptides can both be built. Protein level answers "which proteins change".`}</td></tr>
      ${PHOS ? `<tr><td>Site localization ≥</td><td><input id="ap-loc" type="number" min="0.5" max="1" step="0.05" value="${LOC_CUT}" style="width:70px"></td><td class="why">A phosphosite is localized when its localization probability (the highest over runs and precursors) reaches this; a phosphopeptide is Y when every site does, P when some do, N when none do. 0.75 is the usual cutoff (MaxQuant class I). Used for the classes, filters and methods, and as the Phospho view's starting cutoff. Every phosphopeptide is still tested.</td></tr>` : ""}
      <tr><td>Precursor q-value</td><td><select id="ap-q">${[0.001, 0.005, 0.01, 0.05].map(q => `<option ${q === st.qthr ? "selected" : ""}>${q}</option>`).join("")}</select></td><td class="why">1% is the report's own cutoff; values Spectronaut filtered are already missing.</td></tr>
      <tr><td>SPQC samples</td><td>QC reference only</td><td class="why">${spqc} pooled QC injections: used to judge precision (CV) and for filters; never in a comparison.</td></tr>
      <tr><td>Contaminants</td><td>Flag, keep</td><td class="why">${CONTAM.size} protein groups on the contaminant list (<a href="#" data-act="contam-list">see / edit</a>). They stay in the data, flagged; Process → Filter can remove them, View → Hide Contaminants hides them.</td></tr>
      <tr><td>Missing values</td><td>Decide in Process</td><td class="why">${fmt(ms.pct, 1)}% missing at ${st.level} level; ${ms.onoff} ${LEVELS[st.level].toLowerCase()} are measured in every sample of one group and absent from another (on/off), which imputation choices affect most.</td></tr>
      <tr><td>Normalization</td><td>Decide in Process</td><td class="why">Total intensity per sample ranges ${fmt(ls.lo * 100, 0)}%–${fmt(ls.hi * 100, 0)}% of the median: ${ls.hi / ls.lo > 1.15 ? "a loading difference normalization should correct" : "small loading differences"}.</td></tr>
    </table>
    <button class="btn primary" data-act="approve">${st.approved ? "Settings approved ✓ — go to Organize" : "Approve settings and organize samples"}</button>
  </div></div>`;
  $("#ap-level").onchange = e => { st.level = e.target.value; persist(); refresh(); };
  if ($("#ap-loc")) $("#ap-loc").onchange = e => { const v = Math.min(1, Math.max(0, +e.target.value || 0.75)); st.locCut = v; setLocCut(v);
    if (st.ph) delete st.ph.locMin;   // the Phospho view starts from the new cutoff again
    if (ENGINE) fetch("api/log", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ time: new Date().toISOString(), setting: `Site localization ≥ ${v}` }) }).catch(() => { });
    persist(); refresh(); };
  $("#ap-q").onchange = e => { st.qthr = +e.target.value; $("#qthr").value = st.qthr; persist(); refresh(); };
}

/* ---------- Organize: groups (drag samples between them), colours, include, design matrix ---------- */
function renderOrganize() {
  const v = $("#view-organize"), d = st.design;
  const boxes = d.groups.map((g, gi) => {
    const members = d.samples.map((s, j) => [s, j]).filter(([s]) => s.group === g.name);
    return `<div class="gbox" data-g="${gi}"><h4><input type="color" value="${g.color}" data-gc="${gi}" title="Group colour">
      <input type="text" value="${esc(g.name)}" data-gn="${gi}" title="Rename the group">
      <label title="A pooled QC group: used for CVs, never compared"><input type="checkbox" data-gq="${gi}" ${g.spqc ? "checked" : ""}>QC</label><span class="n">${members.length}</span></h4>
      <div class="chips">${members.map(([s, j]) => `<div class="chip ${s.include ? "" : "off"}" draggable="true" data-j="${j}" style="border-left-color:${g.color}" data-tip="${esc(S[j].run)}<br>ID ${esc(S[j].id)} · spike ${S[j].spike ?? "-"}">${esc(s.label)} <small>${esc(S[j].id)}</small></div>`).join("")}</div></div>`;
  }).join("");
  const gs = d.groups.filter(g => !g.spqc).map(g => ({ g, n: d.samples.filter(s => s.group === g.name && s.include).length })).filter(x => x.n);
  let dm = `<table class="dm"><tr><th></th>${gs.map(x => `<th style="color:${x.g.color}">${esc(x.g.name)} (n=${x.n})</th>`).join("")}</tr>`;
  gs.forEach((a, i) => { dm += `<tr><th style="color:${a.g.color}">${esc(a.g.name)}</th>` + gs.map((b, k) => k <= i ? `<td style="background:#f5f5f5"></td>` :
    `<td title="${esc(b.g.name)} vs ${esc(a.g.name)}">${a.n >= 2 && b.n >= 2 ? "✔ t-test / moderated t" : a.n + b.n >= 3 ? "▲ fold change only" : "✖"}</td>`).join("") + `</tr>`; });
  dm += `</table>`;
  const rows = d.samples.map((s, j) => `<tr><td><input type="checkbox" data-inc="${j}" ${s.include ? "checked" : ""}></td><td><input type="text" value="${esc(s.label)}" data-lab="${j}" style="width:90px"></td>
    <td><select data-sg="${j}">${d.groups.map(g => `<option ${g.name === s.group ? "selected" : ""}>${esc(g.name)}</option>`).join("")}</select> <i class="swatch" style="background:${sColor(j)}"></i></td>
    <td>${esc(S[j].id)}</td><td class="num">${S[j].col + 1}</td><td class="num">${S[j].spike ?? ""}</td><td>${S[j].id_ok ? "<span class='ok'>✔</span>" : "<span class='bad'>✖</span>"}</td><td>${esc(S[j].run)}</td>
    <td class="num">${C.counts.protein[j].toLocaleString()}</td><td class="num">${C.counts.precursor[j].toLocaleString()}</td></tr>`).join("");
  // the Samples table and the design matrix can pop out into the big window (user, 2026-12-09); drawn only there while out
  const samplesTbl = `<table class="grid"><tr><th>Use</th><th>Label</th><th>Group</th><th>ID</th><th>Report column</th><th>QC spike</th><th>ID ok</th><th>Run</th><th>Proteins</th><th>Precursors</th></tr>${rows}</table>`;
  const dmHtml = `${dm}<div class="plotnote">Each cell is a possible comparison between two groups. Two or more replicates in both groups allow a statistical test; the comparisons themselves are chosen in <b>Compare</b>. QC groups (SPQC) are not compared.</div>`;
  const popS = st.pop === "org:samples", popD = st.pop === "org:dm";
  v.innerHTML = `<div class="split-v grow">
    <div class="pane"><div class="pane-title">Groups <span class="badge">drag a sample to another group</span><button class="btn" id="addg">+ New group</button>
      <button class="btn" data-act="reset-design">Reset to sample sheet</button></div><div class="org">${boxes}</div></div>
    <div class="split-h grow">
      <div class="pane grow"><div class="pane-title">Samples${popS ? "" : popBtn("org:samples")}</div><div class="pane-body">${popS ? popHere() : samplesTbl}</div></div>
      <div class="pane" style="width:420px"><div class="pane-title">Design matrix (comparisons possible)${popD ? "" : popBtn("org:dm")}</div><div class="pane-body" style="padding:6px 10px">${popD ? popHere() : dmHtml}</div></div>
    </div></div>`;
  if (popS) popBox("Samples").innerHTML = `<div style="flex:1;overflow:auto">${samplesTbl}</div>`;
  if (popD) popBox("Design matrix (comparisons possible)").innerHTML = `<div style="flex:1;overflow:auto;font-size:14px">${dmHtml}</div>`;
  const ch = () => { designChanged(); refresh(); };
  $$("[data-gc]", v).forEach(el => el.onchange = () => { d.groups[+el.dataset.gc].color = el.value; ch(); });
  $$("[data-gn]", v).forEach(el => el.onchange = () => {
    const g = d.groups[+el.dataset.gn], nn = el.value.trim(); if (!nn || d.groups.some(x => x.name === nn)) return render();
    // labels that follow the group name (<group>_<n>) follow the rename; labels typed by hand are kept
    const rx = new RegExp("^" + g.name.replace(/[.*+?^${}()|[\]\\]/g, "\\$&") + "_(\\d+)$");
    d.samples.forEach(s => { if (s.group === g.name) { s.group = nn; const mm = s.label.match(rx); if (mm) s.label = nn + "_" + mm[1]; } }); g.name = nn; ch();
  });
  $$("[data-gq]", v).forEach(el => el.onchange = () => { d.groups[+el.dataset.gq].spqc = el.checked; ch(); });
  $$("[data-inc]").forEach(el => el.onchange = () => { d.samples[+el.dataset.inc].include = el.checked; ch(); });
  $$("[data-lab]").forEach(el => el.onchange = () => { d.samples[+el.dataset.lab].label = el.value.trim() || S[+el.dataset.lab].label; ch(); });
  $$("[data-sg]").forEach(el => el.onchange = () => { d.samples[+el.dataset.sg].group = el.value; ch(); });
  $("#addg").onclick = () => { let k = 1; while (d.groups.some(g => g.name === "Group" + k)) k++; d.groups.push({ name: "Group" + k, color: PAL[d.groups.length % PAL.length], spqc: false }); ch(); };
  $$(".chip", v).forEach(c => c.ondragstart = e => e.dataTransfer.setData("text/plain", c.dataset.j));
  $$(".gbox", v).forEach(b => {
    b.ondragover = e => { e.preventDefault(); b.classList.add("over"); };
    b.ondragleave = () => b.classList.remove("over");
    b.ondrop = e => { e.preventDefault(); const j = +e.dataTransfer.getData("text/plain"); d.samples[j].group = d.groups[+b.dataset.g].name; ch(); };
  });
}

/* ---------- QC view ---------- */
const QC_TABS = [["overview", "Counts & completeness"], ["dist", "Intensity distributions"], ["corr", "Correlation"], ["cv", "CV vs intensity"],
  ["pca", "PCA"], ["missing", "Missing values"], ["spike", "Spike-ins"], ["rt", "Retention time"]];
const QC_HELP = {
  overview: "How many features were measured in each sample, and how many are measured in all of them. A sample far below the others usually had a loading or instrument problem.",
  dist: "Distribution of log2 intensities in each sample. Boxes that sit higher or lower than the others show loading differences that normalization should correct; a different shape is a warning sign.",
  corr: "Pearson correlation of log2 intensities between every pair of samples (features measured in both). Replicates of a group should correlate best with each other. Click a cell to see that pair as a scatter plot.",
  cv: "Coefficient of variation (standard deviation / mean of the linear intensities) of each feature within each group, against its mean intensity. Low-intensity features vary more; SPQC CVs measure the method's technical precision.",
  pca: "Principal component analysis of the features measured in every sample (log2, centred). Samples of a group should cluster; the scree plot shows how much of the variation each component explains.",
  missing: "Where the missing values are. Missing values that pile up at low intensity are 'missing not at random' (below detection); the on/off features (present in one group, absent in another) are the ones imputation changes most.",
  spike: "The QC spike-ins: casein is added at the design level in the sheet (1 / 2 / 1.5) and yeast ADH at a constant amount. Measured ratios that match the design show that quantification is accurate.",
  rt: "Retention time of each precursor in each sample minus its median over all samples. A shifted or wide box means that sample's chromatography drifted.",
};
function plotW(el, frac = 1, min = 320) {   // card widths: two per row (the tab body may get a scrollbar later)
  if (BIG) return BIG.w;
  const w = (el.closest(".tabbody") || el).clientWidth - 18 - 12;
  return Math.max(min, Math.floor(frac === 1 ? w : (w - 8) * frac));
}
function card(title, body, help, w) { return `<div class="card" ${w ? `style="width:${w}px"` : ""}><h4>${title}${help ? `<span class="help" data-tip="${esc(help)}">?</span>` : ""}</h4>${body}</div>`; }
/* ---------- pop-out of one card (QC tabs, Process plots; user, 2026-12-09): every card gets ⤢; the popped-out card is drawn again,
   alone, in the big window at its size (BIG: the width, and PH() the height of the plots), the page shows a placeholder ---------- */
var BIG = null;
const PH = h => BIG ? Math.max(h, BIG.h) : h;
/* zoom options for the chart helpers (user, 2026-12-09: zoom on every plot where it makes sense). SZ: one range of samples shown in
   every per-sample plot (QC, Process, the protein view); XZ: an x range per line plot or histogram. The drags: bindZooms (render). */
const SZ = n => { const z = st.sZoom && st.sZoom.n === n && st.sZoom.b < n ? st.sZoom : null; return { zk: "s", ztotal: n, zr: z ? [z.a, z.b] : null }; };
const XZ = key => ({ zk: key, xz: st.xZoom?.[key] || null });
function bindZooms() {
  $$(".czoom").forEach(z => xRangeZoom(z, (a, b) => { st.sZoom = { n: +z.dataset.total, a, b }; render(); }, () => { if (st.sZoom) { st.sZoom = null; render(); } }));
  $$(".nzoom").forEach(z => numRangeZoom(z, (a, b) => { st.xZoom = { ...(st.xZoom || {}), [z.dataset.zk]: [a, b] }; render(); },
    () => { if (st.xZoom?.[z.dataset.zk]) { delete st.xZoom[z.dataset.zk]; render(); } }));
  $$("[data-szreset]").forEach(b => b.onclick = () => { st.sZoom = null; render(); });
  $$("[data-xzreset]").forEach(b => b.onclick = () => { delete st.xZoom?.[b.dataset.xzreset]; render(); });
}
function cardPops(box, key, draw) {
  const pre = `card:${key}:`, want = typeof st.pop === "string" && st.pop.startsWith(pre) ? +st.pop.slice(pre.length) : -1;
  if (want < 0) { draw(box); $$(":scope > .card", box).forEach((c, i) => c.querySelector("h4")?.insertAdjacentHTML("beforeend", popBtn(pre + i))); return; }
  box.innerHTML = popHere();
  const pb = popBox("");
  BIG = { w: Math.max(400, pb.clientWidth - 44), h: Math.max(300, pb.clientHeight - 170) };
  try { draw(pb); } finally { BIG = null; }
  const cs = $$(":scope > .card", pb);
  if (!cs[want]) { st.pop = null; return; }
  cs.forEach((c, i) => { if (i !== want) c.style.display = "none"; });
  const h = cs[want].querySelector("h4"); $("#poptitle").textContent = h ? h.textContent.replace(/\?$/, "").trim() : "";
}
function renderQC() {
  const v = $("#view-qc");
  if (!QC_TABS.some(t => t[0] === st.tab)) st.tab = "overview";
  v.innerHTML = `<div class="pane grow"><div class="tabs">${QC_TABS.map(([k, l]) => `<div class="tab ${k === st.tab ? "active" : ""}" data-tab="${k}">${l}</div>`).join("")}</div>
    <div class="plotnote" style="padding-top:5px">${QC_HELP[st.tab]}</div><div class="tabbody"><div class="plots" id="qcbody"></div></div></div>`;
  const box = $("#qcbody");
  cardPops(box, "qc:" + st.tab, b => ({ overview: qcOverview, dist: qcDist, corr: qcCorr, cv: qcCV, pca: qcPCA, missing: qcMissing, spike: qcSpike, rt: qcRT })[st.tab](b));
}
const L = () => LEVELS[st.level];
function qcOverview(box) {
  const W = plotW(box, .5) - 6, cols = C.cols;
  const per = (Lv, title) => QC_.bars(W, PH(260), cols.map(j => ({ label: sLabel(j), color: sColor(j), segs: [{ v: C.counts[Lv][j] }], tip: `<b>${esc(sLabel(j))}</b> (${esc(sGroup(j).name)})<br>${C.counts[Lv][j].toLocaleString()} ${title}` })),
    title, { label: (s, a) => a >= 1e4 ? (a / 1000).toFixed(1) + "k" : a, yfmt: t => t >= 1e3 ? t / 1e3 + "k" : t, ...SZ(cols.length) });
  // completeness: features measured in >= k of the plotted samples
  const comp = Lv => { const M = C.mats[Lv], hist = new Array(cols.length + 1).fill(0);
    for (const i of C.rows[Lv]) { let c = 0; for (const j of cols) if (M[i * m + j] === M[i * m + j]) c++; hist[c]++; }
    const out = []; let acc = 0; for (let k = cols.length; k >= 1; k--) { acc += hist[k]; out.push([k, acc]); } return out.reverse(); };
  const cl = ["protein", "peptide", "precursor"].map((Lv, i) => ({ name: LEVELS[Lv], color: ["#257de0", "#f47230", "#00b894"][i], pts: comp(Lv).map(([k, n]) => [k, 100 * n / Math.max(1, C.rows[Lv].length)]), dots: true }));
  box.innerHTML = card(`${L()} measured per sample`, per(st.level, L().toLowerCase()), "Number measured (q-value at or below the cutoff) in each sample", W + 2) +
    (st.level === "protein" ? card("Peptides measured per sample", per("peptide", "peptides"), "Stripped sequences with at least one measured precursor", W + 2)
      : card("Protein groups measured per sample", per("protein", "protein groups"), "", W + 2)) +
    card("Completeness: % of features measured in at least k samples", QC_.lines(W, PH(260), cl, `k (of ${cols.length} samples)`, "% of features", { yr: [0, 102] }) +
      `<div class="keyrow">${cl.map(l => `<span><i style="background:${l.color}"></i>${l.name}: ${fmt(l.pts[l.pts.length - 1][1], 0)}% in all</span>`).join("")}</div>`, "Read the right end: the share of features measured in every sample", W + 2) +
    card("Precursors per sample: measured vs not", QC_.bars(W, PH(260), cols.map(j => { const a = C.counts.precursor[j], tot = C.rows.precursor.length;
      return { label: sLabel(j), color: sColor(j), segs: [{ v: a, color: sColor(j) }, { v: tot - a, color: "#ddd" }], tip: `<b>${esc(sLabel(j))}</b><br>measured ${a.toLocaleString()}<br>missing ${(tot - a).toLocaleString()} (${fmt(100 * (tot - a) / tot, 1)}%)` }; }),
      "precursors", { yfmt: t => t >= 1e3 ? t / 1e3 + "k" : t, ...SZ(cols.length) }), "Grey = precursors seen in some other sample but missing here", W + 2);
}
function qcDist(box) {
  const W = plotW(box, .5) - 6, M = C.M, R = C.R, cols = C.cols;
  const series = cols.map(j => { const c = colOf(M, j, R), b = QS.boxStats(c); return { label: sLabel(j), color: sColor(j), stats: b, vals: c,
    tip: b ? `<b>${esc(sLabel(j))}</b> (${esc(sGroup(j).name)})<br>median ${fmt(b.q2)} · IQR ${fmt(b.q1)}–${fmt(b.q3)}<br>n = ${b.n.toLocaleString()}` : "" }; });
  const all = series.flatMap(s => s.stats ? [s.stats.lo, s.stats.hi] : []), lo = Math.min(...all) - 1, hi = Math.max(...all) + 1;
  const dens = series.map(s => ({ name: s.label, color: s.color, pts: QS.density(s.vals, lo, hi), width: 1.4, tip: s.label }));
  const meds = series.map(s => s.stats?.q2), mm = QS.median(meds);
  const PM = C.mats.precursor, tot = cols.map(j => { let s = 0; for (let i = 0; i < N; i++) { const v = PM[i * m + j]; if (v === v) s += 2 ** v; } return s; }), tm = QS.median(tot);   // raw or processed, as shown
  box.innerHTML = card(`log2 intensity per sample (${L().toLowerCase()})`, QC_.boxes(W, PH(300), series, "log2 intensity", { hline: mm, ...SZ(cols.length) }), "Dashed red line: median of the sample medians", W + 2) +
    card("Density of log2 intensities", QC_.lines(W, PH(300), dens, "log2 intensity", "density", XZ("qc:dens")), "One line per sample, coloured by group", W + 2) +
    card("Total intensity per sample (% of the median sample)", QC_.bars(W, PH(260), cols.map((j, k) => ({ label: sLabel(j), color: sColor(j), segs: [{ v: 100 * tot[k] / tm }], tip: `<b>${esc(sLabel(j))}</b><br>${fmt(100 * tot[k] / tm, 1)}% of the median total` })),
      "% of median", { hline: 100, label: (s, a) => fmt(a, 0), ...SZ(cols.length) }), "Sum of all measured precursor intensities. Bars far from 100% are loading differences.", W + 2) +
    card("Median offset from the median sample (log2)", QC_.bars(W, PH(260), cols.map((j, k) => ({ label: sLabel(j), color: sColor(j), segs: [{ v: Math.abs(meds[k] - mm) }], tip: `<b>${esc(sLabel(j))}</b><br>median ${fmt(meds[k])} (${meds[k] >= mm ? "+" : ""}${fmt(meds[k] - mm)} log2, ×${fmt(2 ** (meds[k] - mm), 2)})` })),
      "|Δ median| log2", { label: (s, a) => fmt(a, 2), ...SZ(cols.length) }), "How far each sample's median is from the typical sample", W + 2);
}
function qcCorr(box) {
  const M = C.M, R = C.R, cols = C.cols, k = cols.length;
  const cc = cols.map(a => colOf(M, a, R)), r = cols.map((_, a) => cols.map((_, b) => a === b ? { r: 1, n: R.length } : QS.pearson(cc[a], cc[b])));
  let rmin = 1; r.forEach(rr => rr.forEach(x => { if (x.r < rmin) rmin = x.r; }));
  const lo = Math.max(0, Math.floor(rmin * 50) / 50);
  if (!cols.includes(st.pair[0]) || !cols.includes(st.pair[1]) || st.pair[0] === st.pair[1]) st.pair = [cols[0], cols[1]];
  const W = plotW(box, .5) - 6;
  const hm = QC_.heat(W, cols.map(sLabel), cols.map(sColor), (i, j) => r[i][j].r, x => QC_.seq((x - lo) / (1 - lo)), {
    fmt: x => x >= .9995 ? "1" : x.toFixed(3).replace(/^0/, ""), tip: (i, j, x) => `<b>${esc(sLabel(cols[i]))}</b> vs <b>${esc(sLabel(cols[j]))}</b><br>r = ${x.toFixed(4)} (n = ${r[i][j].n.toLocaleString()})<br>click to plot`,
    maxCell: BIG ? Math.floor((BIG.h - 60) / cols.length) : 46, act: (i, j) => `pair:${cols[i]}:${cols[j]}`, textColor: x => (x - lo) / (1 - lo) > .6 ? "#fff" : "#000" });
  // within vs between group correlation
  const within = [], between = [];
  for (let a = 0; a < k; a++) for (let b = a + 1; b < k; b++) (sGroup(cols[a]).name === sGroup(cols[b]).name ? within : between).push(r[a][b].r);
  box.innerHTML = card(`Pearson correlation (log2, ${L().toLowerCase()})`, hm + `<div class="plotnote">Colour scale ${lo.toFixed(2)} (white) to 1 (blue). Mean r within groups <b>${fmt(QS.mean(within), 3)}</b>, between groups <b>${fmt(QS.mean(between), 3)}</b>.</div>`, "", W + 2) +
    card(`<span>${esc(sLabel(st.pair[0]))} vs ${esc(sLabel(st.pair[1]))}</span>`, `<div id="pairplot"></div>`, "log2 intensity of every feature measured in both samples; dashed line is y = x", W + 2);
  const [a, b] = st.pair, xa = colOf(M, a, R), xb = colOf(M, b, R), pr = QS.pearson(xa, xb);
  const zk = `pair:${a}:${b}:${st.level}:${st.stage}`, Z = zoomOf(zk), xr = Z ? Z.xr : autoRange(xa), yr = Z ? Z.yr : autoRange(xb);
  const fr = QC_.scatter($("#pairplot"), W, PH(380), xa, xb, { xl: "log2 " + sLabel(a), yl: "log2 " + sLabel(b), diag: true, color: () => "#257de0", xr, yr });
  boxZoom($("#pairplot .scat"), fr, zk, xr, yr, () => {});
  $("#pairplot").insertAdjacentHTML("beforeend", `<div class="plotnote">r = <b>${pr.r.toFixed(4)}</b> over ${pr.n.toLocaleString()} ${L().toLowerCase()}${zoomNote(zk)}</div>`);
}
function cvs(gcols) {   // per-feature CV% (linear) and mean log2, for features measured in >= 2 samples of the group
  const M = C.M, R = C.R, xs = [], ys = [], ids = [];
  for (const i of R) {
    let s = 0, s2 = 0, n = 0, l = 0;
    for (const j of gcols) { const v = M[i * m + j]; if (v === v) { const lin = 2 ** v; s += lin; s2 += lin * lin; l += v; n++; } }
    if (n < 2) continue;
    const mu = s / n, sd = Math.sqrt(Math.max(0, (s2 - n * mu * mu) / (n - 1)));
    xs.push(l / n); ys.push(100 * sd / mu); ids.push(i);
  }
  return { xs: Float32Array.from(xs), ys: Float32Array.from(ys), ids };
}
function qcCV(box) {
  const gs = groupsInPlay().filter(g => g.cols.length >= 2), W = plotW(box, .5) - 6;
  if (!gs.length) { box.innerHTML = `<div class="empty">No group has two or more samples.</div>`; return; }
  const res = gs.map(g => ({ g, ...cvs(g.cols) }));
  res.forEach(r => { r.med = QS.median(r.ys); r.rm = QS.runningMedian(Array.from(r.xs), Array.from(r.ys)); r.u20 = r.ys.filter(y => y < 20).length; });
  const xr = QC_.pad(Math.min(...res.map(r => QS.quantile(QS.sortNum(r.xs), .002))), Math.max(...res.map(r => QS.quantile(QS.sortNum(r.xs), .998))), .01);
  box.innerHTML = card(`CV vs mean intensity (${L().toLowerCase()})`, `<div id="cvplot"></div><div class="keyrow">${res.map(r => `<span><i style="background:${r.g.color}"></i>${esc(r.g.name)} (running median)</span>`).join("")}</div>`, "", W + 2) +
    card("CV per group", QC_.boxes(W, PH(320), res.map(r => { const b = QS.boxStats(r.ys); return { label: r.g.name, color: r.g.color, stats: b, tip: `<b>${esc(r.g.name)}</b> (${r.g.cols.length} samples)<br>median CV ${fmt(b.q2, 1)}%<br>${r.ys.length.toLocaleString()} features` }; }), "CV %", { mb: 40, hline: 20 }) +
      `<table class="dm" style="margin:6px 10px"><tr><th>Group</th><th>Samples</th><th>Features</th><th>Median CV</th><th>CV &lt; 20%</th></tr>${res.map(r => `<tr><td class="l"><i class="swatch" style="background:${r.g.color}"></i>${esc(r.g.name)}</td><td>${r.g.cols.length}</td><td>${r.ys.length.toLocaleString()}</td><td><b>${fmt(r.med, 1)}%</b></td><td>${fmt(100 * r.u20 / r.ys.length, 0)}%</td></tr>`).join("")}</table>`,
      "Dashed red line at 20% CV", W + 2);
  const xs = new Float32Array(res.reduce((a, r) => a + r.xs.length, 0)), ys = new Float32Array(xs.length), cl = [];
  let o = 0; res.forEach(r => { xs.set(r.xs, o); ys.set(r.ys, o); for (let k = 0; k < r.xs.length; k++) cl.push(r.g.color); o += r.xs.length; });
  const ymax = Math.min(200, QS.quantile(QS.sortNum(ys), .99) * 1.1), zk = `cv:${st.level}:${st.stage}`, Z = zoomOf(zk), zx = Z ? Z.xr : xr, zy = Z ? Z.yr : [0, ymax];
  const fr = QC_.scatter($("#cvplot"), W, PH(340), xs, ys, { xl: "mean log2 intensity", yl: "CV %", xr: zx, yr: zy, color: i => cl[i], alpha: Z ? .7 : Math.max(.05, Math.min(.5, 2000 / xs.length)), r: Z ? 2.2 : undefined,
    lines: res.flatMap(r => [{ pts: r.rm.map(p => [p[0], p[1]]), color: "#000", width: 4 }, { pts: r.rm.map(p => [p[0], p[1]]), color: r.g.color, width: 2.2 }]) });
  boxZoom($("#cvplot .scat"), fr, zk, zx, zy, () => {});
  $("#cvplot").insertAdjacentHTML("beforeend", `<div class="plotnote">${Z ? `Zoomed <button class="btn" data-unzoom style="padding:0 6px">Reset zoom</button>` : "Drag to zoom; double-click to zoom out."}</div>`);
}
function qcPCA(box) {
  const W = plotW(box, .5) - 6, cols = C.cols, pc = QS.pca(C.M, m, cols);
  if (!pc) { box.innerHTML = `<div class="empty">PCA needs at least 3 samples and 3 features measured in all of them.</div>`; return; }
  const nPC = pc.scores[0].length, cx = Math.min(st.pcx, nPC - 1), cy = Math.min(st.pcy, nPC - 1);
  const xs = pc.scores.map(s => s[cx]), ys = pc.scores.map(s => s[cy]);
  const zk = `pca:${cx}:${cy}:${st.level}:${st.stage}`, PZ = zoomOf(zk);
  const [x0, x1] = PZ ? PZ.xr : QC_.pad(Math.min(...xs), Math.max(...xs), .15), [y0, y1] = PZ ? PZ.yr : QC_.pad(Math.min(...ys), Math.max(...ys), .15);
  const mrg = { l: 56, r: 12, t: 10, b: 38 }, fr = QC_.frame(W, PH(380), mrg, x0, x1, y0, y1, `PC${cx + 1} (${fmt(pc.var[cx] * 100, 1)}%)`, `PC${cy + 1} (${fmt(pc.var[cy] * 100, 1)}%)`);
  let b = fr.g + `<defs><clipPath id="pcaclip"><rect x="${mrg.l}" y="${mrg.t}" width="${W - mrg.l - mrg.r}" height="${PH(380) - mrg.t - mrg.b}"/></clipPath></defs><g clip-path="url(#pcaclip)">`;
  groupsInPlay().forEach(g => {   // group hulls (lines between members) for readability
    const pts = g.cols.map(j => cols.indexOf(j)).filter(k => k >= 0).map(k => [fr.X(xs[k]), fr.Y(ys[k])]);
    if (pts.length >= 3) { const c = [pts.reduce((a, p) => a + p[0], 0) / pts.length, pts.reduce((a, p) => a + p[1], 0) / pts.length]; pts.sort((p, q) => Math.atan2(p[1] - c[1], p[0] - c[0]) - Math.atan2(q[1] - c[1], q[0] - c[0]));
      b += `<path d="M${pts.map(p => p.join(",")).join("L")}Z" fill="${g.color}" fill-opacity=".12" stroke="${g.color}" stroke-dasharray="3 2"/>`; }
  });
  cols.forEach((j, k) => b += `<circle cx="${fr.X(xs[k])}" cy="${fr.Y(ys[k])}" r="7" fill="${sColor(j)}" stroke="#000" data-tip="<b>${esc(sLabel(j))}</b> (${esc(sGroup(j).name)})<br>PC${cx + 1} ${fmt(xs[k], 1)}, PC${cy + 1} ${fmt(ys[k], 1)}"/><text x="${fr.X(xs[k]) + 9}" y="${fr.Y(ys[k]) + 4}" class="lab">${esc(sLabel(j))}</text>`);
  b += `</g>`;
  const opt = c => Array.from({ length: nPC }, (_, i) => `<option value="${i}" ${i === c ? "selected" : ""}>PC${i + 1}</option>`).join("");
  const scree = QC_.bars(W, PH(220), pc.var.slice(0, Math.min(cols.length, 8)).map((v, i) => ({ label: "PC" + (i + 1), color: i === cx || i === cy ? "#3d85c6" : "#9fc5e8", segs: [{ v: v * 100 }], tip: `PC${i + 1}: ${fmt(v * 100, 1)}% of the variance` })), "% variance", { mb: 40, label: (s, a) => fmt(a, 1) });
  const load = pc.loadings(cx, 15);
  box.innerHTML = card(`Scores <select id="pcx">${opt(cx)}</select> vs <select id="pcy">${opt(cy)}</select>`, `<div id="pcabox" style="position:relative;width:${W}px;cursor:crosshair">${QC_.svg(W, PH(380), b).replace("<svg ", `<svg style="width:${W}px" `)}</div>` + `<div class="plotnote">${pc.nfeat.toLocaleString()} ${L().toLowerCase()} measured in all ${cols.length} samples (log2, centred per feature; not scaled)${zoomNote(zk)}</div>`, "", W + 2) +
    card("Scree: variance explained", scree, "", W + 2) +
    card(`Top loadings on PC${cx + 1}`, `<div class="pane-body" style="max-height:300px"><table class="grid"><tr><th>${L().replace(/s$/, "")}</th><th>Loading</th><th>Mean log2</th></tr>${load.map(([i, l]) => `<tr data-tip="${esc(featTip(st.level, i))}"><td>${esc(featName(st.level, i))}</td><td class="num">${fmt(l, 2)}</td><td class="num">${fmt(QS.mean(cols.map(j => C.M[i * m + j])), 1)}</td></tr>`).join("")}</table></div>`, "The features that move the samples most along this component", W + 2);
  boxZoom($("#pcabox"), fr, zk, [x0, x1], [y0, y1], () => {});
  $("#pcx").onchange = e => { st.pcx = +e.target.value; render(); };
  $("#pcy").onchange = e => { st.pcy = +e.target.value; render(); };
}
function qcMissing(box) {
  const W = plotW(box, .5) - 6, M = C.M, R = C.R, cols = C.cols, k = cols.length;
  const nmiss = new Array(k + 1).fill(0), means = [], mc = [];
  for (const i of R) { let c = 0, s = 0, n = 0; for (const j of cols) { const v = M[i * m + j]; if (v === v) { s += v; n++; } else c++; } nmiss[c]++; if (n) { means.push(s / n); mc.push(c); } }
  // % of missing values by intensity bin
  const lo = QS.quantile(QS.sortNum(means), .005), hi = QS.quantile(QS.sortNum(means), .995), nb = 24, bm = new Array(nb).fill(0), bt = new Array(nb).fill(0);
  means.forEach((x, t) => { const bI = Math.min(nb - 1, Math.max(0, Math.floor((x - lo) / (hi - lo) * nb))); bm[bI] += mc[t]; bt[bI] += k; });
  const missLine = [{ name: "% missing", color: "#c0504d", pts: bm.map((v, i) => [lo + (i + .5) * (hi - lo) / nb, 100 * v / Math.max(1, bt[i])]), dots: true }];
  // histogram: complete vs with missing
  const dC = QS.density(means.filter((_, t) => mc[t] === 0), lo - 1, hi + 1), dM = QS.density(means.filter((_, t) => mc[t] > 0), lo - 1, hi + 1);
  const nC = mc.filter(c => c === 0).length, nM = mc.length - nC;
  // on/off per group pair
  const gs = groupsInPlay().filter(g => !g.spqc);
  let pairs = "";
  for (let a = 0; a < gs.length; a++) for (let b = a + 1; b < gs.length; b++) {
    let ab = 0, ba = 0;
    for (const i of R) {
      const fa = gs[a].cols.every(j => M[i * m + j] === M[i * m + j]), na = gs[a].cols.every(j => M[i * m + j] !== M[i * m + j]);
      const fb = gs[b].cols.every(j => M[i * m + j] === M[i * m + j]), nb2 = gs[b].cols.every(j => M[i * m + j] !== M[i * m + j]);
      if (fa && nb2) ab++; if (fb && na) ba++;
    }
    pairs += `<tr><td class="l">${esc(gs[a].name)} vs ${esc(gs[b].name)}</td><td>${ab}</td><td>${ba}</td></tr>`;
  }
  // missingness pattern image: features sorted by mean intensity (rows), samples (columns)
  box.innerHTML = card("% missing by intensity", QC_.lines(W, PH(280), missLine, "mean log2 intensity (where measured)", "% of values missing", { ...XZ("qc:missint"), yr: [0, Math.max(5, ...missLine[0].pts.map(p => p[1])) * 1.1] }), "If the line falls from left to right, values are missing because they are near the detection limit (MNAR): left-censored imputation fits.", W + 2) +
    card("Intensity of complete vs incomplete features", QC_.lines(W, PH(280), [{ name: `measured in all (${nC.toLocaleString()})`, color: "#257de0", pts: dC }, { name: `some missing (${nM.toLocaleString()})`, color: "#c0504d", pts: dM }], "mean log2 intensity", "density", XZ("qc:missdens")) +
      `<div class="keyrow"><span><i style="background:#257de0"></i>measured in all ${k}: ${nC.toLocaleString()}</span><span><i style="background:#c0504d"></i>with missing values: ${nM.toLocaleString()}</span></div>`, "", W + 2) +
    card("Features by number of missing samples", QC_.bars(W, PH(240), nmiss.map((v, c) => ({ label: c + " missing", color: c ? "#c0504d" : "#257de0", segs: [{ v }], tip: `${v.toLocaleString()} ${L().toLowerCase()} missing in ${c} of ${k} samples` })), L().toLowerCase(), { mb: 60, label: (s, a) => a >= 1e4 ? (a / 1000).toFixed(1) + "k" : a, yfmt: t => t >= 1e3 ? t / 1e3 + "k" : t }), "", W + 2) +
    card("On/off features between groups", `<table class="dm" style="margin:8px 10px"><tr><th>Groups</th><th>in all of 1st, none of 2nd</th><th>in all of 2nd, none of 1st</th></tr>${pairs || "<tr><td colspan=3>needs two groups</td></tr>"}</table>` +
      `<div class="plotnote">These ${L().toLowerCase()} have no value at all in one group, so their fold change depends entirely on how missing values are imputed. They are often the most interesting and the least certain results.</div>`, "", W + 2);
}
function qcSpike(box) {
  const W = plotW(box, .5) - 6, M = C.mats.protein, cols = C.cols;
  const sp = P.map((p, i) => [p, i]).filter(([p]) => p.flag === "spike" || p.flag === "constant");
  if (!sp.length) { box.innerHTML = `<div class="empty">No casein or ADH spike-in proteins were found in this report.</div>`; return; }
  const lvls = [...new Set(cols.map(j => S[j].spike).filter(x => x != null))].sort((a, b) => a - b);
  let out = "", rows = "";
  sp.forEach(([p, i]) => {
    const vals = cols.map(j => M[i * m + j]);
    const series = cols.map((j, k) => ({ label: sLabel(j), color: sColor(j), segs: [{ v: vals[k] === vals[k] ? 2 ** vals[k] : 0 }], tip: `<b>${esc(sLabel(j))}</b><br>spike level ${S[j].spike ?? "-"}<br>intensity ${vals[k] === vals[k] ? fmt(2 ** vals[k], 0) : "missing"}` }));
    const byL = lvls.map(lv => QS.mean(cols.filter(j => S[j].spike === lv).map(j => M[i * m + j] === M[i * m + j] ? 2 ** M[i * m + j] : NaN)));
    const ref = byL[0], meas = byL.map(x => x / ref);
    const lin = cols.map(j => M[i * m + j] === M[i * m + j] ? 2 ** M[i * m + j] : NaN), cv = 100 * QS.sd(lin) / QS.mean(lin);
    const kind = p.flag === "spike" ? "casein (by level)" : "ADH (constant)";
    out += card(`${esc(p.n || p.acc)} <span class="badge">${kind}</span>`, QC_.bars(W, PH(230), series, "intensity", { ...SZ(cols.length), mb: 60, yfmt: t => t >= 1e6 ? t / 1e6 + "M" : t >= 1e3 ? t / 1e3 + "k" : t }) +
      `<div class="plotnote">${p.flag === "spike" ? lvls.map((lv, k) => `level ${lv}: measured <b>${fmt(meas[k], 2)}×</b> (expected ${fmt(lv / lvls[0], 2)}×)`).join(" · ") : `CV across samples <b>${fmt(cv, 1)}%</b> (expected constant)`}</div>`, esc(p.desc), W + 2);
    const okS = p.flag === "spike" ? lvls.every((lv, k) => Math.abs(Math.log2(meas[k] / (lv / lvls[0]))) < Math.log2(1.5)) : cv < 20;
    // per-sample outliers: more than 2x away from the median of its spike level
    const odd = p.flag === "spike" ? cols.filter((j, k) => { const md = QS.median(cols.map((x, t) => S[x].spike === S[j].spike ? lin[t] : NaN));
      return lin[k] === lin[k] && Math.abs(Math.log2(lin[k] / md)) > 1; }).map(sLabel) : [];
    rows += `<tr><td class="l">${esc(p.n)}</td><td>${kind}</td>${p.flag === "spike" ? lvls.map((lv, k) => `<td>${fmt(meas[k], 2)} / ${fmt(lv / lvls[0], 2)}</td>`).join("") : lvls.map(() => "<td>-</td>").join("")}<td>${fmt(cv, 1)}%</td>
      <td class="l">${okS ? "<span class='ok'>✔ matches the design</span>" : "<span class='bad'>✖ does not match</span>"}${odd.length ? ` · far from its level: <b>${odd.map(esc).join(", ")}</b>` : ""}</td></tr>`;
  });
  box.innerHTML = card("Spike-in summary (raw protein sums, before normalization)", `<table class="dm" style="margin:8px 10px"><tr><th>Protein</th><th>Kind</th>${lvls.map(lv => `<th>level ${lv}: measured / expected</th>`).join("")}<th>CV all samples</th><th>Check</th></tr>${rows}</table>`, "Ratios are relative to the lowest spike level", plotW(box, 1) - 4) + out;
}
function qcRT(box) {
  const W = plotW(box, .5) - 6, cols = C.cols, dev = cols.map(() => []);
  const step = Math.max(1, Math.floor(N / 30000));
  for (let i = 0; i < N; i += step) {
    const r = []; for (const j of cols) { const t = RT16[i * m + j]; if (t && C.valid[i * m + j]) r.push(t / 100); else r.push(NaN); }
    const md = QS.median(r); if (md !== md) continue;
    cols.forEach((j, k) => { if (r[k] === r[k]) dev[k].push([md, r[k] - md]); });
  }
  const series = cols.map((j, k) => { const b = QS.boxStats(dev[k].map(p => p[1])); return { label: sLabel(j), color: sColor(j), stats: b, tip: b ? `<b>${esc(sLabel(j))}</b><br>median shift ${fmt(b.q2 * 60, 1)} s<br>IQR ${fmt((b.q3 - b.q1) * 60, 1)} s` : "" }; });
  const ls = cols.map((j, k) => ({ name: sLabel(j), color: sColor(j), pts: QS.runningMedian(dev[k].map(p => p[0]), dev[k].map(p => p[1] * 60), 30).map(p => [p[0], p[1]]) }));
  box.innerHTML = card("Retention-time deviation from the median (minutes)", QC_.boxes(W, PH(300), series, "Δ RT (min)", { hline: 0, ...SZ(cols.length) }), "Apex RT of each precursor minus its median apex RT over the samples", W + 2) +
    card("Deviation along the gradient (running median, seconds)", QC_.lines(W, PH(300), ls, "median RT (min)", "Δ RT (s)", XZ("qc:rt")), "One line per sample: drift that changes along the run shows up as a slope", W + 2);
}

/* ---------- not built yet: Process, Compare, Publish ---------- */
function soon(id, title, html) { $("#" + id).innerHTML = `<div class="pane grow"><div class="soonbox"><h2>${title}</h2>${html}</div></div>`; }
/* ---------- Process: the chain (filter, normalize, impute, roll up, statistics), computed in a worker ---------- */
const NORM_RX = { exclude: /trypsin, org=(sus scrofa|bos taurus)|keratin, type [^,]*, org=homo sapiens|(alpha-s1|alpha-s2|beta)-casein, org=bos taurus/i,
  old: /trypsin|keratin|casein/i };
/* ---------- precursors used for the normalization factors: leave-out rules and use-only rules (DPDP norm_exclude / norm_include) ---------- */
const NORM_FIELDS = { accession: "Accession", gene: "Gene", name: "Protein name", description: "Description (…, org=…)", sequence: "Peptide sequence", modification: "Modification (in the modified sequence)", contam: "On the contaminant list" };
// peptide-centric enrichment runs (user, 2026-12-09): the factors come only from the precursors that carry the enriched modification
const PTM_KINDS = [{ name: "phosphorylation", rx: /\[Phospho/i, pattern: "Phospho" }, { name: "ubiquitination (GlyGly)", rx: /\[(GlyGly|GG|Ubiquit)/i, pattern: "GlyGly|Ubiquit" },
  { name: "acetylation (K)", rx: /\[Acetyl \(K\)/i, pattern: "Acetyl \\(K\\)" }];
let PTMRUN;   // the enriched modification, if at least 30% of the precursors carry it
function ptmRun() {
  if (PTMRUN !== undefined) return PTMRUN; PTMRUN = null;
  if (PHOS) { let c = 0; for (let i = 0; i < N; i++) if (P[PR.p[i]].phos) c++; return (PTMRUN = { ...PTM_KINDS[0], n: c }); }   // localization columns: always a phospho run (user, 2026-12-10: normalize on the phospho precursors by default)
  for (const k of PTM_KINDS) { let c = 0; for (let i = 0; i < N; i++) if (PR.mod[i] && k.rx.test(PR.mod[i])) c++;
    if (c >= 0.3 * N) { PTMRUN = { ...k, n: c }; break; } }
  return PTMRUN;
}
// "added material" = what the analyst means by a word like casein: proteins put into the samples (contaminant list, spike-ins),
// not the sample's own proteins that share the word (casein kinases, trypsin inhibitors, the sample species' keratins)
const addedWhy = pi => CONTAM.has(pi) ? "on the contaminant list" : P[pi].flag === "spike" ? "spike-in (varies by design)" : P[pi].flag === "constant" ? "constant spike-in" : "";
const NORM_PRESETS = [
  { label: "Added material: digestion trypsin, human keratins, bovine caseins", rule: "exclude", field: "description", pattern: NORM_RX.exclude.source },
  { label: "Proteins on the contaminant list", rule: "exclude", field: "contam", pattern: "" },
  { label: "Yeast ADH spike only (P00330)", rule: "include", field: "accession", pattern: "P00330" },
  { label: "Endogenous carboxylases only (PC, PCCA, PCCB, MCCC1/2, ACACA/B; biotinylated, e.g. for BioID)", rule: "include", field: "gene", pattern: "^(pc|pcca|pccb|mccc1|mccc2|acaca|acacb)$" }];
const normRules = n => { const ok = e => e.field === "contam" || !!e.pattern; return { exclude: (n.exclude || []).filter(ok), include: (n.include || []).filter(ok) }; };
const badPattern = e => { if (e.field === "contam" || !e.pattern) return ""; try { new RegExp(e.pattern, "i"); return ""; } catch (x) { return x.message; } };
function normKey(n) {   // one key per rule set (and contaminant list, if a rule uses it): the name of its precursor mask in the chain input
  const R = normRules(n); if (!R.exclude.length && !R.include.length) return "all";
  let t = JSON.stringify(R); if ([...R.exclude, ...R.include].some(e => e.field === "contam")) t += [...CONTAM].join(",");
  let h = 2166136261; for (const ch of t) h = Math.imul(h ^ ch.charCodeAt(0), 16777619) >>> 0; return "r" + h.toString(36);
}
function stampNorm(Pp) {   // settings saved before 2026-12-09 had a named subset; now rules, plus the key the chain looks up
  if (!Pp?.norm) return Pp; const n = Pp.norm;
  if (!Array.isArray(n.exclude)) { const o = n.subset; n.exclude = []; n.include = [];
    if (o === "exclude") n.exclude.push({ field: "description", pattern: NORM_RX.exclude.source });
    if (o === "old") n.exclude.push({ field: "description", pattern: "trypsin|keratin|casein" });
    if (o === "adh") n.include.push({ field: "accession", pattern: "P00330" }); }
  if (!Array.isArray(n.include)) n.include = [];
  delete n.tmmFrom;   // TMM is part of Normalize now (user, 2026-12-09), always from measured values
  if (Pp.stats && !Array.isArray(Pp.stats.comps)) Pp.stats.comps = Pp.stats.num && Pp.stats.den ? [{ num: [Pp.stats.num], den: [Pp.stats.den] }] : [];   // Compare's comparisons
  n.subset = normKey(n); return Pp;
}
const MASKS = new Map();
function normMask(n) {   // 1 = this precursor is used for the factors (before filtering); null = all
  const key = normKey(n); if (key === "all") return null; if (MASKS.has(key)) return MASKS.get(key);
  const R = normRules(n), protTxt = { accession: q => q.g, gene: q => q.gene, name: q => q.n, description: q => `${q.desc}, org=${q.org}` };
  const test = e => { if (badPattern(e)) return null;
    if (e.field === "contam") return (i, pi) => CONTAM.has(pi);
    const rx = new RegExp(e.pattern, "i");
    if (e.field === "sequence") { const hit = PR.seqs.map(q => rx.test(q)); return i => hit[PR.s[i]]; }
    if (e.field === "modification") return i => !!PR.mod[i] && rx.test(PR.mod[i]);
    const hit = P.map(q => rx.test(protTxt[e.field](q) || "")); return (i, pi) => hit[pi]; };
  const ex = R.exclude.map(test).filter(Boolean), inc = R.include.map(test).filter(Boolean), M = new Uint8Array(N);
  for (let i = 0; i < N; i++) { const pi = PR.p[i]; M[i] = (!inc.length || inc.some(t => t(i, pi))) && !ex.some(t => t(i, pi)) ? 1 : 0; }
  MASKS.set(key, M); if (MASKS.size > 8) MASKS.delete(MASKS.keys().next().value); return M;
}
function normSummary(n) {
  const R = normRules(n), M = normMask(n); if (!M) return "all precursors";
  let k = 0; for (let i = 0; i < N; i++) k += M[i];
  const d = e => e.field === "contam" ? "contaminant list" : e.label ? e.label : `${NORM_FIELDS[e.field].split(" (")[0].toLowerCase()} ~ ${e.pattern}`;
  return `${k.toLocaleString()} of ${N.toLocaleString()} precursors` + (R.include.length ? `; only ${R.include.map(d).map(esc).join(" or ")}` : "") + (R.exclude.length ? `; leaving out ${R.exclude.map(d).map(esc).join(" or ")}` : "");
}
const NORMS = { sltmm: "SL + TMM", sl: "SL (total intensity)", tmm: "TMM", median: "Median", medianratio: "Median ratio", loess: "Loess (intensity)",
  rt: "Retention time", rt_loess: "RT + loess", rlr: "Robust linear regression", quantile: "Quantile", vsn: "VSN (variance stabilizing)", none: "None" };
const IMPS = { limpa: "limpa: no imputation; missing values handled by the detection model (DPC-Quant)", perseus: "Perseus (down-shifted normal)", duke: "Duke + bottom-X", bottomx: "Bottom-X only", minprob: "MinProb", qrilc: "QRILC", none: "None: leave missing values empty" };
const ROLLS = { limpa: "DPC-Quant (limpa)", sum: "Sum of precursors", maxlfq: "MaxLFQ", topn: "Top-N mean", medpolish: "Median polish" };
const TESTS = { dpcde: "dpcDE: limma + precision weights (limpa)", moderated: "Moderated t (limma)", welch: "Welch t-test" };
// phosphopeptide analysis (user, 2026-12-10): no protein rollup; precursors are summed to peptides, so no limpa chain (DPC-Quant is a protein model)
const IMP_OPTS = PHOS ? Object.fromEntries(Object.entries(IMPS).filter(([k]) => k !== "limpa")) : IMPS;
const ROLL_OPTS = PHOS ? { sum: ROLLS.sum } : ROLLS;
const TEST_OPTS = p => p.rollup.method === "limpa" ? TESTS : { moderated: TESTS.moderated, welch: TESTS.welch };
const R_ONLY = { "norm.method": ["vsn"], "impute.method": ["limpa"], "rollup.method": ["limpa"], "stats.test": ["dpcde"] };
const ENGINE_NAME = ENGINE ? `R ${ENGINE.r} engine (limma ${ENGINE.packages.limma}, limpa ${ENGINE.packages.limpa})` : "in the browser (offline: no vsn, no limpa)";
/* limpa is one chain: no imputation, DPC-Quant rollup, dpcDE test. Choosing it in one step sets the others; leaving it resets them. */
function coupleLimpa(P, step) {
  const on = step === "impute" ? P.impute.method === "limpa" : step === "rollup" ? P.rollup.method === "limpa" : null;
  if (on === true) { P.impute.method = "limpa"; P.rollup.method = "limpa"; P.stats.test = "dpcde"; }
  else if (on === false) { if (step === "impute" && P.rollup.method === "limpa") P.rollup.method = "sum"; if (step === "rollup" && P.impute.method === "limpa") P.impute.method = "perseus"; if (P.stats.test === "dpcde") P.stats.test = "moderated"; }
  if (PHOS) { if (P.impute.method === "limpa") P.impute.method = "perseus"; P.rollup.method = "sum"; }
  if (P.stats.test === "dpcde" && P.rollup.method !== "limpa") P.stats.test = "moderated";
  return P;
}
// every filter off (user, 2026-12-09: filters start off; each analyst can save their own defaults)
function filterOff() {
  return { noise: "none", noiseMode: "dynamic", noiseValue: 1, minOn: false, minAll: 2, groupOn: false, groupPct: 50, misaligned: false, misCut: 50, misSD: 0.5,
           cv: false, cvGroup: (st.design.groups.find(g => g.spqc) || {}).name || "", cvMax: 50, quality: false, qualMin: 300, qualIntensity: 500, qualSD: 50,
           spqcRatio: false, spqcAcc: 50, spqcIntensity: 500, dropContam: false };
}
// no shared defaults (user, 2026-12-09): a new analyst starts from these values, with every filter off and every precursor used for the
// normalization factors; each analyst saves their own defaults (My defaults), which then replace them
function startProc() {
  const gs = st.design.groups.filter(g => !g.spqc && st.design.samples.some(s => s.group === g.name && s.include));
  const ptm = ptmRun();
  return { filter: filterOff(), norm: { method: "sltmm", exclude: [], include: ptm ? [{ field: "modification", pattern: ptm.pattern, label: `${ptm.name} precursors` }] : [] },
    impute: { method: ENGINE && !PHOS ? "limpa" : "perseus", missCut: 50, bottomX: 2, shift: 1.8, width: 0.3 },
    rollup: { method: ENGINE && !PHOS ? "limpa" : "sum", topn: 3, maxlfqScale: false },
    stats: { num: gs[1]?.name || "", den: gs[0]?.name || "", test: PHOS ? "moderated" : ENGINE ? "dpcde" : "welch", fc: 1.5, p: 0.05, adj: false, mf: 0.6 } };
}
const myDefaults = () => UDEF?.proc || (UDEF?.filter ? { filter: UDEF.filter } : null);   // (before 2026-12-09 only the filters were saved)
function defaultProc() {
  const P0 = startProc(), U = myDefaults() || {};
  for (const s of ["filter", "norm", "impute", "rollup", "stats"]) if (U[s]) Object.assign(P0[s], JSON.parse(JSON.stringify(U[s])));
  const gs = P0.stats; if (U.stats) { const g = startProc().stats; gs.num = g.num; gs.den = g.den; }   // the comparison belongs to the experiment
  if (!st.design.groups.some(g => g.name === P0.filter.cvGroup)) P0.filter.cvGroup = filterOff().cvGroup;
  return stampNorm(coupleLimpa(P0, "impute"));
}
st.proc = stampNorm(coupleLimpa(st.proc || defaultProc())); if (st.pdraft) coupleLimpa(stampNorm(st.pdraft)); st.procStep = st.procStep || "filter";
if (SAVED?.meta?.params) stampNorm(SAVED.meta.params);
const PROC = { w: null, bench: null, id: 0, latest: 0, version: 0, res: null, pin: null, busy: false, benchRes: {}, benchBusy: null };
const sameAsSaved = () => SAVED && JSON.stringify(st.proc) === JSON.stringify(SAVED.meta.params);
/* Offline with saved R results (user, 2026-12-11): the processing (filter to roll up) stays the saved R result and is read-only; the
   statistics and comparisons stay live and are recomputed in the browser from the saved protein table (dpcDE: limpa.js). */
const UPSTREAM = ["filter", "norm", "impute", "rollup"];
const upstreamAsSaved = (P = st.proc) => !!SAVED && UPSTREAM.every(k => JSON.stringify(P[k]) === JSON.stringify(SAVED.meta.params[k]));
PROC.readOnly = !ENGINE && !!SAVED && upstreamAsSaved();
function savedResult(params = st.proc) {
  const base = SAVED.res, P = JSON.parse(JSON.stringify(params)), r = { ...base, params: P, saved: true };
  if (JSON.stringify(P.stats) !== JSON.stringify(SAVED.meta.params.stats)) {   // other comparisons, test or cutoffs: recompute the statistics here
    const t0 = performance.now(), ng = INPUT.groups.filter(g => !g.spqc), tst = INPUT.test || null;
    r.stats = QP.stats(P.stats, base.prot, base.meas, INPUT.m, ng, undefined, tst);
    r.comps = (P.stats.comps || []).map(cp => QP.stats(P.stats, base.prot, base.meas, INPUT.m, ng, cp, tst));
    r.t = { ...base.t, stats: performance.now() - t0 }; r.liveStats = true;
  }
  r.metrics = metricsOf(r); return r;
}
function dropROnly() { for (const P of [st.proc, st.pdraft].filter(Boolean)) { for (const [path, ms] of Object.entries(R_ONLY)) { const [a, b] = path.split("."); if (ms.includes(P[a][b])) P[a][b] = defaultProc()[a][b]; } coupleLimpa(P, "impute"); } }
if (!ENGINE && !PROC.readOnly) dropROnly();
let RTMED = null;
function rtMedian() {
  if (RTMED) return RTMED; RTMED = new Float64Array(N);
  for (let i = 0; i < N; i++) { const r = []; for (let j = 0; j < m; j++) { const t = RT16[i * m + j]; if (t) r.push(t / 100); } RTMED[i] = r.length ? QS.median(r) : NaN; }
  return RTMED;
}
function procInput() {
  const cols = C.inc, k = cols.length, Qv = new Float32Array(N * k);
  for (let i = 0; i < N; i++) for (let a = 0; a < k; a++) { const x = i * m + cols[a]; Qv[i * k + a] = C.valid[x] ? Q[x] : NaN; }
  const groups = st.design.groups.map(g => ({ name: g.name, spqc: !!g.spqc, cols: cols.map((j, a) => st.design.samples[j].group === g.name ? a : -1).filter(a => a >= 0) })).filter(g => g.cols.length);
  const normSubsets = {};   // one precursor mask per rule set in use (current settings, the pinned version)
  for (const Pp of [st.proc, PROC.pin?.params].filter(Boolean)) { stampNorm(Pp); const M = normMask(Pp.norm); if (M) normSubsets[Pp.norm.subset] = M; }
  let h = 2166136261; for (const ch of KEY + PROC.sig + Object.keys(normSubsets).sort().join()) h = Math.imul(h ^ ch.charCodeAt(0), 16777619) >>> 0;   // same data and design = same id, so a reload reuses the engine's cache
  return { Q: Qv, n: N, m: k, groups, prot: Int32Array.from(PR.p), nProt: P.length, rt: rtMedian(), normSubsets, contam: Uint8Array.from(PR.p, pi => CONTAM.has(pi) ? 1 : 0), test: PHOS ? Uint8Array.from(P, q => q.phos ? 1 : 0) : null, version: ++PROC.version, cols, id: `${h.toString(36)}-${N}x${k}` };
}
function newWorker(onmsg) {
  try { const w = new Worker(URL.createObjectURL(new Blob([$("#qn-worker").textContent], { type: "text/javascript" }))); w.onmessage = onmsg; return w; }
  catch (e) { return null; }
}
let INPUT = null;
function procInit() {   // (re)send the input: on load, and when samples, groups or the q cutoff change
  INPUT = procInput();
  if (PROC.readOnly) {
    if (PROC.sig === SAVED.meta.state.sig) { PROC.res = savedResult(); PROC.busy = false; return; }
    PROC.readOnly = false; dropROnly();   // samples or groups changed since the save: the saved result no longer applies
  }
  const send = w => w && w.postMessage({ type: "init", input: INPUT });
  if (!PROC.w) PROC.w = ENGINE ? QW.serverWorker(onResult) : newWorker(onResult); if (!PROC.bench) PROC.bench = ENGINE ? QW.serverWorker(onBench) : newWorker(onBench);
  send(PROC.w); send(PROC.bench); PROC.benchRes = {};
  const gn = INPUT.groups.filter(g => !g.spqc).map(g => g.name);   // keep the comparison valid (in the applied settings and the draft)
  for (const P of [st.proc, st.pdraft].filter(Boolean)) {
    if (!gn.includes(P.stats.num) || !gn.includes(P.stats.den) || P.stats.num === P.stats.den) { P.stats.num = gn[1] || ""; P.stats.den = gn[0] || ""; }
    if (!INPUT.groups.some(g => g.name === P.filter.cvGroup)) P.filter.cvGroup = (INPUT.groups.find(g => g.spqc) || {}).name || "";
    P.stats.comps = (P.stats.comps || []).map(c => ({ num: [].concat(c.num).filter(g => gn.includes(g)), den: [].concat(c.den).filter(g => gn.includes(g)) })); }
  procRun(); if (PROC.pin) procRun(PROC.pin.params, "A");
}
let runTimer = null;
function procRun(params = st.proc, tag = "cur") {
  if (PROC.readOnly) {   // saved R processing: only the statistics are recomputed (in the browser)
    if (!upstreamAsSaved(params)) return;
    const id = ++PROC.id; if (tag === "cur") { PROC.latest = id; PROC.busy = true; procStatus(); }
    setTimeout(() => { try { onResult({ data: { type: "result", id, tag, res: savedResult(params) } }); } catch (e) { onResult({ data: { type: "error", message: String(e.stack || e) } }); } }, 0);
    return;
  }
  stampNorm(params); if (INPUT && params.norm.subset !== "all" && !INPUT.normSubsets[params.norm.subset]) { procInit(); if (params === st.proc || tag === "A") return; }   // a new rule set: send its mask
  const id = ++PROC.id; if (tag === "cur") PROC.latest = id;
  const msg = { type: "run", id, tag, params: JSON.parse(JSON.stringify(params)) };
  if (PROC.w) { if (tag === "cur") { clearTimeout(runTimer); PROC.busy = true; procStatus(); runTimer = setTimeout(() => PROC.w.postMessage(msg), 80); } else PROC.w.postMessage(msg); }
  else setTimeout(() => onResult({ data: { type: "result", id, tag, res: QP.run(INPUT, msg.params) } }), 0);   // no worker (old browser): same code on the page
}
function onResult(e) {
  const d = e.data;
  if (d.type === "error") { PROC.busy = false; $("#statusbar").textContent = "Processing error: " + d.message.split("\n")[0]; console.error(d.message); return; }
  const r = d.res; r.metrics = metricsOf(r); r.params = JSON.parse(JSON.stringify(d.tag === "A" ? (PROC.pin?.params || st.proc) : st.proc));
  if (d.tag === "A") { if (PROC.pin) PROC.pin.res = r; }
  else { if (d.id !== PROC.latest) return; PROC.res = r; PROC.busy = false; logRun(r); }
  if (st.stage === "proc" && d.tag !== "A") recalc();
  if (st.view === "process" || st.view === "compare" || st.view === "pathway" || st.view === "phospho" || st.view === "publish" || (st.view === "qc" && st.stage === "proc")) render(); else dashboard();
}
/* ---------- checks on every applied run (user, 2026-12-09: "the code does the heavy lifting, Claude monitors"): shown under the
   effect strip and, with the engine, appended to <file>.log.jsonl next to the .html, which Claude reads while the analyst works ---------- */
function runChecks(r, Pp) {
  const w = [], M = r.metrics, lab = a => sLabel(INPUT.cols[a]), R = normRules(Pp.norm), ptm = ptmRun();
  const lost = 1 - r.keep.length / N; if (lost > 0.3) w.push(`The filters removed ${fmt(100 * lost, 0)}% of the precursors.`);
  const nm = normMask(Pp.norm); if (nm) { let k = 0; for (const i of r.keep) k += nm[i]; if (k < 20) w.push(`Only ${k} filtered precursors match the Factors from rules: the chain fell back to all precursors.`); }
  (r.off || []).forEach((o, a) => { if (Math.abs(o) > 1) w.push(`${lab(a)} is ${fmt(2 ** Math.abs(o), 1)}-fold ${o > 0 ? "above" : "below"} the mean loading: check that sample.`); });
  if (ptm && !R.include.some(e => e.field === "modification")) w.push(`This is a ${ptm.name} run, but the factors are not limited to the modified precursors.`);
  if (!ptm && !R.exclude.length && !R.include.length && P.some((q, i) => CONTAM.has(i) || q.flag === "spike")) w.push(`The factors include added material (contaminant list, spike-ins); Factors from uses every precursor.`);
  const spqc = INPUT.groups.find(g => g.spqc)?.name; if (spqc && M.cv[spqc] > 20) w.push(`The SPQC median CV is ${fmt(M.cv[spqc], 1)}% (above 20%).`);
  INPUT.groups.filter(g => !g.spqc).forEach(g => { if (M.cv[g.name] > 35) w.push(`The median CV of ${g.name} is ${fmt(M.cv[g.name], 1)}% (above 35%).`); });
  if (M.spikeErr > 0.3) w.push(`The casein spike ratios are ${fmt(M.spikeErr, 2)} log2 off the design.`);
  if (M.adhCV > 25) w.push(`The constant ADH spike varies ${fmt(M.adhCV, 1)}% between samples.`);
  if (M.imputed > 20) w.push(`${fmt(M.imputed, 1)}% of the values are imputed.`);
  if (M.missing > 30) w.push(`${fmt(M.missing, 1)}% of the values are still missing.`);
  if (r.stats && !(M.up + M.down)) w.push(`No protein passes the cutoffs in ${M.comp}.`);
  w.push(...compareChecks(r, Pp));
  return w;
}
let LOGGED = null;
function logRun(r) {
  r.checks = runChecks(r, r.params);
  if (!ENGINE) return;
  const P0 = r.params, changed = LOGGED ? diffParams(LOGGED, P0) : ["(first run in this session)"]; LOGGED = JSON.parse(JSON.stringify(P0));
  const on = FILTERS.filter(F => F.on(P0.filter)).map(F => F.name);
  const entry = { time: new Date().toISOString(), changed, settings: { filters: on, norm: P0.norm.method, factorsFrom: normSummary(P0.norm).replace(/<[^>]+>/g, ""),
      impute: P0.impute.method, rollup: P0.rollup.method, test: P0.stats.test, cut: { fc: P0.stats.fc, p: P0.stats.p, adj: P0.stats.adj, mf: P0.stats.mf } },
    results: { ...r.metrics, cv: Object.fromEntries(Object.entries(r.metrics.cv).map(([g, v]) => [g, +v.toFixed(2)])), steps: (r.steps || []).map(x => `${x.name}: -${x.removed ?? x.cells ?? 0}`), ms: r.t },
    comparisons: (P0.stats.comps || []).map((cp, k) => { const c = r.comps?.[k]; return c ? { name: compName(cp), tested: c.tested, up: c.up, down: c.down, bh: c.upA + c.downA } : { name: compName(cp), usable: false }; }),
    warnings: r.checks };
  fetch("api/log", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(entry) }).catch(() => { });
}
function procStatus() { const el = $("#procbusy"); if (el) el.style.visibility = PROC.busy ? "visible" : "hidden"; }
/* summary numbers of one chain result: the downstream-effect strip */
// the rows a phospho file reports on: phosphopeptides (the non-phospho peptides stay in the data, as background for the site view)
const rowUse = r => PHOS ? (i => P[r.prot.rows[i]].phos) : (() => true);
function metricsOf(r) {
  const k = INPUT.m, gs = INPUT.groups, M = r.prot.M, nr = r.prot.rows.length, use = rowUse(r);   // phospho file: phosphopeptides only
  const cvMed = g => { const v = []; for (let i = 0; i < nr; i++) { if (!use(i)) continue; let s = 0, s2 = 0, c = 0; for (const j of g.cols) { const x = M[i * k + j]; if (x === x) { const l = 2 ** x; s += l; s2 += l * l; c++; } }
    if (c >= 2) { const mu = s / c; v.push(100 * Math.sqrt(Math.max(0, (s2 - c * mu * mu) / (c - 1))) / mu); } } return QS.median(v); };
  let impN = 0, tot = 0; for (let x = 0; x < r.imp.length; x++) { impN += r.imp[x]; tot++; }
  let missN = 0; for (let x = 0; x < r.Li.length; x++) if (r.Li[x] !== r.Li[x]) missN++;
  // group separation: mean silhouette of the non-QC samples on proteins measured in all of them
  const sc = gs.filter(g => !g.spqc).flatMap(g => g.cols.map(j => [j, g.name])), rows = [];
  for (let i = 0; i < nr; i++) if (use(i) && sc.every(([j]) => M[i * k + j] === M[i * k + j])) rows.push(i);
  const dist = (a, b) => { let s = 0; for (const i of rows) s += (M[i * k + a] - M[i * k + b]) ** 2; return Math.sqrt(s / rows.length); };
  let sil = NaN;
  if (rows.length > 10 && new Set(sc.map(x => x[1])).size >= 2) {
    const vals = sc.map(([a, ga]) => { const byG = {}; sc.forEach(([b, gb]) => { if (b !== a) (byG[gb] = byG[gb] || []).push(dist(a, b)); });
      const own = byG[ga] ? QS.mean(byG[ga]) : 0, other = Math.min(...Object.entries(byG).filter(([g]) => g !== ga).map(([, v]) => QS.mean(v))); return (other - own) / Math.max(own, other); });
    sil = QS.mean(vals);
  }
  // spike-ins on the final protein table
  const pos = new Map(); Array.from(r.prot.rows).forEach((p, i) => pos.set(p, i));
  const spk = INPUT.cols.map(j => S[j].spike), lv = [...new Set(spk.filter(x => x != null))].sort((a, b) => a - b);
  const casein = P.map((p, i) => p.flag === "spike" ? i : -1).filter(i => i >= 0 && pos.has(i)), adh = P.findIndex(p => p.acc === "P00330");
  let spikeErr = NaN;
  if (casein.length && lv.length >= 2) {
    const errs = casein.map(pi => { const i = pos.get(pi), byL = lv.map(l => QS.mean(INPUT.cols.map((_, a) => spk[a] === l ? 2 ** M[i * k + a] : NaN))); return Math.abs(Math.log2((byL[byL.length - 1] / byL[0]) / (lv[lv.length - 1] / lv[0]))); });
    spikeErr = QS.median(errs);
  }
  let adhCV = NaN; if (adh >= 0 && pos.has(adh)) { const i = pos.get(adh), v = INPUT.cols.map((_, a) => 2 ** M[i * k + a]).filter(x => x === x); adhCV = 100 * QS.sd(v) / QS.mean(v); }
  const s = r.stats;
  return { prec: r.keep.length, prot: PHOS ? Array.from(r.prot.rows).filter(pi => P[pi].phos).length : nr, cv: Object.fromEntries(gs.map(g => [g.name, cvMed(g)])), imputed: 100 * impN / tot, missing: 100 * missN / tot,
    up: s ? s.up : NaN, down: s ? s.down : NaN, sigBH: s ? s.upA + s.downA : NaN, tested: s ? s.tested : NaN, sil, spikeErr, adhCV, comp: s ? `${s.num} v ${s.den}` : "" };
}
const METRICS = [
  ["prec", "Precursors kept", x => x.toLocaleString(), 0, "After all filters"],
  ["prot", ROW.Many, x => x.toLocaleString(), 0, PHOS ? "Phosphopeptides with at least one precursor left (the tested rows; the file's other peptides are rolled up too but not tested)" : "Protein groups with at least one precursor left"],
  ["cv", "Median CV per group", null, -1, "Median " + ROW.one + " CV (linear intensities) within each group: lower is more precise. SPQC = technical precision"],
  ["missing", "Values still missing", x => fmt(x, 1) + "%", 0, "Precursor values left empty after imputation"],
  ["imputed", "Values imputed", x => fmt(x, 1) + "%", 0, "Precursor values filled in by imputation"],
  ["updown", "Up / Down (raw p)", null, 0, ROW.Many + " called Up or Down with the current p and fold-change cutoffs, on raw p-values, after the missing-factor filter"],
  ["sigBH", "Significant after BH", x => x.toLocaleString(), 1, ROW.Many + " with BH-adjusted p at or below the cutoff and the fold change cutoff"],
  ["sil", "Group separation", x => fmt(x, 2), 1, `Mean silhouette of the samples (${ROW.many} measured in all of them): 1 = groups far apart, 0 = mixed, below 0 = closer to another group`],
  ["spikeErr", "Casein ratio error", x => x === x ? fmt(x, 2) + " log2" : "–", -1, "Median |log2(measured / expected)| of the casein spike between its highest and lowest design level"],
  ["adhCV", "ADH CV (constant spike)", x => x === x ? fmt(x, 1) + "%" : "–", -1, "CV of yeast ADH across all samples; it is added at a constant amount"],
];
function metricCell(r, key) {
  if (!r) return "<td></td>"; const x = r.metrics;
  if (key === "cv") return `<td>${Object.entries(x.cv).map(([g, v]) => `<span style="color:${grp(g).color}">${esc(g)}</span> ${fmt(v, 1)}%`).join(" · ")}</td>`;
  if (key === "updown") return `<td>${x.up} / ${x.down} <span class="ev">(${esc(x.comp)})</span></td>`;
  const mt = METRICS.find(m => m[0] === key); return `<td>${mt[2](x[key])}</td>`;
}
function deltaCell(a, b, key, better) {
  if (!a || !b) return "<td></td>";
  const dv = (x, y) => { const d = y - x; if (!(d === d) || Math.abs(d) < 1e-9) return `<span class="ev">same</span>`; const good = better === 0 ? null : (d < 0) === (better < 0);
    return `<span class="${good == null ? "" : good ? "ok" : "bad"}">${d > 0 ? "+" : ""}${Number.isInteger(d) ? d.toLocaleString() : fmt(d, Math.abs(d) < .1 ? 3 : 1)}</span>`; };
  if (key === "cv") return `<td>${Object.keys(b.metrics.cv).map(g => dv(a.metrics.cv[g], b.metrics.cv[g])).join(" · ")}</td>`;
  if (key === "updown") return `<td>${dv(a.metrics.up, b.metrics.up)} / ${dv(a.metrics.down, b.metrics.down)}</td>`;
  return `<td>${dv(a.metrics[key], b.metrics[key])}</td>`;
}
function diffParams(a, b) {   // what differs between A and the current settings, in words
  const out = []; for (const s of ["filter", "norm", "impute", "rollup", "stats"]) for (const k in b[s]) { if (s === "norm" && (k === "exclude" || k === "include")) continue;
    if (s === "stats" && k === "comps") { const f = P0 => (P0.stats.comps || []).map(compName).join("; ") || "none"; if (f(a) !== f(b)) out.push(`comparisons: ${f(a)} → ${f(b)}`); continue; }
    if (JSON.stringify(a[s][k]) !== JSON.stringify(b[s][k])) out.push(s === "norm" && k === "subset" ? `normalization precursors: ${normSummary(a.norm)} → ${normSummary(b.norm)}` : `${s}.${k}: ${a[s][k]} → ${b[s][k]}`); }
  return out;
}
/* step cards */
const opt = (o, v) => Object.entries(o).map(([k, l]) => `<option value="${k}" ${k == v ? "selected" : ""}>${esc(l)}</option>`).join("");
const num = (path, v, step = 1, w = 54) => `<input type="number" data-p="${path}" value="${v}" step="${step}" style="width:${w}px">`;
const chk = (path, v) => `<input type="checkbox" data-p="${path}" ${v ? "checked" : ""}>`;
const savedDpc = () => PROC.readOnly && !!SAVED?.res?.prot?.se;   // saved DPC-Quant results: dpcDE runs in the browser (limpa.js)
const sel = (path, o, v) => `<select data-p="${path}">${Object.entries(o).map(([k, l]) => { const off = !ENGINE && (R_ONLY[path] || []).includes(k) && !(path === "stats.test" && savedDpc());
  return `<option value="${k}" ${k == v ? "selected" : ""} ${off ? "disabled" : ""}>${esc(l)}${off ? " (needs the R engine)" : ""}</option>`; }).join("")}</select>`;
function recommend(step) {
  const p = pdraft(), r = anyPending() ? null : PROC.res, rec = { };   // judged on the settings shown (the draft); result numbers only once applied
  if (step === "filter") return { text: `Filters start off: turn on the ones this dataset needs, then <b>Apply filters</b>. A common set is measured in ≥ 2 samples, ≥ 50% of one group and the misaligned filter. In the triple-spike benchmark the misaligned filter was a small gain and the app's precursor-quality filter was harmful.`, ok: !filterPending() };
  if (step === "norm") {
    const b = PROC.benchRes.norm, spqc = INPUT?.groups.find(g => g.spqc)?.name;
    let best = null; if (b && spqc) { const ok = Object.entries(b).filter(([k, x]) => x.metrics && k !== "none"); ok.sort((x, y) => x[1].metrics.cv[spqc] - y[1].metrics.cv[spqc]); best = ok[0]; }
    const ls = loadingSpread();
    let t = `Total intensity per sample ranges ${fmt(ls.lo * 100, 0)}–${fmt(ls.hi * 100, 0)}% of the median, so normalization is needed. In the benchmarks TMM, median ratio and SL + TMM agree, and RT + loess was a small, consistent gain.`;
    const ptm = ptmRun(), R = normRules(p.norm);
    t += ptm ? ` This is a ${esc(ptm.name)} enrichment run (${ptm.n.toLocaleString()} of ${N.toLocaleString()} precursors modified): calculate the factors from the modified precursors only.`
      : ` Calculate the factors from the sample's own proteins: leave out material added to the samples (digestion trypsin, keratins from handling, spike-ins whose amount varies by design).`;
    if (!R.exclude.length && !R.include.length) t += ` Now every precursor is used; set this in <b>Factors from</b>.`;
    if (best) { const cur = b[p.norm.method]?.metrics.cv[spqc]; t += ` On this dataset the lowest SPQC CV is <b>${esc(NORMS[best[0]])}</b> (${fmt(best[1].metrics.cv[spqc], 1)}%)` + (cur != null ? `; the current choice gives ${fmt(cur, 1)}%.` : "."); }
    else t += ` Run <b>Compare all methods</b> to see every method on this dataset.`;
    return { text: t, ok: (!best || best[0] === p.norm.method) && (ptmRun() ? normRules(p.norm).include.some(e => e.field === "modification") : normRules(p.norm).exclude.length > 0) };
  }
  const bench = `In the triple-spike benchmark the observed false call rate (mean / worst comparison) was 3.1 / 5.1% with limpa, 3.7 / 9.0% with Perseus and 8.3 / 22.5% with Duke + bottom-X (the most true calls, but inflated false ones).`;
  const RE = ENGINE || PROC.readOnly;   // R results (live or saved): the R recommendations apply
  if (step === "impute") return RE ? { text: `limpa: no imputation. ${bench} Perseus (down-shift 1.8 SD, width 0.3 SD) is the best imputation if you want filled-in values.` + (r && p.impute.method !== "limpa" ? ` Here ${fmt(r.metrics.imputed, 1)}% of the values are imputed.` : ""), ok: p.impute.method === "limpa" }
    : { text: `Perseus (down-shift 1.8 SD, width 0.3 SD). ${bench} limpa needs the R engine: open this file with <code>python3 -m quantview serve</code>.` + (r ? ` Here ${fmt(r.metrics.imputed, 1)}% of the values are imputed.` : ""), ok: p.impute.method === "perseus" };
  if (step === "rollup" && PHOS) return { text: `Sum of each phosphopeptide's precursors (its charge states). A phospho file is a peptide-centric analysis: the rows stay peptides, with no protein rollup.`, ok: p.rollup.method === "sum" };
  if (step === "impute" && PHOS) return { text: `Perseus (down-shift 1.8 SD, width 0.3 SD). ${bench} limpa is not offered here: its DPC-Quant rollup estimates proteins, and a phosphopeptide analysis stays at the peptide level.` + (r ? ` Here ${fmt(r.metrics.imputed, 1)}% of the values are imputed.` : ""), ok: p.impute.method === "perseus" };
  if (step === "rollup") return RE ? { text: `DPC-Quant (limpa) estimates every protein in every sample, with a standard error, from its measured precursors and the detection curve for the missing ones. Without limpa: sum of the precursors (on 11488 slightly lower CVs than MaxLFQ).`, ok: p.rollup.method === "limpa" }
    : { text: `Sum of the precursors. On 11488 it gave slightly lower CVs than MaxLFQ; MaxLFQ is the better choice when samples differ a lot in which precursors they measure.`, ok: p.rollup.method === "sum" };
  const cut = `fold change ≥ 1.5, p ≤ 0.05 on raw p, missing factor ≥ 0.6; the BH-adjusted count is shown alongside`;
  if (step === "stats" && PHOS) return { text: `Moderated t (limma), ${cut}. Only phosphopeptides are tested, and the BH correction runs over them alone. The moderated t borrows variance across phosphopeptides, which helps with 3 replicates.`, ok: p.stats.test === "moderated" && p.stats.fc === 1.5 && p.stats.p === 0.05 };
  if (step === "stats") return RE && p.rollup.method === "limpa" ? { text: `dpcDE: limma's moderated t with precision weights from the DPC-Quant standard errors; ${cut}. In the triple-spike benchmark the weights carried most of limpa's benefit (false call rate 3.1 / 5.1% with dpcDE, 4.2 / 8.3% with plain limma on the same values).`, ok: p.stats.test === "dpcde" && p.stats.fc === 1.5 && p.stats.p === 0.05 }
    : { text: `Welch t-test, ${cut}. With 3 replicates the moderated t (limma) borrows variance across ${ROW.many} and is usually more powerful.`, ok: p.stats.test === "welch" && p.stats.fc === 1.5 && p.stats.p === 0.05 };
  return rec;
}
/* ---------- Filter step: a draft the analyst edits (rows + Settings windows), applied with one button ---------- */
/* every step's settings are a draft (st.pdraft, a copy of st.proc); nothing recomputes until Apply. One draft for the whole
   chain because the steps are coupled (limpa in Impute also sets the roll up and the test). */
const pdraft = () => st.pdraft || JSON.parse(JSON.stringify(st.proc));
const pending = step => !!st.pdraft && JSON.stringify(st.pdraft[step]) !== JSON.stringify(st.proc[step]);
// phospho file (user, 2026-12-10): the roll up is to peptides, a peptide-centric analysis
const STEPS = { filter: "Filter", norm: "Normalize", impute: "Impute", rollup: PHOS ? "Roll up to peptides" : "Roll up", stats: "Statistics" };
const anyPending = () => Object.keys(STEPS).some(pending);
function editProc(fn) { const d = pdraft(); fn(d); stampNorm(d); st.pdraft = JSON.stringify(d) === JSON.stringify(st.proc) ? null : d; persist(); render(); }
function applyProc() { if (st.pdraft) { st.proc = st.pdraft; st.pdraft = null; persist(); procRun(); render(); } }
/* Accept (user, 2026-12-09): the analyst confirms each step as applied, also when nothing was changed; recorded in the run log.
   An acceptance holds for the applied settings of this step and every earlier one, on this data and design. */
const STEP_KEYS = Object.keys(STEPS);
const acceptSig = step => JSON.stringify([PROC.sig, ...STEP_KEYS.slice(0, STEP_KEYS.indexOf(step) + 1).map(k => st.proc[k])]);
const isAccepted = step => st.accepted?.[step]?.sig === acceptSig(step);
function acceptStep(step) {
  const earlier = STEP_KEYS.slice(0, STEP_KEYS.indexOf(step)).filter(k => !isAccepted(k));
  st.accepted = { ...(st.accepted || {}), [step]: { sig: acceptSig(step), time: new Date().toLocaleString() } }; persist(); render();
  $("#statusbar").textContent = `${STEPS[step]} accepted.` + (earlier.length ? ` Not accepted yet: ${earlier.map(k => STEPS[k]).join(", ")}.` : "");
  if (ENGINE) { const P0 = st.proc, what = { filter: () => FILTERS.filter(F => F.on(P0.filter)).map(F => F.name).join(", ") || "all filters off",
      norm: () => `${NORMS[P0.norm.method]}; factors from ${normSummary(P0.norm).replace(/<[^>]+>/g, "")}`, impute: () => IMPS[P0.impute.method],
      rollup: () => ROLLS[P0.rollup.method], stats: () => `${P0.stats.num} v ${P0.stats.den}, ${TESTS[P0.stats.test] || P0.stats.test}, FC ≥ ${P0.stats.fc}, p ≤ ${P0.stats.p}${P0.stats.adj ? " (BH)" : ""}, MF ≥ ${P0.stats.mf}` }[step]();
    fetch("api/log", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ time: new Date().toISOString(), accepted: STEPS[step], setting: what,
      warnings: PROC.res?.checks || [], notAcceptedBefore: earlier.map(k => STEPS[k]) }) }).catch(() => { }); }
}
const acceptedNote = step => isAccepted(step) && !pending(step) ? ` · <b style="color:#2e7d32">accepted</b>` : "";
function applyBar(step) {   // Apply / Discard / Accept under a step's settings
  const pend = pending(step), others = Object.keys(STEPS).filter(k => k !== step && pending(k)).map(k => STEPS[k]);
  const acc = isAccepted(step) && !pend, canAccept = !pend && !STEP_KEYS.slice(0, STEP_KEYS.indexOf(step)).some(pending) && !!PROC.res && !PROC.busy;
  return `<div class="acts" style="margin:8px 0 4px;display:flex;gap:6px;align-items:center;flex-wrap:wrap">
      ${acc ? `<span style="color:#2e7d32;font-weight:bold">✔ Accepted</span><span class="ev">${esc(st.accepted[step].time)}</span>`
        : `<button class="btn primary" data-act="p-accept:${step}" ${canAccept ? "" : "disabled"} title="${canAccept ? "Confirm this step as it is applied (recorded in the run log)" : "Apply or discard the changes first, and wait for the results"}">Accept ${esc(STEPS[step])}</button>`}
      <button class="btn ${pend || others.length ? "primary" : ""}" data-act="p-apply" ${pend || others.length ? "" : "disabled"}>${step === "filter" ? "Apply filters" : "Apply"}</button>
      <button class="btn" data-act="p-discard" ${pend || others.length ? "" : "disabled"}>Discard changes</button>
      ${pend || others.length ? `<span style="color:#b36b00">Not applied yet: the results and plots are for the applied settings.${others.length ? ` Apply also applies the changes in ${others.join(", ")}.` : ""}</span>` : ""}</div>`;
}
const notApplied = step => (pending(step) ? ` · <b style="color:#b36b00">changes not applied</b>` : "") + acceptedNote(step);
const fdraft = () => pdraft().filter;
const filterPending = () => pending("filter");
const onv = v => v !== false;   // minOn / groupOn missing in settings saved before 2026-12-09 = on
const FILTERS = [
  { key: "noise", name: "Noise", on: f => f.noise !== "none", set: (f, v) => { f.noise = v ? (f.noiseMode || "dynamic") : "none"; },
    sum: (f, r) => f.noise === "fixed" ? `values below ${fmt(f.noiseValue, 0)} become missing` : `values below the inflection point${r?.noiseAuto ? ` (${fmt(r.noiseAuto, 0)})` : ""} become missing`,
    step: n => n.startsWith("Noise below"),
    help: `<p>Sets low values to <b>missing</b> (no rows are removed here). Near the detection limit, quantities are mostly noise; treating them as missing lets the
      later filters and the imputation handle them.</p><p><b>Dynamic</b>: the cutoff is the inflection point of the sorted intensity curve, where it bends into
      the noise. <b>Fixed</b>: a cutoff you type, in the report's intensity units.</p>`,
    fields: [["Cutoff", "noiseMode", "sel", { dynamic: "Dynamic (inflection point)", fixed: "Fixed value" }], ["Fixed cutoff", "noiseValue", "num", 100, f => f.noiseMode === "fixed"]] },
  { key: "contam", name: "Contaminants", on: f => !!f.dropContam, set: (f, v) => { f.dropContam = v; }, sum: () => `remove the ${CONTAM.size} protein groups on the contaminant list`,
    step: n => n.startsWith("Contaminants"), list: true,
    help: `<p>Removes every precursor of the proteins on the <b>contaminant list</b>, before the other filters. With this off they stay in the data, flagged
      (View → Hide Contaminants hides them in the plots).</p>` },
  { key: "min", name: "Measured in ≥ N samples", on: f => onv(f.minOn), set: (f, v) => { f.minOn = v; }, sum: f => `keep precursors measured in at least ${f.minAll} samples`,
    step: n => /^Measured in at least \d+ samples/.test(n),
    help: `<p>Keeps a precursor only if it is measured (q-value at or below the cutoff, above the noise) in at least <b>N</b> of the samples in the analysis,
      SPQC injections included. Removes one-off identifications that cannot be compared.</p>`,
    fields: [["N (samples)", "minAll", "num", 1]] },
  { key: "group", name: "≥ % of one group", on: f => onv(f.groupOn), set: (f, v) => { f.groupOn = v; }, sum: f => `keep precursors measured in at least ${f.groupPct}% of one group`,
    step: n => n.includes("% of one group"),
    help: `<p>Keeps a precursor if at least one group (SPQC counts as a group) has it measured in at least this share of its samples. A protein present in one
      condition and absent in another (on/off) is kept, because one group has it.</p>`,
    fields: [["Share of one group (%)", "groupPct", "num", 5]] },
  { key: "mis", name: "Misaligned", on: f => !!f.misaligned, set: (f, v) => { f.misaligned = v; },
    sum: (f, r) => `remove if a group is > ${f.misCut}% missing but its mean is ≥ mean + ${f.misSD} SD${r?.misCut ? ` (${r.misCut.toLocaleString()})` : ""}`,
    step: n => n.startsWith("Misaligned"),
    help: `<p>Finds precursors that look like a <b>misaligned peak</b>: in some group most values are missing, yet the values that are there are intense. A real
      intense signal is rarely missing, so this usually means the peak was picked at the wrong place in some runs.</p>
      <p>The intensity cutoff is 2^(mean + <i>k</i> × SD) of all log2 values (shown after Apply). A precursor is removed when, in any group, more than the given
      share of the values is missing (but not all of them) and the mean of the measured values is at or above the cutoff. If <i>Measured in ≥ N samples</i> is on,
      it runs again afterwards.</p>`,
    fields: [["Missing in the group more than (%)", "misCut", "num", 5], ["Cutoff: mean + k SD, k =", "misSD", "num", 0.1]] },
  { key: "cv", name: "Group CV", on: f => !!f.cv, set: (f, v) => { f.cv = v; }, sum: f => `keep precursors with CV below ${f.cvMax}% in ${esc(f.cvGroup || "?")}`,
    step: n => n.includes("CV below"),
    help: `<p>Removes precursors whose coefficient of variation (SD / mean, on the raw intensities) in the chosen group is at or above the cutoff. Usually run on
      the <b>SPQC</b>: the same pooled sample injected several times, so a high CV is measurement noise, not biology. Precursors with fewer than 2 values in
      that group are kept.</p>`,
    fields: [["Group", "cvGroup", "sel", () => Object.fromEntries((INPUT?.groups || []).map(g => [g.name, g.name]))], ["CV below (%)", "cvMax", "num", 5]] },
  { key: "quality", name: "Precursor quality", on: f => !!f.quality, set: (f, v) => { f.quality = v; }, sum: f => `remove if its share of its protein varies > ${f.qualSD}%`,
    step: n => n.startsWith("Precursor quality"),
    help: `<p>The precursor-quality filter. For proteins with at least 3 precursors, values below the minimum are ignored and the precursors are
      ranked by mean intensity. For each precursor above the intensity cutoff and measured in at least 3 samples, its <b>share</b> of the summed intensity of
      itself and the lower-ranked precursors is computed in each sample; if that share varies (CV) more than the limit, the precursor is removed: it does not
      move with the rest of its protein.</p><p>In the triple-spike benchmark this filter was <b>harmful</b> (it removed good precursors).</p>`,
    fields: [["Share varies more than (CV %)", "qualSD", "num", 5], ["Ignore values below", "qualMin", "num", 50], ["Only precursors with mean above", "qualIntensity", "num", 50]] },
  { key: "spqc", name: "SPQC ratio", on: f => !!f.spqcRatio, set: (f, v) => { f.spqcRatio = v; },
    sum: f => `remove if the SPQC mean is outside ±${f.spqcAcc}% of the sample mean`, step: n => n.startsWith("SPQC within"),
    help: `<p>The SPQC is a pool of the samples, so for each precursor its mean should be close to the mean of the samples. A precursor whose SPQC mean (above
      the intensity cutoff) is more than the given percentage away from the samples' mean is removed: its quantity is not consistent.</p>`,
    fields: [["Within ± (%)", "spqcAcc", "num", 5], ["Only when the SPQC mean is above", "spqcIntensity", "num", 50]] },
];
function filterCard(r) {
  const f = fdraft(), pend = filterPending(), applied = r?.steps || [];
  const removed = F => { const x = applied.filter(s => F.step(s.name)); if (!x.length) return "";
    const n = x.reduce((a, s) => a + (s.removed ?? 0), 0), c = x.reduce((a, s) => a + (s.cells ?? 0), 0);
    return c ? `${c.toLocaleString()} values set missing` : `${n.toLocaleString()} removed`; };
  const rows = FILTERS.map(F => { const on = F.on(f);
    return `<div class="frow" style="padding:3px 0;border-bottom:1px solid #eee">
      <div style="display:flex;align-items:center;gap:8px">
        <label style="flex:1;white-space:nowrap"><input type="checkbox" data-fon="${F.key}" ${on ? "checked" : ""}> <b>${F.name}</b></label>
        <span class="ev" style="white-space:nowrap">${on ? (pend ? "" : removed(F)) : "off"}</span>
        <button class="btn" data-act="fset:${F.key}">Settings…</button></div>
      ${on ? `<div class="ev" style="margin:1px 0 2px 22px">${F.sum(f, r)}</div>` : ""}</div>`; }).join("");
  return `${rows}
    ${applyBar("filter")}
    <div class="ev" style="margin:4px 0"><button class="btn" data-act="f-alloff">All filters off</button></div>`;
}
function editFilter(fn) { editProc(d => fn(d.filter)); }
function filterDialog(key) {
  const F = FILTERS.find(x => x.key === key); if (!F) return;
  if (F.list) { contamDialog(); return; }
  const f = fdraft(), fld = ([lab, k, type, opt, show]) => {
    if (show && !show(f)) return "";
    const v = f[k];
    const input = type === "sel" ? `<select data-fd="${k}">${Object.entries(typeof opt === "function" ? opt() : opt).map(([o, l]) => `<option value="${esc(o)}" ${o === v ? "selected" : ""}>${esc(l)}</option>`).join("")}</select>`
      : `<input type="number" data-fd="${k}" value="${v}" step="${opt}" style="width:90px">`;
    return `<label style="display:block;margin:6px 0">${esc(lab)} ${input}</label>`; };
  modal(`Filter: ${F.name}`, `<div style="max-width:680px">${F.help}
    <div style="margin:10px 0;padding:8px 10px;background:#f6f8fb;border:1px solid #dde">
      <label style="display:block;margin-bottom:6px"><input type="checkbox" id="fdon" ${F.on(f) ? "checked" : ""}> <b>Use this filter</b></label>
      ${(F.fields || []).map(fld).join("")}<div class="ev">Now: ${F.on(f) ? F.sum(f, PROC.res) : "off"}</div></div>
    <div class="acts"><button class="btn primary" id="fdok">OK</button> <span class="ev">Nothing is recomputed until you press <b>Apply filters</b>.</span></div></div>`);
  $("#fdon").onchange = () => { editFilter(x => F.set(x, $("#fdon").checked)); filterDialog(key); };
  $$("#modal-body [data-fd]").forEach(el => el.onchange = () => {
    const k = el.dataset.fd, val = el.type === "number" ? +el.value : el.value;
    editFilter(x => { x[k] = val; if (k === "noiseMode" && x.noise !== "none") x.noise = val; }); filterDialog(key); });
  $("#fdok").onclick = () => $("#modal").classList.add("hidden");
}

function stepCard(step, title, summary, body) {
  const rc = recommend(step), on = st.procStep === step;
  return `<div class="pcard ${on ? "on" : ""}" data-step="${step}"><div class="pcard-h" data-step="${step}"><span class="ic ${rc.ok ? "ok" : "warn"}" title="${rc.ok ? "recommended settings" : "differs from the recommendation"}">${rc.ok ? "✔" : "▲"}</span><b>${title}</b><span class="ev">${summary}</span></div>
    ${on ? `<div class="pcard-b">${body}<div class="yellowbox small"><b>Recommended.</b> ${rc.text}</div></div>` : ""}</div>`;
}
function renderProcess() {
  const v = $("#view-process"), p = pdraft(), r = PROC.res, A = PROC.pin?.res;   // the cards show the draft, the results the applied settings
  if (!INPUT) { procInit(); }
  const gsel = Object.fromEntries((INPUT?.groups || []).filter(g => !g.spqc).map(g => [g.name, g.name]));
  const cards = [
    stepCard("filter", "1. Filter", (r ? `${r.keep.length.toLocaleString()} precursors kept` : "") + notApplied("filter"), filterCard(r)),
    stepCard("norm", "2. Normalize", esc(NORMS[p.norm.method]) + notApplied("norm"), `
      <div class="fgrid"><label>Method</label><span>${sel("norm.method", NORMS, p.norm.method)}</span>
      <label>Factors from</label><span>${normSummary(p.norm)} <button class="btn" data-act="nsub">Choose…</button></span>
</div>
      <button class="btn" data-act="bench:norm">Compare all methods</button> <span class="ev">${PROC.benchBusy === "norm" ? "running…" : ""}</span>${applyBar("norm")}`),
    stepCard("impute", "3. Impute", esc(IMPS[p.impute.method].split(";")[0]) + notApplied("impute"), `
      <div class="fgrid"><label>Method</label><span>${sel("impute.method", IMP_OPTS, p.impute.method)}</span>
      ${p.impute.method === "perseus" ? `<label>Down-shift / width</label><span>${num("impute.shift", p.impute.shift, .1, 50)} SD, ${num("impute.width", p.impute.width, .05, 50)} SD</span>` : ""}
      ${p.impute.method === "duke" ? `<label>Duke: group missing ≤</label><span>${num("impute.missCut", p.impute.missCut, 5)} % (rest: bottom-X)</span>` : ""}
      ${p.impute.method === "duke" || p.impute.method === "bottomx" ? `<label>Bottom-X</label><span>lowest ${num("impute.bottomX", p.impute.bottomX)} % of intensities</span>` : ""}
      ${p.impute.method === "qrilc" && !ENGINE ? `<label></label><span class="ev">Offline: draws by inversion of the fitted truncated normal; R's QRILC (the engine) uses a Gibbs sampler, so single values differ.</span>` : ""}
      ${p.impute.method === "limpa" ? `<label></label><span class="ev">Nothing is filled in. limpa fits a detection probability curve (how likely a precursor is seen at a given intensity) and uses it in the rollup and the test. Sets the rollup to DPC-Quant and the test to dpcDE.</span>` : ""}</div>
      <button class="btn" data-act="bench:impute">Compare all methods</button> <span class="ev">${PROC.benchBusy === "impute" ? "running…" : ""}</span>${applyBar("impute")}`),
    stepCard("rollup", `4. Roll up to ${ROW.rollTo}${PHOS ? " (peptide-centric)" : ""}`, esc(ROLLS[p.rollup.method]) + notApplied("rollup"), `
      <div class="fgrid"><label>Method</label><span>${PHOS ? `${ROLLS.sum} <span class="ev">(a phosphopeptide analysis sums each peptide's precursors; no protein rollup)</span>` : sel("rollup.method", ROLLS, p.rollup.method)}</span>
      ${p.rollup.method === "topn" ? `<label>N</label><span>${num("rollup.topn", p.rollup.topn)}</span>` : ""}
      ${p.rollup.method === "maxlfq" ? `<label>Scale</label><span>${chk("rollup.maxlfqScale", p.rollup.maxlfqScale)} to the summed intensity</span>` : ""}</div>
      ${PHOS ? "" : `<button class="btn" data-act="bench:rollup">Compare all methods</button> <span class="ev">${PROC.benchBusy === "rollup" ? "running…" : ""}</span>`}${applyBar("rollup")}`),
    stepCard("stats", "5. Statistics (preview)", (r?.stats ? `${r.stats.up} up · ${r.stats.down} down` : "") + notApplied("stats"), `
      <div class="fgrid"><label>Comparison</label><span>${sel("stats.num", gsel, p.stats.num)} v ${sel("stats.den", gsel, p.stats.den)}</span>
      <label>Test</label><span>${sel("stats.test", TEST_OPTS(p), p.stats.test)}</span>
      <label>Fold change ≥</label><span>${num("stats.fc", p.stats.fc, .1)}</span><label>p ≤</label><span>${num("stats.p", p.stats.p, .01)} ${chk("stats.adj", p.stats.adj)} BH-adjusted</span>
      <label>Missing factor ≥</label><span>${num("stats.mf", p.stats.mf, .1)}</span></div>${applyBar("stats")}`),
  ].join("");
  let strip = `<table class="approve strip"><tr><th>Effect on the final results</th>${A ? `<th>A (pinned)</th>` : ""}<th>Current${PROC.busy ? ` <span id="procbusy">computing…${st.proc.rollup.method === "limpa" ? " (DPC-Quant takes about 15 s; then later steps are instant)" : ""}</span>` : ""}</th>${A ? "<th>Change A → current</th>" : ""}</tr>`;
  METRICS.forEach(([k, l, , better, tipx]) => strip += `<tr><td data-tip="${esc(tipx)}">${l}</td>${A ? metricCell(A, k) : ""}${metricCell(r, k)}${A ? deltaCell(A, r, k, better) : ""}</tr>`);
  strip += `</table>`;
  const diffs = A && PROC.pin.params ? diffParams(PROC.pin.params, st.proc) : [];
  v.innerHTML = `<div class="split-h grow">
    <div class="pane" style="width:440px"><div class="pane-title">Processing steps <span class="ev">click a step for its settings and plots</span>
      ${anyPending() ? `<button class="btn primary" data-act="p-apply" style="margin-left:auto" title="Recompute the chain with the changed settings">Apply changes</button>` : ""}<span class="ev" ${anyPending() ? "" : `style="margin-left:auto"`} title="${myDefaults() ? `saved ${esc(UDEF.saved || "")}` : "none saved yet: the starting values (filters off, all precursors for the factors)"}">My defaults:</span><button class="btn" data-act="p-usedef" title="Put your saved defaults into the steps (then Apply)">Use</button><button class="btn" data-act="p-savedef" title="Save the settings shown in every step as your own defaults; new experiments start with them">Save these</button>${ENGINE ? `<button class="btn primary" data-act="save-results" title="Write these results, their settings and the design into the .html file, so anyone who opens it sees them without the engine">Save results into the file</button>` : ""}</div>
      <div class="pane-body pcards">${savedBanner()}${cards}</div></div>
    <div class="split-v grow">
      <div class="pane"><div class="pane-title">Downstream effect ${A ? `<span class="badge">A = pinned version</span>` : ""}
        <button class="btn" data-act="pin">${A ? "Pin current as A again" : "Pin current as A"}</button>${A ? `<button class="btn" data-act="restoreA">Go back to A</button><button class="btn" data-act="unpin">Clear A</button>` : ""}
        <span class="ev">Pin a version, change any setting, and compare both here and in the plots.</span></div>
        <div class="pane-body" style="padding:2px 8px;max-height:330px">${strip}${r?.checks?.length ? `<div class="plotnote" style="color:#8a5a00"><b>Checks:</b> ${r.checks.map(esc).join(" · ")}</div>` : ""}${diffs.length ? `<div class="plotnote">A differs from the current settings in: <b>${diffs.map(esc).join("; ")}</b></div>` : ""}</div></div>
      <div class="pane grow"><div class="pane-title" id="procplots-title"></div><div class="tabbody"><div class="plots" id="procplots"></div></div></div>
    </div></div>`;
  if (PROC.readOnly) $$("[data-p]:not([data-p^='stats.']), [data-fon], [data-act^='f-'], [data-act^='p-']:not([data-act='p-apply']):not([data-act='p-discard']), [data-act^='bench:'], [data-act='pin']", v).forEach(el => el.disabled = true);
  // a filter switched on opens its Settings window; nothing runs until Apply filters
  $$("[data-fon]", v).forEach(el => el.onchange = () => {
    const F = FILTERS.find(x => x.key === el.dataset.fon); editFilter(f => F.set(f, el.checked));
    if (el.checked) filterDialog(F.key); });
  $$("[data-p]", v).forEach(el => el.onchange = () => {
    const [s, k] = el.dataset.p.split("."), val = el.type === "checkbox" ? el.checked : el.type === "number" ? +el.value : el.value;
    editProc(d => { d[s][k] = val; if (k === "method") coupleLimpa(d, s); });   // a draft: nothing runs until Apply
  });
  $$(".pcard-h", v).forEach(el => el.onclick = () => { st.procStep = el.dataset.step; render(); });
  if (r) cardPops($("#procplots"), "proc:" + st.procStep, b => procPlots(b, r, A)); else $("#procplots").innerHTML = `<div class="empty">Computing the chain…</div>`;
}
/* plots for the selected step; with A pinned, A's version sits next to the current one */
function procPlots(box, r, A) {
  const k = INPUT.m, cols = INPUT.cols, lab = a => sLabel(cols[a]), col = a => sColor(cols[a]);
  const W = BIG ? BIG.w : Math.max(380, Math.floor(((box.closest(".tabbody") || box).clientWidth - 46) / 2));
  const titles = { filter: "Filter: rows left after each step, intensities and the cutoffs", norm: "Normalize: before and after", impute: "Impute: measured and imputed values", rollup: PHOS ? "Roll up to peptides (peptide-centric): phosphopeptide-level precision" : "Roll up: protein-level precision", stats: "Statistics: the comparison" };
  $("#procplots-title").textContent = titles[st.procStep];
  const boxesOf = (Mx, rows) => Array.from({ length: k }, (_, a) => { const v = []; for (let i = 0; i < rows; i++) { const x = Mx[i * k + a]; if (x === x) v.push(x); } const b = QS.boxStats(v);
    return { label: lab(a), color: col(a), stats: b, tip: b ? `<b>${esc(lab(a))}</b><br>median ${fmt(b.q2)}<br>n = ${b.n.toLocaleString()}` : "" }; });
  const tag = (x, t) => `${t}${A ? ` <span class="badge">${x}</span>` : ""}`;
  const both = (fn, title, help) => { const tt = x => typeof title === "function" ? title(x) : title;   // a title can name each version's own method
    return card(tag("current", tt(r)), fn(r), help, W + 2) + (A ? card(tag("A", tt(A)), fn(A), help, W + 2) : ""); };
  let html = "";
  if (st.procStep === "filter") {
    const wf = x => { const rows = x.steps.filter(s => s.left != null); return `<table class="dm" style="margin:6px 10px"><tr><th class="l">Step</th><th>Removed</th><th>Left</th></tr>${rows.map(s => `<tr><td class="l">${esc(s.name)}</td><td>${s.removed != null ? s.removed.toLocaleString() : ""}</td><td><b>${s.left.toLocaleString()}</b></td></tr>`).join("")}${x.steps.filter(s => s.cells != null).map(s => `<tr><td class="l">${esc(s.name)}</td><td>${s.cells.toLocaleString()} values</td><td></td></tr>`).join("")}</table>`; };
    html += both(wf, "Precursors after each filter", "As in Perseus: the row count after every step");
    // intensity histogram of all values with the cutoffs
    const hv = []; for (let x = 0; x < INPUT.Q.length; x += 3) { const v = INPUT.Q[x]; if (v === v) hv.push(Math.log2(v)); }
    const lo = Math.floor(QS.quantile(QS.sortNum(hv), .001)), hi = Math.ceil(QS.quantile(QS.sortNum(hv), .999));
    const dens = QS.density(hv, lo, hi, 100);
    html += card("log2 intensity of all values", QC_.lines(W, PH(260), [{ name: "all values", color: "#257de0", pts: dens }], "log2 intensity", "density", { ...XZ("p:int"), vline: r.misCut ? Math.log2(r.misCut) : null }) +
      `<div class="plotnote">Red dashed line: misaligned intensity cutoff (${r.misCut ? r.misCut.toLocaleString() : "off"})${r.noiseCut ? `; noise cutoff ${fmt(r.noiseCut, 1)} (log2 ${fmt(Math.log2(r.noiseCut), 2)})` : ""}.</div>`, "", W + 2);
    const per = x => QC_.bars(W, PH(230), Array.from({ length: k }, (_, a) => { let c = 0; for (let i = 0; i < x.keep.length; i++) if (x.Lf[i * k + a] === x.Lf[i * k + a]) c++;
      return { label: lab(a), color: col(a), segs: [{ v: c }], tip: `${esc(lab(a))}: ${c.toLocaleString()} measured precursors kept` }; }), "precursors", { yfmt: t => t >= 1e3 ? t / 1e3 + "k" : t, label: (s, a2) => (a2 / 1000).toFixed(1) + "k", ...SZ(k) });
    html += both(per, "Measured precursors per sample after filtering", "");
  } else if (st.procStep === "norm") {
    const nk = r.keep.length;
    html += card("Before: filtered, log2", QC_.boxes(W, PH(260), boxesOf(r.Lf, nk), "log2 intensity", SZ(k)), "", W + 2);
    html += both(x => QC_.boxes(W, PH(260), boxesOf(x.Ln, x.keep.length), "log2 intensity", SZ(k)), x => `After: ${esc(NORMS[x.params.norm.method])}`, "");
    html += both(x => QC_.bars(W, PH(220), Array.from({ length: k }, (_, a) => { const f = 2 ** -(x.off[a] || 0) * (x.tmm && !x.tmmIn ? 1 / x.tmm[a] : 1);   // results saved before 2026-12-09: TMM came after imputation
      return { label: lab(a), color: col(a), segs: [{ v: f }], tip: `<b>${esc(lab(a))}</b><br>factor ×${fmt(f, 3)}${x.tmm ? `<br>of which TMM ×${fmt(1 / x.tmm[a], 3)}, SL ×${fmt(f * x.tmm[a], 3)}` : ""}` }; }), "factor", { hline: 1, label: (s, a2) => fmt(a2, 2), max: undefined, ...SZ(k) }),
      "Normalization factor per sample", "Multiplier applied to each sample (median over its precursors); 1 = unchanged");
    // CV per group before / after (precursors measured in all samples of the group)
    const cvBox = (Mx, rows) => INPUT.groups.map(g => { const v = []; for (let i = 0; i < rows; i++) { const l = g.cols.map(a => Mx[i * k + a]); if (l.some(z => z !== z)) continue; const lin = l.map(z => 2 ** z); v.push(100 * QS.sd(lin) / QS.mean(lin)); }
      const b = QS.boxStats(v); return { label: g.name, color: grp(g.name).color, stats: b, tip: b ? `${esc(g.name)}: median CV ${fmt(b.q2, 1)}%` : "" }; });
    html += card("Precursor CV per group: before (left of each pair) and after", QC_.boxes(W, PH(240), cvBox(r.Lf, nk).flatMap((b, i) => [{ ...b, label: b.label + " before", color: "#bbb" }, { ...cvBox(r.Ln, nk)[i], label: b.label + " after" }]), "CV %", { mb: 70 }), "Precursors measured in every sample of the group", W + 2);
    html += benchTable("norm", NORMS);
  } else if (st.procStep === "impute") {
    const histo = x => { const nk = x.keep.length, mv = [], iv = []; for (let a = 0; a < nk * k; a++) { const v = x.Li[a]; if (!(v === v)) continue; (x.imp[a] ? iv : mv).push(v); }
      const all = mv.concat(iv), lo = Math.floor(QS.quantile(QS.sortNum(all), .001)), hi = Math.ceil(QS.quantile(QS.sortNum(all), .999)), nb = 60, bw = (hi - lo) / nb;
      const hm = new Array(nb).fill(0), hi2 = new Array(nb).fill(0); mv.forEach(v => { const b = Math.floor((v - lo) / bw); if (b >= 0 && b < nb) hm[b]++; }); iv.forEach(v => { const b = Math.floor((v - lo) / bw); if (b >= 0 && b < nb) hi2[b]++; });
      return QC_.hist(W, PH(260), lo, bw, [{ name: "measured", color: "#257de0", h: hm }, { name: "imputed", color: "#ec4647", h: hi2 }], "log2 intensity", "values", XZ("p:imp")) +
        `<div class="keyrow"><span><i class="swatch" style="background:#257de0"></i>measured ${mv.length.toLocaleString()}</span><span><i class="swatch" style="background:#ec4647"></i>imputed ${iv.length.toLocaleString()} (${fmt(100 * iv.length / (mv.length + iv.length), 1)}%)</span></div>`; };
    if (r.dpc || A?.dpc) {   // limpa: the detection probability curve, with the observed share detected
      const dpcPlot = x => { if (!x.dpc) return `<div class="empty">No detection curve for this version (${esc(IMPS[x.params.impute.method])}).</div>`;
        const nk = x.keep.length, lo = 0, hi = 26, bw = 0.5, nb = (hi - lo) / bw, det = new Array(nb).fill(0), tot = new Array(nb).fill(0);
        for (let i = 0; i < nk; i++) { let s2 = 0, c = 0; for (let a = 0; a < k; a++) { const v = x.Ln[i * k + a]; if (v === v) { s2 += v; c++; } } if (!c) continue;
          const b = Math.floor((s2 / c - lo) / bw); if (b >= 0 && b < nb) { det[b] += c; tot[b] += k; } }
        const obs = [], fit = []; for (let b = 0; b < nb; b++) { const xm = lo + (b + .5) * bw; if (tot[b] >= 50 * k) obs.push([xm, det[b] / tot[b]]); fit.push([xm, 1 / (1 + Math.exp(-(x.dpc[0] + x.dpc[1] * xm)))]); }
        return QC_.lines(W, PH(260), [{ name: "observed", color: "#257de0", pts: obs }, { name: "fitted curve", color: "#ec4647", pts: fit }], "mean log2 intensity of the precursor", "share detected", { yr: [0, 1.02], ...XZ("p:dpc") }) +
          `<div class="keyrow"><span><i class="swatch" style="background:#257de0"></i>observed share of samples where it was detected</span><span><i class="swatch" style="background:#ec4647"></i>DPC: logit P = ${fmt(x.dpc[0], 2)} + ${fmt(x.dpc[1], 3)} × log2 intensity</span></div>`; };
      html += both(dpcPlot, "Detection probability curve (limpa)", "How likely a precursor is detected at a given intensity. A steep curve means values go missing because they are low; the rollup uses it instead of filling values in");
    }
    html += both(histo, x => `Measured and imputed values: ${esc(IMPS[x.params.impute.method])}`, "Imputed values should sit at the low end, where values go missing");
    html += both(x => QC_.bars(W, PH(220), Array.from({ length: k }, (_, a) => { let c = 0; for (let i = 0; i < x.keep.length; i++) c += x.imp[i * k + a];
      return { label: lab(a), color: col(a), segs: [{ v: c }], tip: `${esc(lab(a))}: ${c.toLocaleString()} imputed values` }; }), "imputed values", { yfmt: t => t >= 1e3 ? t / 1e3 + "k" : t, ...SZ(k) }), "Imputed values per sample", "");
    html += benchTable("impute", IMP_OPTS);
  } else if (st.procStep === "rollup") {
    const cvb = x => QC_.boxes(W, PH(260), INPUT.groups.map(g => { const v = [], M = x.prot.M, use = rowUse(x); for (let i = 0; i < x.prot.rows.length; i++) { if (!use(i)) continue; const lin = g.cols.map(a => M[i * k + a]).filter(z => z === z).map(z => 2 ** z); if (lin.length >= 2) v.push(100 * QS.sd(lin) / QS.mean(lin)); }
      const b = QS.boxStats(v); return { label: g.name, color: grp(g.name).color, stats: b, tip: b ? `${esc(g.name)}: median CV ${fmt(b.q2, 1)}% over ${b.n.toLocaleString()} ${ROW.many}` : "" }; }), "CV %", { mb: 40, hline: 20 });
    html += both(cvb, x => `${PHOS ? "Phosphopeptide" : "Protein"} CV per group: ${esc(ROLLS[x.params.rollup.method])}`, "Dashed red line at 20%");
    const npH = x => { const h = new Array(21).fill(0); const use = rowUse(x); x.prot.np.forEach((c, i) => { if (use(i)) h[Math.min(20, c) - 1]++; }); return QC_.bars(W, PH(220), h.slice(0, 20).map((v, i) => ({ label: i === 19 ? "20+" : String(i + 1), color: "#3d85c6", segs: [{ v: i === 19 ? v + h[20] : v }], tip: `${(i === 19 ? v + h[20] : v).toLocaleString()} ${ROW.many} with ${i === 19 ? "20 or more" : i + 1} precursors` })), ROW.many, { mb: 40 }); };
    html += card(`Precursors per ${ROW.one}`, npH(r), PHOS ? "Charge states (and other precursor variants) of each phosphopeptide, summed into it" : "", W + 2);
    if (!PHOS) html += benchTable("rollup", ROLLS);
  } else if (st.procStep === "stats") {
    html += card(tag("current", `Volcano: ${esc(r.stats ? r.stats.num + " v " + r.stats.den : "")}`), `<div class="vol" data-which="cur"></div>`, "Green: significant after BH correction; yellow: significant on raw p only; grey: not significant", W + 2);
    if (A) html += card(tag("A", `Volcano: ${esc(A.stats ? A.stats.num + " v " + A.stats.den : "")}`), `<div class="vol" data-which="A"></div>`, "", W + 2);
    const ph = x => { if (!x.stats) return ""; const h = new Array(20).fill(0); x.stats.p.forEach((p, i) => { if (p === p && x.stats.keepMF[i]) h[Math.min(19, Math.floor(p * 20))]++; });
      return QC_.bars(W, PH(200), h.map((v, i) => ({ label: fmt(i / 20, 2), color: i ? "#9fc5e8" : "#3d85c6", segs: [{ v }], tip: `p ${fmt(i / 20, 2)}–${fmt((i + 1) / 20, 2)}: ${v.toLocaleString()} ${ROW.many}` })), ROW.many, { mb: 40 }) +
        `<div class="plotnote">A peak at the left over a flat floor means real differences; a flat histogram means few.</div>`; };
    html += both(ph, "p-value histogram", "");
    box.innerHTML = html;
    $$(".vol", box).forEach(el => volcanoDraw(el, el.dataset.which === "A" ? A : r, W, el.dataset.which));
    return;
  }
  box.innerHTML = html;
}
const autoRange = v => { const f = QS.sortNum(QS.finite(v)); return f.length ? QC_.pad(QS.quantile(f, .001), QS.quantile(f, .999)) : [0, 1]; };
function volcanoDraw(el, x, W, which = "cur") {
  if (!x.stats) { el.innerHTML = `<div class="empty">Choose two groups to compare.</div>`; return; }
  const s = x.stats, n = s.fc.length, xs = new Float32Array(n), ys = new Float32Array(n), cl = new Array(n);
  const lfc = Math.log2(x.params.stats.fc);
  for (let i = 0; i < n; i++) { const f = s.fc[i], l = f > 0 ? Math.log2(f) : -Math.log2(-f); xs[i] = s.keepMF[i] ? l : NaN; ys[i] = -Math.log10(s.p[i]);
    cl[i] = s.padj[i] <= x.params.stats.p && Math.abs(l) >= lfc ? "#2e9d2e" : s.p[i] <= x.params.stats.p && Math.abs(l) >= lfc ? "#e5b800" : "#9a9a9a"; }
  const ymax = Math.max(3, QS.quantile(QS.sortNum(QS.finite(ys)), .999) * 1.05), xm = Math.max(2, QS.quantile(QS.sortNum(QS.finite(Array.from(xs, Math.abs))), .999) * 1.05);
  const zk = `pvol:${which}:${s.num}:${s.den}`, Z = zoomOf(zk), xr = Z ? Z.xr : [-xm, xm], yr = Z ? Z.yr : [0, ymax];
  const fr = QC_.scatter(el, W, PH(330), xs, ys, { xl: `log2 fold change (${esc(s.num)} / ${esc(s.den)})`, yl: "-log10 p", xr, yr, color: i => cl[i], alpha: .7, r: 1.8,
    lines: [{ pts: [[-xm, -Math.log10(x.params.stats.p)], [xm, -Math.log10(x.params.stats.p)]], color: "#c00", dash: "4 3", width: 1 }, { pts: [[lfc, 0], [lfc, ymax]], color: "#c00", dash: "4 3", width: 1 }, { pts: [[-lfc, 0], [-lfc, ymax]], color: "#c00", dash: "4 3", width: 1 }] });
  boxZoom(el.querySelector(".scat"), fr, zk, xr, yr, () => {});
  el.insertAdjacentHTML("beforeend", `<div class="plotnote"><b style="color:#2e9d2e">${s.upA + s.downA}</b> significant after BH · <b style="color:#b38f00">${s.up + s.down}</b> on raw p (${s.up} up, ${s.down} down) · ${s.tested.toLocaleString()} ${ROW.many} tested (missing factor ≥ ${x.params.stats.mf})${zoomNote(zk)}</div>`);
}
/* compare every method of one step (other settings as they are now), in the second worker */
/* the Factors from window: rules to leave precursors out, rules to use only some; a word search ticks only the added material */
function normDialog(keep = {}) {
  const n = pdraft().norm, R = { exclude: n.exclude || [], include: n.include || [] }, ps = protStats(), M = normMask(n), ptm = ptmRun();
  const rowsOf = rule => R[rule].map((e, k) => { const bad = badPattern(e);
    return `<div style="display:flex;gap:6px;align-items:center;margin:3px 0"><select data-nr="${rule}:${k}:field">${Object.entries(NORM_FIELDS).map(([f, l]) => `<option value="${f}" ${f === e.field ? "selected" : ""}>${esc(l)}</option>`).join("")}</select>
      ${e.field === "contam" ? `<span class="ev" style="flex:1">${CONTAM.size} protein groups (View → Contaminant List)</span>` : `<input data-nr="${rule}:${k}:pattern" value="${esc(e.pattern)}" style="flex:1;font-family:monospace" placeholder="text or regular expression, not case sensitive">`}
      ${e.label ? `<span class="ev">${esc(e.label)}</span>` : ""}<button class="btn" data-nrdel="${rule}:${k}" title="Remove this rule">×</button></div>${bad ? `<div style="color:#c0392b;margin-left:4px">Not a valid pattern: ${esc(bad)}</div>` : ""}`; }).join("") || `<p class="ev" style="margin:3px 0">none</p>`;
  // preview: proteins left out (or, with use-only rules, the proteins used)
  const usedP = new Int32Array(P.length), allP = ps.np; let used = 0;
  if (M) for (let i = 0; i < N; i++) if (M[i]) { used++; usedP[PR.p[i]]++; }
  const inc = normRules(n).include.length, list = !M ? [] : P.map((q, i) => i).filter(i => inc ? usedP[i] > 0 : usedP[i] < allP[i]).sort((a, b) => ps.rank[a] - ps.rank[b]);
  const ptab = (ids, cols) => `<table class="grid" style="width:100%"><tr><th>Gene</th><th>Protein group</th><th>Description</th><th>Organism</th><th>Added material?</th>${cols}</tr>${ids.slice(0, 150).map(i => `<tr><td>${esc(P[i].gene)}</td><td>${esc(P[i].g)}</td><td>${esc(P[i].desc)}</td><td>${esc(P[i].org)}</td><td class="ev">${esc(addedWhy(i) || "no: the sample's own")}</td><td class="num">${inc ? usedP[i] : allP[i] - usedP[i]} of ${allP[i]}</td></tr>`).join("")}</table>${ids.length > 150 ? `<p class="ev">… and ${ids.length - 150} more</p>` : ""}`;
  // word search
  const q = (keep.q || "").trim().toLowerCase();
  const found = q.length < 2 ? [] : P.map((x, i) => i).filter(i => `${P[i].gene} ${P[i].g} ${P[i].n} ${P[i].desc} ${P[i].org}`.toLowerCase().includes(q)).sort((a, b) => (!!addedWhy(b) - !!addedWhy(a)) || ps.rank[a] - ps.rank[b]).slice(0, 60);
  const ftab = found.length ? `<table class="grid" style="width:100%;margin-top:4px"><tr><th></th><th>Gene</th><th>Protein group</th><th>Description</th><th>Organism</th><th>Added material?</th><th>Precursors</th></tr>${found.map(i => `<tr><td><input type="checkbox" data-nf="${i}" ${addedWhy(i) ? "checked" : ""}></td><td>${esc(P[i].gene)}</td><td>${esc(P[i].g)}</td><td>${esc(P[i].desc)}</td><td>${esc(P[i].org)}</td><td class="ev">${esc(addedWhy(i) || "no: the sample's own")}</td><td class="num">${allP[i]}</td></tr>`).join("")}</table>
      <div class="acts" style="margin:6px 0"><button class="btn" data-nfadd="exclude">Leave out the ticked proteins</button> <button class="btn" data-nfadd="include">Use only the ticked proteins</button>
      <span class="ev">Ticked to start: the added material (contaminant list and spike-ins). The sample's own proteins that share the word are not ticked.</span></div>`
    : q.length >= 2 ? `<p class="ev">No protein matches “${esc(q)}”.</p>` : "";
  modal("Normalization: the precursors used to calculate the factors", `<div style="max-width:1150px">
    <p>The factors are calculated from these precursors and then applied to <b>all</b> precursors. Leave out what was added to the samples and
      does not follow the sample amount (digestion trypsin, keratins from handling, spike-ins whose amount varies by design). In an enrichment run
      (phospho, ubiquitin) use only the precursors that carry the enriched modification.${ptm ? ` <b>This looks like a ${esc(ptm.name)} run</b>: ${ptm.n.toLocaleString()} of ${N.toLocaleString()} precursors carry it.` : ""}</p>
    <div style="padding:8px 10px;background:#f6f8fb;border:1px solid #dde;margin:8px 0">
      <b>Find proteins by a word</b> (gene, accession, name, description, organism):
      <input id="nfq" value="${esc(keep.q || "")}" placeholder="e.g. casein, keratin, trypsin, ADH" style="width:280px"> ${ftab}</div>
    <div><div style="margin-bottom:8px"><b>Leave out</b> the precursors that match any of these
      <button class="btn" data-nradd="exclude" style="margin-left:6px">+ Rule</button>${rowsOf("exclude")}</div>
      <div style="flex:1"><b>Use only</b> the precursors that match any of these
      <button class="btn" data-nradd="include" style="margin-left:6px">+ Rule</button>${rowsOf("include")}</div></div>
    <div style="margin:8px 0"><b>Ready-made rules:</b> ${NORM_PRESETS.map((x, k) => `<button class="btn" data-npre="${k}" style="margin:2px">${x.rule === "exclude" ? "Leave out" : "Use only"}: ${esc(x.label)}</button>`).join("")}
      ${ptm ? `<button class="btn" data-nptm="1" style="margin:2px">Use only: ${esc(ptm.name)} precursors</button>` : ""}
      <button class="btn" data-nclear="1" style="margin:2px">Use all precursors</button></div>
    <div class="yellowbox small"><b>Used for the factors:</b> ${M ? `${used.toLocaleString()} of ${N.toLocaleString()} precursors (before filtering)` : `all ${N.toLocaleString()} precursors`}.
      ${M && used < 20 ? `<b style="color:#c0392b">Fewer than 20 precursors: the chain would fall back to all precursors.</b>` : ""}</div>
    ${M ? `<details ${list.length <= 40 ? "open" : ""}><summary><b>${inc ? "Proteins used" : "Proteins left out"}</b> (${list.length.toLocaleString()})</summary>${ptab(list, `<th>${inc ? "Precursors used" : "Precursors left out"}</th>`)}</details>` : ""}
    <div class="acts" style="margin-top:8px"><button class="btn primary" id="ndok">OK</button> <span class="ev">Nothing is recomputed until you press <b>Apply</b>.</span></div></div>`);
  $(".modal-box").style.width = "min(1250px, 96vw)";
  const edit = fn => { editProc(d => { d.norm.exclude = d.norm.exclude || []; d.norm.include = d.norm.include || []; fn(d.norm); stampNorm(d); }); normDialog({ q: $("#nfq")?.value }); };
  $("#nfq").oninput = () => { clearTimeout(normDialog.t); normDialog.t = setTimeout(() => { const v = $("#nfq").value; normDialog({ q: v }); const el = $("#nfq"); el.focus(); el.setSelectionRange(v.length, v.length); }, 250); };
  $$("#modal-body [data-nr]").forEach(el => el.onchange = () => { const [rule, k, f] = el.dataset.nr.split(":"); edit(x => { x[rule][+k][f] = el.value; if (f !== "label") delete x[rule][+k].label; }); });
  $$("#modal-body [data-nrdel]").forEach(el => el.onclick = () => { const [rule, k] = el.dataset.nrdel.split(":"); edit(x => x[rule].splice(+k, 1)); });
  $$("#modal-body [data-nradd]").forEach(el => el.onclick = () => edit(x => x[el.dataset.nradd].push({ field: "description", pattern: "" })));
  $$("#modal-body [data-npre]").forEach(el => el.onclick = () => { const pr = NORM_PRESETS[+el.dataset.npre];
    edit(x => { if (!x[pr.rule].some(e => e.field === pr.field && e.pattern === pr.pattern)) x[pr.rule].push({ field: pr.field, pattern: pr.pattern, label: pr.label.split(":")[0].split(" (")[0] }); }); });
  $$("#modal-body [data-nptm]").forEach(el => el.onclick = () => edit(x => { if (!x.include.some(e => e.field === "modification")) x.include.push({ field: "modification", pattern: ptm.pattern, label: `${ptm.name} precursors` }); }));
  $$("#modal-body [data-nclear]").forEach(el => el.onclick = () => edit(x => { x.exclude = []; x.include = []; }));
  $$("#modal-body [data-nfadd]").forEach(el => el.onclick = () => {
    const ids = $$("#modal-body [data-nf]").filter(c => c.checked).map(c => +c.dataset.nf); if (!ids.length) return;
    const accs = [...new Set(ids.flatMap(i => P[i].g.split(";")))].map(a => a.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"));
    const word = ($("#nfq").value || "").trim();
    edit(x => x[el.dataset.nfadd].push({ field: "accession", pattern: `(^|;)(${accs.join("|")})(;|$)`, label: `${word ? `“${word}”: ` : ""}${ids.length} protein group${ids.length > 1 ? "s" : ""} (${ids.slice(0, 4).map(i => P[i].gene || P[i].acc).join(", ")}${ids.length > 4 ? ", …" : ""})` })); });
  $("#ndok").onclick = () => $("#modal").classList.add("hidden");
}

function benchTable(step, names) {
  const b = PROC.benchRes[step];
  if (!b) return card("Compare all methods", `<div class="plotnote">Runs the whole chain once per method with your other settings and lists the effect on the final results. <button class="btn" data-act="bench:${step}">Compare all methods</button></div>`, "", null);
  const gs = INPUT.groups.map(g => g.name), cur = st.proc[step === "norm" ? "norm" : step].method;
  let t = `<table class="dm" style="margin:6px 10px"><tr><th class="l">Method</th>${gs.map(g => `<th style="color:${grp(g).color}">CV ${esc(g)}</th>`).join("")}<th>Up / Down</th><th>BH sig.</th><th>Separation</th><th>Casein error</th><th>ADH CV</th><th>Time</th><th></th></tr>`;
  Object.keys(names).forEach(mk => {
    const x = b[mk]; if (!x) { t += `<tr><td class="l">${esc(names[mk])}</td><td colspan="${gs.length + 6}" class="ev">${PROC.benchBusy === step ? "waiting…" : ""}</td><td></td></tr>`; return; }
    const M = x.metrics; t += `<tr ${mk === cur ? `style="background:#e6f0fb"` : ""}><td class="l">${esc(names[mk])}${mk === cur ? " <b>(current)</b>" : ""}</td>${gs.map(g => `<td>${fmt(M.cv[g], 1)}%</td>`).join("")}<td>${M.up} / ${M.down}</td><td>${M.sigBH}</td><td>${fmt(M.sil, 2)}</td><td>${M.spikeErr === M.spikeErr ? fmt(M.spikeErr, 2) : "–"}</td><td>${M.adhCV === M.adhCV ? fmt(M.adhCV, 1) + "%" : "–"}</td><td class="ev">${fmt(x.ms / 1000, 1)} s</td>
      <td>${mk === cur ? "" : `<button class="btn" data-act="use:${step}:${mk}">Use</button>`}</td></tr>`;
  });
  return card(`Compare all methods (${step === "norm" ? "normalization" : step === "impute" ? "imputation" : "rollup"})`, t + `</table><div class="plotnote">Each row is the full chain with only this step changed. Lower CVs are more precise, but a method that shrinks fold changes also lowers CVs (the benchmarks found this for vsn); look at the spike-in error and the calls too.</div>`, "", null);
}
let benchQueue = [];
function benchStart(step) {
  const names = step === "norm" ? NORMS : step === "impute" ? IMP_OPTS : ROLL_OPTS;
  PROC.benchRes[step] = {}; PROC.benchBusy = step;
  benchQueue = Object.keys(names).filter(mk => ENGINE || !(R_ONLY[step + ".method"] || []).includes(mk))
    .map(mk => { const P2 = JSON.parse(JSON.stringify(st.proc)); P2[step].method = mk; coupleLimpa(P2, step); return { step, mk, P: P2, t0: 0 }; });
  benchNext(); render();
}
function benchNext() {
  const j = benchQueue[0]; if (!j) { PROC.benchBusy = null; if (st.view === "process") render(); return; }
  j.t0 = performance.now();
  if (PROC.bench) PROC.bench.postMessage({ type: "run", id: ++PROC.id, tag: "bench", params: j.P });
  else setTimeout(() => onBench({ data: { type: "result", res: QP.run(INPUT, j.P) } }), 0);
}
function onBench(e) {
  const j = benchQueue.shift(); if (!j) return;
  if (e.data.type === "result") { const r = e.data.res; r.metrics = metricsOf(r); PROC.benchRes[j.step][j.mk] = { metrics: r.metrics, ms: performance.now() - j.t0 }; }
  if (st.view === "process") render();
  benchNext();
}
function savedBanner() {
  if (!SAVED) return "";
  const s = SAVED.meta, p = s.params, eng = s.engine ? `R ${s.engine.r}, limma ${s.engine.packages.limma}, limpa ${s.engine.packages.limpa}` : "R";
  const what = `${esc(NORMS[p.norm.method])} · ${esc(IMPS[p.impute.method])} · ${esc(ROLLS[p.rollup.method])} · ${esc(TESTS[p.stats.test] || p.stats.test)}`;
  if (PROC.readOnly) return `<div class="yellowbox small"><b>Saved results</b>, computed by the R engine (${esc(eng)}) on ${esc(s.time)}: ${what}.
    This file was opened without the engine: the processing (filter to roll up) is the saved R result and read-only. Comparisons, the test and the cutoffs can still be changed; the statistics are then recomputed in the browser${SAVED.res.prot.se ? " (dpcDE ported from limpa and checked against R)" : ""}.
    <button class="btn" data-act="saved-explore">Try other processing settings in the browser</button></div>`;
  return `<div class="yellowbox small"><b>Saved in this file</b> on ${esc(s.time)}: ${what}.${sameAsSaved() ? " These are the current settings." : ` <button class="btn" data-act="saved-restore">${ENGINE ? "Restore the saved settings" : "Back to the saved results"}</button>`}</div>`;
}
async function saveMyDefaults() {
  const d = JSON.parse(JSON.stringify(pdraft())); delete d.stats.num; delete d.stats.den; delete d.stats.comps; delete d.norm.subset; delete d.filter.cvGroup;   // the comparison and the CV group belong to the experiment
  if (!ENGINE) { UDEF = { ...(UDEF || {}), proc: d, saved: new Date().toLocaleString() }; localStorage.setItem("quantview:defaults", JSON.stringify(UDEF));
    $("#statusbar").textContent = "Saved these settings as your defaults in this browser (with the QuantView engine they are saved for your computer account)."; render(); return; }
  $("#statusbar").textContent = "Saving your defaults" + (PROC.busy ? " (after the calculation that is running)…" : "…");
  try {
    const r = await fetch("api/defaults", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ set: { proc: d } }) });
    const j = await r.json(); if (!r.ok) throw new Error(j.error || r.statusText);
    UDEF = j.defaults; $("#statusbar").textContent = `Saved these settings as your defaults (${j.path}). New experiments start with them.`; render();
  } catch (e) { $("#statusbar").textContent = "Could not save your defaults: " + e.message; }
}
async function saveResults() {
  if (!ENGINE) { $("#statusbar").textContent = "Saving results into the file needs the R engine: open it with python3 -m quantview serve."; return; }
  if (!PROC.res || PROC.busy || !INPUT) { $("#statusbar").textContent = "Wait until the chain has finished, then save."; return; }
  const state = { design: st.design, qthr: st.qthr, contam: st.contam, stage: st.stage, sig: PROC.sig, accepted: st.accepted };
  $("#statusbar").textContent = "Saving the results into the file…";
  try {
    const res = await fetch("api/save", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ id: INPUT.id, params: st.proc, state }) });
    const j = await res.json(); if (!res.ok) throw new Error(j.error || res.statusText);
    SAVED = { meta: { time: j.time, engine: ENGINE, params: JSON.parse(JSON.stringify(st.proc)), state }, res: PROC.res };
    st.savedSeen = j.time; persist(); render();
    $("#statusbar").textContent = `Saved the results into ${j.file} (${(j.size / 1e6).toFixed(1)} MB) at ${j.time}. Anyone who opens the file sees them, also without the engine.`;
  } catch (e) { $("#statusbar").textContent = "Could not save: " + e.message + (/not loaded/.test(e.message) ? " (the engine was restarted: change any setting, then save again)" : ""); }
}
function procAction(a) {
  if (a.startsWith("fset:")) { filterDialog(a.slice(5)); return true; }
  if (a === "p-apply") { applyProc(); return true; }
  if (a.startsWith("p-accept:")) { acceptStep(a.slice(9)); return true; }
  if (a === "nsub") { normDialog(); return true; }
  if (a === "p-usedef") { editProc(d => { const D0 = defaultProc(); for (const k of ["filter", "norm", "impute", "rollup"]) d[k] = D0[k]; Object.assign(d.stats, { ...D0.stats, num: d.stats.num, den: d.stats.den }); });
    if (!ENGINE) { dropROnly(); persist(); render(); } return true; }
  if (a === "p-savedef") { saveMyDefaults(); return true; }
  if (a === "p-discard") { st.pdraft = null; persist(); render(); return true; }
  if (a === "f-alloff") { editFilter(f => Object.assign(f, filterOff(), { cvGroup: f.cvGroup })); return true; }

  if (a === "save-results") { saveResults(); return true; }
  if (a === "pub-session") { download(`${D.meta.name}_session.json`, JSON.stringify(sessionData(), null, 1), "application/json"); return true; }
  if (a === "new-experiment") {
    if (ENGINE && ENGINE.start) location.href = "new";
    else $("#statusbar").textContent = "New Experiment needs the QuantView engine: in a terminal, run  python3 -m quantview start";
    return true; }
  if (a === "saved-explore") { PROC.readOnly = false; dropROnly(); persist(); procRun(); render(); return true; }
  if (a === "saved-restore") { st.proc = JSON.parse(JSON.stringify(SAVED.meta.params)); st.pdraft = null; persist();
    if (!ENGINE && PROC.sig === SAVED.meta.state.sig) { PROC.readOnly = true; PROC.res = savedResult(); } else procRun(); render(); return true; }
  if (a === "pin") { if (!PROC.res) return; PROC.pin = { params: JSON.parse(JSON.stringify(st.proc)), res: PROC.res }; render(); return true; }
  if (a === "unpin") { PROC.pin = null; render(); return true; }
  if (a === "restoreA") { if (!PROC.pin) return; st.proc = JSON.parse(JSON.stringify(PROC.pin.params)); st.pdraft = null; persist(); procRun(); render(); return true; }
  if (a === "proc-reset") { st.proc = defaultProc(); st.pdraft = null; persist(); procRun(); render(); return true; }
  if (a.startsWith("bench:")) { benchStart(a.slice(6)); return true; }
  if (a.startsWith("use:")) { const [, step, mk] = a.split(":"); editProc(d => { d[step].method = mk; coupleLimpa(d, step); }); return true; }
}


/* ---------- exports, help ---------- */
function download(name, text) { const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], { type: "text/csv" })); a.download = name; a.click(); }
const csv = v => /[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : String(v ?? "");
function exportMatrix() {
  const head = st.level === "protein" ? ["Accession", "Gene", "Description", "Organism", "Flag"] : st.level === "peptide" ? ["Sequence"] : ["Precursor", "Sequence", "Protein"];
  const lines = [head.concat(C.inc.map(j => sLabel(j) + " log2")).map(csv).join(",")];
  for (const i of C.R) {
    const a = st.level === "protein" ? [P[i].acc, P[i].gene, P[i].desc, P[i].org, CONTAM.has(i) ? "contaminant" : P[i].flag] : st.level === "peptide" ? [PR.seqs[i]] : [featName("precursor", i), PR.seqs[PR.s[i]], P[PR.p[i]].acc];
    lines.push(a.concat(C.inc.map(j => { const v = C.M[i * m + j]; return v === v ? v.toFixed(4) : ""; })).map(csv).join(","));
  }
  download(`${D.meta.name}_${st.level}_raw.csv`, lines.join("\n"));
}
function exportDesign() {
  const lines = [["Label", "Group", "ID", "Run", "Report column", "QC Spike Level", "Included"].join(",")];
  st.design.samples.forEach((s, j) => lines.push([s.label, s.group, S[j].id, S[j].run, S[j].col + 1, S[j].spike ?? "", s.include ? "yes" : "no"].map(csv).join(",")));
  download(`${D.meta.name}_design.csv`, lines.join("\n"));
}
function helpDialog() {
  modal("QuantView Help", `<h3>Workflow</h3><dl>
  <dt>Load Data</dt><dd>What was read and detected, with a check or a warning for each part, and the recommended settings to approve.</dd>
  <dt>Organize</dt><dd>Drag samples between groups, rename groups, pick colours, leave samples out; the design matrix shows which comparisons are possible.</dd>
  <dt>QC</dt><dd>Counts, intensity distributions, correlation, CVs, PCA, missing values, spike-ins and retention time for the raw data.</dd>
  <dt>Process · Compare · Publish</dt><dd>Coming next: the processing chain with live effects, the statistics, and the report.</dd></dl>
  <h3>Toolbar</h3><dl><dt>Level</dt><dd>Protein groups, peptides or precursors: every view switches.</dd><dt>Precursor q</dt><dd>Precursors count in a sample only at or below this q-value.</dd></dl>
  <p>Hover any bar, box, point or cell for its values. Processing runs in the R engine when this page is opened from it (<code>python3 -m quantview serve</code>); opened as a file, the same chain runs in the browser without vsn and limpa. <b>Save results into the file</b> (Process, or the File menu; engine only) writes the results, their settings and the design into this file: opened without the engine, it shows those R results read-only. Your groups and settings are kept in this browser.</p>`);
}
function glossaryDialog() {
  modal("Terminology", `<dl><dt>Precursor</dt><dd>One peptide form (sequence + modifications + charge) that the instrument measured.</dd>
  <dt>Protein group</dt><dd>Proteins that the identified peptides cannot tell apart; reported together.</dd>
  <dt>SPQC</dt><dd>Study pool QC: a pool of all samples injected several times; its spread measures technical precision.</dd>
  <dt>CV</dt><dd>Coefficient of variation: standard deviation divided by the mean, in %.</dd>
  <dt>q-value</dt><dd>The false discovery rate at which an identification is accepted.</dd>
  <dt>MNAR</dt><dd>Missing not at random: missing because the signal was below detection.</dd></dl>`);
}
function aboutDialog() { modal("About QuantView", `<p>QuantView ${esc(D.meta.version)} · built ${esc(D.meta.built)} from ${esc(D.meta.report)}.</p><p>A Scaffold-style viewer for quantitative DIA proteomics, Duke Proteomics.</p>`); }

/*COMPARE*/
/*PATHWAY*/
/*PHOSPHO*/
/*PUBLISH*/
window.addEventListener("resize", () => { clearTimeout(window._rs); window._rs = setTimeout(render, 150); });
recalc();
show(st.view);
})();
