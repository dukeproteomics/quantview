/* ---------- Phospho (user, 2026-12-10: "build the phospho step like DPDP"). DPDP's Step 12 (chosen with the user on 2026-11-13), run
   by the R engine (engine/phospho.R, copied from the DPDP pipeline): the phosphopeptides of the applied chain (summed precursors, or
   limpa), tested with the applied Compare settings (only phosphopeptides, as DPDP's PTM rule), then for each comparison the Up and
   the Down sites against the tested sites: Kinase Library kinase enrichment (Ser/Thr and Tyr), enrichment logos, motif-x motifs,
   and the sites with their 15-residue windows and top kinases. QuantView adds: the site volcano, a kinase's predicted substrates
   (click a kinase), the site view (its phosphopeptides against the protein), an overview across comparisons, Excel sheets and the
   methods text. Only UniProt accessions leave the computer (sequences); the Kinase Library runs locally. The result is saved beside
   the file and inside it (block qn-phospho). Spliced into viewer.js by build.py at the PHOSPHO marker. ---------- */
const PH_TABS = [["kin", "Kinases"], ["sites", "Sites"], ["logo", "Logo"], ["motifs", "Motifs"], ["over", "Overview"]];
const PH_FAM = ["#2a78d6", "#e8743b", "#19a979", "#ed4a7b", "#945ecf", "#13a4b4", "#525df4", "#bf399e", "#6c8893", "#ee6868", "#a8a032", "#7d5c3e"];
var PHR = null, PHJ = null, phPoll = null;
if ($("#qn-phospho")) try { PHR = JSON.parse(new TextDecoder().decode(await inflate("qn-phospho", "deflate"))); } catch (e) { console.error("phospho block could not be read", e); }
if (ENGINE && PR.site) try { const j = await (await fetch("api/phospho", { cache: "no-store" })).json(); PHJ = j;
  if (!j.running && j.made && (!PHR || !PHR.made || j.made.slice(0, 16) >= PHR.made.slice(0, 16))) { const t = await fetch("api/phospho?result=1", { cache: "no-store" }); if (t.ok) PHR = await t.json(); }
  if (j.running) phWatch(); } catch (e) { }

/* the phosphopeptides of the file: protein group + modified sequence (DPDP's peptide key); per site the highest localization
   probability over the runs and the precursors, the peptide localized when every site reaches the cutoff (DPDP Local2 = "Y") */
let PHPEP = null;
function phPeps() {
  if (PHPEP) return PHPEP;
  const pk = new Int32Array(N).fill(-1), key = new Map(), peps = { pi: [], mod: [], site: [], loc: [], acc: [], gene: [] }, lp = [];
  for (let i = 0; i < N; i++) { const md = PR.mod[i]; if (!md || !/\[Phospho/.test(md)) continue;
    const kk = PR.p[i] + "|" + md; let k = key.get(kk);
    if (k == null) { k = peps.pi.length; key.set(kk, k); const q = P[PR.p[i]];
      peps.pi.push(PR.p[i]); peps.mod.push(md); peps.site.push(PR.site[i] || ""); peps.acc.push(String(q.acc || q.g || "").split(/[;,]/)[0]); peps.gene.push(q.gene || ""); lp.push((PR.lp[i] || []).slice()); }
    else { const a = lp[k], b = PR.lp[i] || []; for (let t = 0; t < b.length; t++) a[t] = Math.max(a[t] ?? 0, b[t]); if (!peps.site[k] && PR.site[i]) peps.site[k] = PR.site[i]; }
    pk[i] = k; }
  peps.loc = lp.map(a => a.length ? Math.min(...a) : 0);
  return (PHPEP = { pk, peps });
}
const phDefaults = () => ({ localized: true, locMin: 0.75, hits: "calls", pType: "adjusted", pCut: 0.05, fcCut: 1.5, klRank: 15, klFdr: 0.1, motifMin: 20, motifSig: 1e-6 });
const phS = () => ({ ...phDefaults(), ...(st.ph || {}) });
const phSig = () => JSON.stringify([st.proc.filter, st.proc.norm, st.proc.impute, st.proc.rollup, st.proc.stats]);

function phWatch() {
  clearTimeout(phPoll);
  phPoll = setTimeout(async () => {
    try { const j = await (await fetch("api/phospho", { cache: "no-store" })).json(); PHJ = j;
      if (j.running) { const el = $("#phprog"); if (el) el.innerHTML = phProgress(j); else if (st.view === "phospho") render(); phWatch(); return; }
      if (!j.error) { const t = await fetch("api/phospho?result=1", { cache: "no-store" }); if (t.ok) { PHR = await t.json(); st.phKin = null; st.phSite = null; } }
      if (st.view === "phospho" || st.view === "publish") render();
    } catch (e) { phWatch(); }
  }, 2000);
}
const phProgress = j => `<div class="small"><b>Running</b> (${j.seconds ?? 0} s) <span class="ev">· a few minutes (UniProt the first time, then the Kinase Library); you can keep working</span></div>
  <pre class="small" style="max-height:150px;overflow:auto;background:#f6f6f6;padding:4px;margin:4px 0;white-space:pre-wrap">${esc(PA(j.progress).slice(-8).join("\n"))}</pre>`;

async function phRun() {
  const comps = (st.proc.stats.comps || []).filter((cp, k) => PROC.res?.comps?.[k]);
  if (!comps.length) { alert("Apply at least one comparison in Compare first."); return; }
  const { pk, peps } = phPeps(), s = phS();
  const q = { id: INPUT.id, params: st.proc, settings: { ...s, sig: phSig() }, pk: Array.from(pk), peps,
    comps: comps.map(cp => ({ name: compName(cp), num: [].concat(cp.num), den: [].concat(cp.den) })) };
  const res = await fetch("api/phospho", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(q) });
  const j = await res.json(); if (!res.ok) { alert("Phospho: " + (j.error || res.status)); return; }
  PHJ = { running: true, progress: ["Starting"], seconds: 0 }; render(); phWatch();
}

/* ---------- the view ---------- */
function renderPhospho() {
  const v = $("#view-phospho"); if (!INPUT) procInit();
  const r = PROC.res, s = phS(), comps = st.proc.stats.comps || [], running = !!PHJ?.running, has = !!PR.site;
  if (!PH_TABS.some(t => t[0] === st.phTab)) st.phTab = "kin";
  const nComp = comps.filter((cp, k) => r?.comps?.[k]).length;
  const ck = (k, l, tip) => `<label style="display:block;margin:2px 0" ${tip ? `data-tip="${esc(tip)}"` : ""}><input type="checkbox" data-ph="${k}" ${s[k] ? "checked" : ""}> ${l}</label>`;
  const nm = (k, step, w = 70) => `<input type="number" data-ph="${k}" value="${s[k]}" step="${step}" style="width:${w}px">`;
  const sl = (k, opts) => `<select data-ph="${k}">${opts.map(([a, b]) => `<option value="${a}" ${String(s[k]) === String(a) ? "selected" : ""}>${b}</option>`).join("")}</select>`;
  const sec = (t, note, body) => `<div style="border-top:1px solid #ddd;margin-top:6px;padding-top:4px"><b>${t}</b>${note ? `<div class="ev small" style="margin:2px 0">${note}</div>` : ""}${body}</div>`;
  let info = "";
  if (has) { const { peps } = phPeps(), nl = peps.loc.filter(x => x >= s.locMin).length;
    info = `${peps.pi.length.toLocaleString()} phosphopeptides in the file; ${nl.toLocaleString()} localized at ≥ ${s.locMin}.`; }
  const stale = PHR && PHR.settings?.sig && PHR.settings.sig !== phSig();
  const left = `<div class="pane" style="width:360px"><div class="pane-title">Phospho <span class="ev">kinases, logos, motifs; Up and Down separately</span></div>
    <div class="pane-body small">
      ${!has ? `<div class="yellowbox small">This file has no phospho sites (Spectronaut's EG.PTMProbabilities [Phospho (STY)] and EG.ProteinPTMLocations columns). Phospho runs need a phospho search report; rebuild the file if it was made before the Phospho view existed.</div>` : ""}
      ${sec("Phosphopeptides", "Each phosphopeptide (protein group + modified sequence) from the applied processing: its precursors summed (limpa's DPC-Quant when the rollup is limpa), and only phosphopeptides tested, with the Compare test and cutoffs (DPDP's peptide output for PTM runs).", `<div class="ev">${info}</div>`)}
      ${sec("Sites", "Every site of the tested phosphopeptides, one row per site; a site on several peptides takes the most significant one. Windows of 15 residues from UniProt (first accession of the group).",
        ck("localized", "Localized sites only", "Only phosphopeptides whose every site reaches the localization cutoff (highest EG.PTMProbabilities over the runs and precursors; DPDP Local2 = Y).") +
        `<div class="fgrid"><label>Localization ≥</label><span>${nm("locMin", 0.05)}</span><label>Which sites are hits</label><span>${sl("hits", [["calls", "the Compare calls"], ["custom", "custom cutoffs"]])}</span>
        ${s.hits === "custom" ? `<label>p</label><span>${sl("pType", [["adjusted", "BH-adjusted"], ["raw", "raw"]])} ≤ ${nm("pCut", "any")}</span><label>Fold change ≥</label><span>${nm("fcCut", "any")}</span>` : ""}</div>`)}
      ${sec("Kinase Library", "Johnson et al., Nature 2023 (303 Ser/Thr kinases); Yaron-Barir et al., Nature 2024 (Tyr kinases). Fisher's exact test (BH) of each kinase's predicted substrates in the Up and the Down sites against the unchanged sites. Human kinase specificities: for other organisms read them as motif classes (proline-directed CDK / MAPK, basophilic PKA / AKT, acidophilic CK2).",
        `<div class="fgrid"><label>Top kinases per site</label><span>${nm("klRank", 1)} <span class="ev">percentile rank (the authors' method)</span></span><label>FDR for the tables</label><span>${nm("klFdr", "any")}</span></div>`)}
      ${sec("motif-x", "Schwartz & Gygi 2005 (re-implemented): Up or Down against the tested sites, one central residue at a time.",
        `<div class="fgrid"><label>Minimum occurrences</label><span>${nm("motifMin", 1)}</span><label>Significance</label><span>${nm("motifSig", "any", 90)}</span></div>`)}
      <div class="acts" style="margin-top:8px"><button class="btn primary" data-phact="run" ${!ENGINE || running || !nComp || !has ? "disabled" : ""}>${PHR ? "Run again" : "Run"} (${nComp} comparison${nComp === 1 ? "" : "s"})</button>
        <button class="btn" data-phact="defaults" ${running ? "disabled" : ""}>Defaults</button>${running ? ` <button class="btn" data-phact="stop">Stop</button>` : ""}</div>
      ${!ENGINE ? `<div class="yellowbox small" style="margin-top:6px">Needs the R engine (<code>python3 -m quantview serve</code>); the file shows the last saved result.</div>` : ""}
      ${has && !nComp ? `<div class="yellowbox small" style="margin-top:6px">Apply a comparison in Compare first.</div>` : ""}
      <div id="phprog">${running ? phProgress(PHJ) : PHJ?.error ? `<div class="yellowbox small" style="margin-top:6px"><b>The last run failed:</b> ${esc(PHJ.error)}</div>` : ""}</div>
      ${PHR ? `<div class="ev small" style="margin-top:6px">Result: ${esc(PHR.made)} · kinase-library ${esc(PHR.kinase_library?.version)} · ${PHR.n_peptides?.toLocaleString()} phosphopeptides (${PHR.rollup === "limpa" ? "limpa DPC-Quant" : "summed precursors"}) · windows for ${PHR.windows?.with_window?.toLocaleString()} of ${PHR.windows?.sites?.toLocaleString()} sites</div>` : ""}
      ${stale ? `<div class="yellowbox small" style="margin-top:6px">The processing or the comparisons changed since this result was made: run it again.</div>` : ""}
      <div class="ev small" style="margin-top:6px">Only the UniProt accessions are sent to rest.uniprot.org (sequences, kept on this computer); the Kinase Library runs locally.</div>
    </div></div>`;
  const pc = PHR ? PA(PHR.comps) : [];
  if (!(st.phComp >= 0 && st.phComp < pc.length)) st.phComp = 0;
  const dir = st.phDir === "down" ? "down" : "up", kt = st.phKt === "tyrosine" ? "tyrosine" : "ser_thr";
  const seg = (id, val, opts) => `<span class="phseg" id="${id}">${opts.map(([k, l]) => `<button class="btn ${k === val ? "primary" : ""}" data-v="${k}" style="padding:2px 10px">${l}</button>`).join("")}</span>`;
  const ctl = (st.phTab === "kin" || st.phTab === "logo" || st.phTab === "motifs" ? seg("phdir", dir, [["up", "Up"], ["down", "Down"]]) : "") + (st.phTab === "kin" ? seg("phkt", kt, [["ser_thr", "Ser/Thr"], ["tyrosine", "Tyr"]]) : "");
  const csel = pc.length > 1 ? `<select id="phcomp">${pc.map((c, k) => `<option value="${k}" ${k === st.phComp ? "selected" : ""}>${esc(c.name)}</option>`).join("")}</select>` : pc.length ? `<span style="padding:4px 8px"><b>${esc(pc[0].name)}</b></span>` : "";
  v.innerHTML = `<div class="split-h grow">${left}
    <div class="pane grow"><div class="tabs">${PH_TABS.map(([k, l]) => `<div class="tab ${k === st.phTab ? "active" : ""}" data-phtab="${k}">${l}</div>`).join("")}<span style="margin-left:auto;display:flex;gap:8px;align-items:center">${ctl}${csel}</span></div>
      <div class="tabbody"><div class="plots" id="phbody" style="display:block"></div></div></div></div>`;
  $$("[data-ph]", v).forEach(el => el.onchange = () => { const k = el.dataset.ph;
    st.ph = { ...(st.ph || {}), [k]: el.type === "checkbox" ? el.checked : el.type === "number" ? +el.value : el.value }; persist(); render(); });
  $$("[data-phact]", v).forEach(b => b.onclick = async () => { const a = b.dataset.phact;
    if (a === "run") phRun();
    else if (a === "stop") { await fetch("api/phospho", { method: "POST", headers: { "Content-Type": "application/json" }, body: '{"cancel":true}' }); PHJ = { running: false, error: "stopped by the analyst" }; render(); }
    else { st.ph = {}; persist(); render(); } });
  $$("[data-phtab]", v).forEach(t => t.onclick = () => { st.phTab = t.dataset.phtab; persist(); render(); });
  $$("#phdir button", v).forEach(b => b.onclick = () => { st.phDir = b.dataset.v; st.phKin = null; persist(); render(); });
  $$("#phkt button", v).forEach(b => b.onclick = () => { st.phKt = b.dataset.v; st.phKin = null; persist(); render(); });
  if ($("#phcomp")) $("#phcomp").onchange = e => { st.phComp = +e.target.value; st.phKin = null; st.phSite = null; persist(); render(); };
  let box = $("#phbody");
  if (!PHR) { box.innerHTML = `<div class="empty">${running ? "Running…" : has ? "No Phospho result yet. Set the options on the left and press Run." : "No phospho sites in this file."}</div>`; return; }
  if (st.pop === "ph") { box.innerHTML = popHere(); box = popBox(`Phospho: ${esc(PH_TABS.find(t => t[0] === st.phTab)[1])} · ${esc(pc[st.phComp]?.name || "")}`); box.style.overflow = "auto"; }
  const c = pc[st.phComp];
  ({ kin: phKinases, sites: phSites, logo: phLogo, motifs: phMotifs, over: phOver })[st.phTab](box, r, c, dir, kt);
}

/* ---------- shared bits ---------- */
const phCard = (title, help, body, extra = "") => `<div class="card" style="margin-bottom:10px"><h4>${title}${help ? `<span class="help" data-tip="${esc(help)}">?</span>` : ""}${extra}${isBig($("#popbody")) && st.pop === "ph" ? "" : popBtn("ph")}</h4>${body}</div>`;
const phAdj = v => v == null ? "" : v < 1e-3 ? Number(v).toExponential(1) : fmt(v, 3);
const phWin = w => w ? `<span style="font-family:monospace;letter-spacing:.5px">${esc(w.slice(0, 7))}<b style="color:#c0392b">${esc(w[7])}</b>${esc(w.slice(8))}</span>` : "";
const phDirL = d => d === "up" ? "Up" : "Down";
function phSitesOf(c) {   // the site table as rows (cached on the comparison)
  if (c._rows) return c._rows;
  const T = c.site_table, n = PA(T.site).length, A = k => PA(T[k]);
  const acc = A("acc"), gene = A("gene"), pi = A("pi"), site = A("site"), win = A("window"), fc = A("fc"), p = A("p"), padj = A("padj"), call = A("call"), pep = A("peptides"), top = A("top"), kin = A("kin");
  const rows = []; for (let i = 0; i < n; i++) rows.push({ i, acc: acc[i], gene: gene[i], pi: pi[i], site: site[i], window: win[i], fc: fc[i], p: p[i], padj: padj[i], call: call[i] || 0, peptides: pep[i], top: top[i] || "", kin: kin[i] ? String(kin[i]).split(",").map(Number) : [] });
  return (c._rows = rows);
}
const l2fc = f => f == null ? NaN : f > 0 ? Math.log2(f) : -Math.log2(-f);

/* ---------- kinases: volcano (log2 frequency factor v -log10 adj p, colour = family) and table; click a kinase for its substrates ---------- */
function phKinases(box, r, c, dir, kt) {
  const K = (c.kinases || {})[kt] || {}, rows = PA(K[dir]), fdr = PHR.settings?.klFdr ?? 0.1, sig = x => x.fisher_adj_pval <= fdr;
  const nS = dir === "up" ? K.up_sites : K.down_sites;
  const note = `${phDirL(dir)} ${kt === "ser_thr" ? "Ser/Thr" : "Tyr"} sites: ${nS ?? 0}, against ${K.unchanged_sites ?? 0} unchanged sites. ${K.note ? esc(K.note) + "." : K.error ? "Error: " + esc(K.error) : rows.length ? "" : "No kinase table."}`;
  if (!rows.length) { box.innerHTML = phCard(`Kinases: ${esc(c.name)}`, "", `<div class="ev" style="padding:8px">${note}</div>`); return; }
  const fams = [...new Set(rows.map(x => x.family || "other"))].sort(), fcol = f => PH_FAM[fams.indexOf(f) % PH_FAM.length];
  const big = isBig(box), W = Math.max(520, Math.min(big ? 1100 : 760, box.clientWidth - 40)), H = big ? Math.max(440, box.clientHeight - 380) : 440;
  const xs = rows.map(x => x.log2_freq_factor), ys = rows.map(x => -Math.log10(Math.max(x.fisher_adj_pval, 1e-300)));
  const zk = `phkin:${st.phComp}:${dir}:${kt}`, Z = zoomOf(zk), xm = Math.max(1, ...xs.map(Math.abs)) * 1.08;
  const xr = Z ? Z.xr : [-xm, xm], yr = Z ? Z.yr : [0, Math.max(-Math.log10(fdr) * 1.5, ...ys) * 1.08];
  const m = { l: 56, r: 12, t: 10, b: 38 }, fr = QC_.frame(W, H, m, xr[0], xr[1], yr[0], yr[1], `log2 frequency factor (substrate share in the ${phDirL(dir)} v the unchanged sites)`, "−log10 adjusted p");
  const lab = new Set(rows.filter(x => sig(x) && x.log2_freq_factor > 0).slice(0, 15).map(x => x.kinase));
  const inR = (x, y) => x >= xr[0] && x <= xr[1] && y >= yr[0] && y <= yr[1];
  let g = fr.g + `<line x1="${m.l}" x2="${W - m.r}" y1="${fr.Y(-Math.log10(fdr))}" y2="${fr.Y(-Math.log10(fdr))}" stroke="#999" stroke-dasharray="4 3"/>` + (0 > xr[0] && 0 < xr[1] ? `<line x1="${fr.X(0)}" x2="${fr.X(0)}" y1="${m.t}" y2="${H - m.b}" stroke="#999" stroke-dasharray="4 3"/>` : "");
  rows.forEach((x, i) => { if (!inR(xs[i], ys[i])) return; const on = x.kinase === st.phKin;
    g += `<circle cx="${fr.X(xs[i]).toFixed(1)}" cy="${fr.Y(ys[i]).toFixed(1)}" r="${on ? 7 : 4.5}" fill="${fcol(x.family || "other")}" fill-opacity="${sig(x) ? .95 : .25}" stroke="${on ? "#000" : "#fff"}" stroke-width="${on ? 2 : .6}" data-phkin="${esc(x.kinase)}" style="cursor:pointer"
      data-tip="<b>${esc(x.kinase)}</b> (${esc(x.family || "")})<br>${x.fg_counts} of ${x.fg_total} ${phDirL(dir)} sites v ${x.bg_counts} of ${x.bg_total} unchanged<br>log2 frequency factor ${fmt(x.log2_freq_factor, 2)} · adj p ${phAdj(x.fisher_adj_pval)}"/>`;
    if (lab.has(x.kinase) || on) g += `<text x="${(fr.X(xs[i]) + 6).toFixed(1)}" y="${(fr.Y(ys[i]) - 5).toFixed(1)}" style="font-size:10.5px;pointer-events:none">${esc(x.kinase)}</text>`; });
  const leg = fams.map(f => `<span style="white-space:nowrap;margin-right:10px"><span style="display:inline-block;width:10px;height:10px;border-radius:5px;background:${fcol(f)}"></span> ${esc(f)}</span>`).join("");
  const show = rows.filter(x => x.log2_freq_factor > 0).slice(0, st.phAllK ? 400 : 60);
  const tbl = `<div style="overflow:auto;max-height:${big ? "40vh" : "360px"}"><table class="grid small" style="white-space:nowrap;width:100%"><tr><th>Kinase</th><th>Family</th><th data-tip="${phDirL(dir)} sites that are the kinase's predicted substrates">Sites</th><th>Unchanged sites</th><th data-tip="log2 of the substrate share in the ${phDirL(dir)} sites over the share in the unchanged sites">log2 FF</th><th>adj p</th></tr>
    ${show.map(x => `<tr data-phkin="${esc(x.kinase)}" style="cursor:pointer;${sig(x) ? "" : "opacity:.55;"}${x.kinase === st.phKin ? "background:#e6f0fb" : ""}"><td><b>${esc(x.kinase)}</b></td><td>${esc(x.family || "")}</td><td class="num">${x.fg_counts} / ${x.fg_total} (${fmt(+x.fg_percent, 1)}%)</td><td class="num">${x.bg_counts} / ${x.bg_total}</td><td class="num">${fmt(+x.log2_freq_factor, 2)}</td><td class="num">${phAdj(x.fisher_adj_pval)}</td></tr>`).join("")}</table></div>`;
  box.innerHTML = phCard(`Kinases: ${esc(c.name)}, ${phDirL(dir)}, ${kt === "ser_thr" ? "Ser/Thr" : "Tyr"}`, `Kinase Library: every site scored against every kinase; a site counts as a kinase's predicted substrate when the kinase is among its top ${PHR.kinase_library?.rank ?? 15} (percentile rank). Fisher's exact test (BH) of each kinase's substrate share in the ${phDirL(dir)} sites against the unchanged sites. Faded: adj p above ${fdr}. Click a kinase for its substrates; drag to zoom in, double-click to zoom out.`,
    `<div class="ev" style="padding:2px 10px">${note}${zoomNote(zk)}</div><div style="padding:2px 10px">${leg}</div>
     <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:flex-start;padding:4px 10px"><div class="scat" id="phkv" style="position:relative;width:${W}px;height:${H}px">${QC_.svg(W, H, g)}</div>
       <div style="flex:1;min-width:420px">${tbl}<label class="small"><input type="checkbox" id="phallk" ${st.phAllK ? "checked" : ""}> every kinase with a positive frequency factor</label></div></div>`) + `<div id="phkd"></div>`;
  boxZoom($("#phkv"), fr, zk, xr, yr, e => { const t = e.target.closest?.("[data-phkin]"); if (t) { st.phKin = t.dataset.phkin; st.phSite = null; render(); } });
  $$("tr[data-phkin]", box).forEach(t => t.onclick = () => { st.phKin = t.dataset.phkin; st.phSite = null; render(); });
  $("#phallk").onchange = e => { st.phAllK = e.target.checked; render(); };
  if (st.phKin) phKinDrill($("#phkd"), r, c, dir, kt);
}
function phKinDrill(el, r, c, dir, kt) {   // a kinase's predicted substrates among the comparison's sites
  const ki = PA(PHR.kinases).indexOf(st.phKin); if (ki < 0) return;
  const rows = phSitesOf(c), isST = x => /^[ST]/.test(x.site), mine = rows.filter(x => (kt === "tyrosine" ? !isST(x) : isST(x)) && x.kin.includes(ki));
  const callN = d => mine.filter(x => x.call === (d === "up" ? 1 : -1)).length;
  el.innerHTML = phCard(`Predicted substrates of ${esc(st.phKin)}: ${esc(c.name)}`, `The sites (of this comparison, ${kt === "ser_thr" ? "Ser/Thr" : "Tyr"}) whose top ${PHR.kinase_library?.rank ?? 15} kinases include ${esc(st.phKin)}, on the site volcano (grey: every other site) and as a table. Click a site for its view.`,
    `<div class="ev" style="padding:2px 10px">${mine.length.toLocaleString()} sites · ${callN("up")} Up, ${callN("down")} Down <button class="btn" data-phclose style="margin-left:8px">Close</button></div>
     <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:flex-start;padding:4px 10px"><div id="phkdv"></div><div style="min-width:420px;flex:1">${phSiteTable(mine.filter(x => !st.phSigOnlyK || x.call), 200)}</div></div><div id="phsv" style="padding:0 10px"></div>`);
  phVolcano($("#phkdv"), rows, new Set(mine.map(x => x.i)), `phkdv:${st.phComp}:${ki}`, 420, 360);
  $("[data-phclose]", el).onclick = () => { st.phKin = null; render(); };
  phBindSites(el);
  phSiteView($("#phsv"), r, c);
}

/* ---------- sites: volcano and table ---------- */
function phVolcano(el, rows, hi, zk, W, H) {   // every site (grey or by call); hi = set of row indexes drawn on top
  const n = rows.length, xs = new Float32Array(n), ys = new Float32Array(n);
  rows.forEach((x, i) => { xs[i] = l2fc(x.fc); ys[i] = x.p > 0 ? -Math.log10(x.p) : NaN; });
  const Z = zoomOf(zk), xm = Math.max(2, QS.quantile(QS.sortNum(QS.finite(Array.from(xs, Math.abs))), .999) * 1.05), ymax = Math.max(3, ...QS.finite(ys)) * 1.05;   // every site inside (the most significant are the interesting ones)
  const xr = Z ? Z.xr : [-xm, xm], yr = Z ? Z.yr : [0, ymax];
  const col = i => hi ? "#c8c8c8" : rows[i].call > 0 ? "#d9534f" : rows[i].call < 0 ? "#5b8fd1" : "#c8c8c8";
  const fr = QC_.scatter(el, W, H, xs, ys, { xl: "log2 fold change", yl: "−log10 p", xr, yr, color: col, alpha: hi ? .45 : .6, r: 1.6 });
  const sv = el.querySelector("svg"); let over = "";
  const draw = i => { if (xs[i] !== xs[i] || ys[i] !== ys[i]) return; const x = rows[i], on = x.i === st.phSite;
    const X = fr.X(Math.max(xr[0], Math.min(xr[1], xs[i]))), Y = fr.Y(Math.max(yr[0], Math.min(yr[1], ys[i])));
    over += `<circle cx="${X.toFixed(1)}" cy="${Y.toFixed(1)}" r="${on ? 6 : 3.2}" fill="${x.call > 0 ? "#d9534f" : x.call < 0 ? "#5b8fd1" : "#555"}" stroke="${on ? "#000" : "#fff"}" stroke-width="${on ? 2 : .5}" data-phsite="${x.i}" style="cursor:pointer" data-tip="<b>${esc(x.gene || x.acc)} ${esc(x.site)}</b><br>FC ${fmtFC(x.fc)} · p ${fmtP(x.p)}${x.top ? `<br>${esc(x.top)}` : ""}"/>`; };
  if (hi) hi.forEach(draw); else rows.forEach((x, i) => { if (x.call || x.i === st.phSite) draw(i); });
  sv.insertAdjacentHTML("beforeend", over);
  el.insertAdjacentHTML("beforeend", `<div class="plotnote">${zoomNote(zk).replace(/^ · /, "")}</div>`);
  boxZoom(el.querySelector(".scat"), fr, zk, xr, yr, e => { const t = e.target.closest?.("[data-phsite]"); if (t) { st.phSite = +t.dataset.phsite; render(); } });
}
function phSiteTable(rows, max) {
  return `<div style="overflow:auto;max-height:${isBig($("#phbody")) || st.pop === "ph" ? "55vh" : "380px"}"><table class="grid small" style="white-space:nowrap;width:100%"><tr><th>Protein</th><th>Site</th><th>Window</th><th>FC</th><th>p</th><th>BH p</th><th>Call</th><th data-tip="phosphopeptides carrying the site">Pep.</th><th>Top kinases (percentile)</th></tr>
    ${rows.slice(0, max).map(x => `<tr data-phsite="${x.i}" style="cursor:pointer;${x.i === st.phSite ? "background:#e6f0fb" : ""}"><td>${esc(x.gene || x.acc)} <span class="ev">${esc(x.acc)}</span></td><td>${esc(x.site)}</td><td>${phWin(x.window)}</td><td class="num">${fmtFC(x.fc)}</td><td class="num">${fmtP(x.p)}</td><td class="num">${fmtP(x.padj)}</td><td>${callTxt(x.call)}</td><td class="num">${x.peptides}</td><td>${esc(x.top)}</td></tr>`).join("")}</table></div>
    ${rows.length > max ? `<div class="ev small">first ${max} of ${rows.length.toLocaleString()} shown (Excel has every site)</div>` : ""}`;
}
function phBindSites(el) { $$("tr[data-phsite]", el).forEach(t => t.onclick = () => { st.phSite = +t.dataset.phsite; render(); }); }
function phSites(box, r, c) {
  const rows = phSitesOf(c), q = (st.phQ || "").toLowerCase(), only = st.phSigOnly !== false;
  const shown = rows.filter(x => (!only || x.call) && (!q || [x.gene, x.acc, x.site, x.top].join(" ").toLowerCase().includes(q)));
  const big = isBig(box), W = Math.max(460, Math.min(big ? 800 : 560, box.clientWidth * .42)), H = big ? 520 : 420;
  const up = rows.filter(x => x.call > 0).length, dn = rows.filter(x => x.call < 0).length;
  box.innerHTML = phCard(`Sites: ${esc(c.name)}`, "Every site of the tested phosphopeptides (localized only, if chosen), one row per site; a site on several phosphopeptides takes the most significant one. FC and p are the phosphopeptide's (not corrected for the protein's change: compare with the protein in the site view). Click a site for its view; drag on the volcano to zoom in.",
    `<div style="display:flex;gap:8px;align-items:center;padding:4px 10px;flex-wrap:wrap"><input id="phq" placeholder="Filter: gene, accession, site, kinase" value="${esc(st.phQ || "")}" style="width:260px">
      <label><input type="checkbox" id="phsig" ${only ? "checked" : ""}> Up / Down only</label>
      <span class="ev">${shown.length.toLocaleString()} of ${rows.length.toLocaleString()} sites · ${up} Up, ${dn} Down · ${c.tested.toLocaleString()} phosphopeptides tested (${c.peptides.up} Up, ${c.peptides.down} Down)${PHR.settings?.localized ? `, ${c.localized.toLocaleString()} localized` : ""} · ${c.with_window.toLocaleString()} of ${c.sites.toLocaleString()} sites with a UniProt window</span></div>
     <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:flex-start;padding:4px 10px"><div id="phsvol"></div><div style="flex:1;min-width:480px">${phSiteTable(shown, 300)}</div></div><div id="phsv" style="padding:0 10px"></div>`);
  phVolcano($("#phsvol"), rows, null, `phsvol:${st.phComp}`, W, H);
  $("#phq").oninput = e => { clearTimeout(phSites.t); phSites.t = setTimeout(() => { st.phQ = e.target.value; render(); const el = $("#phq"); el.focus(); el.setSelectionRange(el.value.length, el.value.length); }, 300); };
  $("#phsig").onchange = e => { st.phSigOnly = e.target.checked; render(); };
  phBindSites(box);
  phSiteView($("#phsv"), r, c);
}
/* the site view: its window and kinases, and per sample its phosphopeptides (summed imputed precursors of the applied chain, centred)
   against the protein (processed, centred): a site change that only follows the protein is not a phosphorylation change */
function phSiteView(el, r, c) {
  if (!el || st.phSite == null) return;
  const x = phSitesOf(c)[st.phSite]; if (!x) return;
  const mm = INPUT.m, cols = INPUT.cols, { pk } = phPeps(), ids = new Set(), P_ = PHR.peps, pos = new Map(PA(P_.id).map((id, j) => [id, j]));
  PA(P_.id).forEach((id, j) => { if (PA(P_.pi)[j] === x.pi && String(PA(P_.site)[j]).split(",").includes(x.site)) ids.add(id); });
  const ser = [];
  if (r?.keep) { const acc = new Map(); [...ids].forEach(id => acc.set(id, new Float64Array(mm)));
    for (let t = 0; t < r.keep.length; t++) { const k = pk[r.keep[t]]; if (!acc.has(k)) continue; const a = acc.get(k); for (let s = 0; s < mm; s++) { const v = r.Li[t * mm + s]; if (v === v) a[s] += 2 ** v; } }
    [...acc.entries()].forEach(([id, a]) => { const l = Array.from(a, v => v > 0 ? Math.log2(v) : NaN), f = l.filter(v => v === v), mu = f.reduce((s, v) => s + v, 0) / (f.length || 1);
      ser.push({ name: PA(P_.mod)[pos.get(id)], v: l.map(v => v - mu), color: ["#c0392b", "#e8743b", "#945ecf", "#19a979"][ser.length % 4] }); });
    const pr = Array.from(r.prot.rows).indexOf(x.pi);
    if (pr >= 0) { const l = cols.map((_, s) => r.prot.M[pr * mm + s]), f = l.filter(v => v === v), mu = f.reduce((s, v) => s + v, 0) / (f.length || 1); ser.push({ name: "protein", v: l.map(v => v - mu), color: "#222", dash: "5 3" }); } }
  const W = Math.max(520, Math.min(900, el.clientWidth - 30)), H = 260, m = { l: 50, r: 10, t: 10, b: 70 }, all = ser.flatMap(s => s.v.filter(v => v === v));
  let svg = "";
  if (ser.length && all.length) { const lo = Math.min(-1, ...all), hi = Math.max(1, ...all), fr = QC_.catFrame(W, H, m, cols.map(j => sLabel(j)), lo, hi, "log2, centred", { colors: cols.map(j => sColor(j)) });
    let g = fr.g + `<line x1="${m.l}" x2="${W - m.r}" y1="${fr.Y(0)}" y2="${fr.Y(0)}" stroke="#aaa"/>`;
    ser.forEach(s => { const pts = s.v.map((v, a) => v === v ? `${fr.Xc(a).toFixed(1)},${fr.Y(v).toFixed(1)}` : null).filter(Boolean);
      g += `<path d="M${pts.join("L")}" fill="none" stroke="${s.color}" stroke-width="2" ${s.dash ? `stroke-dasharray="${s.dash}"` : ""}/>`;
      s.v.forEach((v, a) => { if (v === v) g += `<circle cx="${fr.Xc(a)}" cy="${fr.Y(v)}" r="3" fill="${s.color}" data-tip="${esc(s.name)}<br>${esc(sLabel(cols[a]))}: ${fmt(v, 2)}"/>`; }); });
    svg = QC_.svg(W, H, g) + `<div class="small" style="padding:0 6px">${ser.map(s => `<span style="margin-right:12px;white-space:nowrap"><span style="display:inline-block;width:16px;border-top:2px ${s.dash ? "dashed" : "solid"} ${s.color};vertical-align:middle"></span> ${esc(s.name)}</span>`).join("")}</div>`; }
  const k = (st.proc.stats.comps || []).findIndex(cp => compName(cp) === c.name), C = k >= 0 ? r?.comps?.[k] : null, pr = r ? Array.from(r.prot.rows).indexOf(x.pi) : -1;
  el.innerHTML = phCard(`${esc(x.gene || x.acc)} ${esc(x.site)} <span class="ev">${esc(x.acc)}</span>`, "The site's phosphopeptides (each the sum of its imputed precursors in the applied processing; centred on their mean) and the protein's processed values (dashed), per sample. If the site only follows the protein, the protein's amount, not its phosphorylation, changed.",
    `<div style="padding:4px 10px">${phWin(x.window)} · FC ${fmtFC(x.fc)} · p ${fmtP(x.p)} · BH p ${fmtP(x.padj)} ${callTxt(x.call)} · ${x.peptides} phosphopeptide${x.peptides === 1 ? "" : "s"}${C && pr >= 0 ? ` · protein: FC ${fmtFC(C.fc[pr])}, p ${fmtP(C.p[pr])} ${callTxt(C.call[pr] || 0)}` : ""}<br>Top kinases: ${esc(x.top) || "–"}
      <button class="btn" data-phprot="${x.pi}" style="margin-left:8px">Protein view</button> <button class="btn" data-phsclose>Close</button></div>${svg || `<div class="ev" style="padding:6px 10px">The precursors of this site are not in the current result.</div>`}<div id="phpv"></div>`);
  $("[data-phsclose]", el).onclick = () => { st.phSite = null; render(); };
  $("[data-phprot]", el).onclick = () => { st.cmpProt = x.pi; st.phProt = true; render(); };
  if (st.phProt && st.cmpProt === x.pi && r) protPanel($("#phpv"), r, k >= 0 ? k : null);
}

/* ---------- enrichment logo: residue x position heatmap with letters (pLogo-style binomial significance) ---------- */
function phLogo(box, r, c, dir) {
  const L = c[dir]?.logo;
  if (!L) { box.innerHTML = phCard(`Enrichment logo: ${esc(c.name)}, ${phDirL(dir)}`, "", `<div class="ev" style="padding:8px">Too few ${phDirL(dir)} S/T sites for a logo.</div>`); return; }
  const res = PA(L.residues), posn = PA(L.positions), S = PA(L.score).map(PA), F = PA(L.freq).map(PA), thr = L.threshold, cap = Math.max(thr * 2, 5);
  const big = isBig(box), cw = big ? 52 : 40, ch = big ? 26 : 21, lab = 40, top = 14, W = lab + posn.length * cw + 90, H = top + res.length * ch + 44;
  const col = v => { const t = Math.max(-1, Math.min(1, v / cap)); return t >= 0 ? `rgb(255,${Math.round(255 - 190 * t)},${Math.round(255 - 200 * t)})` : `rgb(${Math.round(255 + 210 * t)},${Math.round(255 + 145 * t)},255)`; };
  let g = "";
  res.forEach((a, i) => { g += `<text x="${lab - 8}" y="${top + i * ch + ch * .7}" text-anchor="end" style="font-size:11px;font-family:monospace">${a}</text>`;
    posn.forEach((p, j) => { const v = S[i][j];
      g += `<rect x="${lab + j * cw}" y="${top + i * ch}" width="${cw - 1}" height="${ch - 1}" fill="${col(v)}" data-tip="<b>${a}</b> at ${p > 0 ? "+" : ""}${p}: ${fmt(v, 1)} (log10 p; + over-represented)<br>${fmt(100 * F[i][j], 1)}% of the ${phDirL(dir)} sites"/>`;
      if (Math.abs(v) >= thr) g += `<text x="${lab + j * cw + cw / 2}" y="${top + i * ch + ch * .72}" text-anchor="middle" style="font-size:${big ? 14 : 12}px;font-weight:bold;font-family:monospace;pointer-events:none">${a}</text>`; }); });
  posn.forEach((p, j) => g += `<text x="${lab + j * cw + cw / 2}" y="${top + res.length * ch + 16}" text-anchor="middle" style="font-size:11px">${p > 0 ? "+" : ""}${p}</text>`);
  g += `<text x="${lab + posn.length * cw / 2}" y="${H - 6}" text-anchor="middle" class="axt">position (site = 0)</text>`;
  const gx = lab + posn.length * cw + 20; [-cap, -thr, 0, thr, cap].forEach((v, k) => g += `<rect x="${gx}" y="${top + k * 22}" width="18" height="18" fill="${col(v)}" stroke="#ccc"/><text x="${gx + 24}" y="${top + k * 22 + 13}" style="font-size:10px">${v > 0 ? "+" : ""}${fmt(v, 1)}</text>`);
  // the top residues per position (the letters of a pLogo), for reading the motif
  const tops = posn.map((p, j) => res.map((a, i) => [a, S[i][j]]).filter(x => x[1] >= thr).sort((a, b) => b[1] - a[1]).map(x => x[0]).join(""));
  box.innerHTML = phCard(`Enrichment logo: ${esc(c.name)}, ${phDirL(dir)}`, `The ${phDirL(dir)} S/T sites (${L.n_fg}) against every tested S/T site (${L.n_bg}): the binomial significance of each residue at each position (red over-, blue under-represented; log10 p). Letters mark |log10 p| ≥ ${thr} (Bonferroni 0.05). Proline at +1 = proline-directed (CDK / MAPK); R/K at −3/−2 = basophilic (PKA / AKT / CAMK); D/E at +1..+3 = acidophilic (CK2).`,
    `<div style="padding:4px 10px;overflow:auto">${QC_.svg(W, H, g)}</div>
     <div class="small" style="padding:2px 10px 8px"><b>Over-represented</b> (by position): ${posn.map((p, j) => tops[j] ? `<span style="margin-right:8px">${p > 0 ? "+" : ""}${p}: <b style="font-family:monospace">${esc(tops[j])}</b></span>` : "").join("") || "none"}</div>`);
}

/* ---------- motif-x ---------- */
function phMotifs(box, r, c, dir) {
  const tbl = d => { const M = PA(c[d]?.motifs);
    if (!M.length) return `<div class="ev" style="padding:8px">No motif (lower the minimum occurrences for small sets; ${c[d]?.n ?? 0} ${phDirL(d)} sites).</div>`;
    const cell = (m, k) => PA(m[k]);
    const n = cell(M, "motif").length || (Array.isArray(M) ? M.length : 0);
    const rows = Array.isArray(M) && typeof M[0] === "object" && M[0].motif !== undefined ? M : Array.from({ length: n }, (_, i) => Object.fromEntries(Object.keys(M).map(k => [k, PA(M[k])[i]])));
    return `<table class="grid small" style="white-space:nowrap"><tr><th>Motif</th><th>Central</th><th data-tip="motif-x score: sum of −log10 p of the fixed residues">Score</th><th data-tip="matches among the remaining foreground sites">Sites</th><th>Background</th><th>Fold</th></tr>
      ${rows.map(m => `<tr><td style="font-family:monospace;letter-spacing:.5px">${esc(m.motif).replace(/([a-z])/, `<b style="color:#c0392b">$1</b>`)}</td><td>${esc(m.central)}</td><td class="num">${m.score}</td><td class="num">${m.fg_matches} / ${m.fg_size}</td><td class="num">${m.bg_matches} / ${m.bg_size}</td><td class="num">${fmt(+m.fold, 2)}</td></tr>`).join("")}</table>`; };
  box.innerHTML = phCard(`motif-x: ${esc(c.name)}`, `motif-x (re-implemented): the ${["Up", "Down"].join(" and the ")} sites against every tested site, one central residue at a time; at least ${PHR.settings?.motifMin} occurrences, p < ${PHR.settings?.motifSig}. Motifs are listed in the order found: each motif's sites are removed before the next search, so Sites and Background count the remaining sites.`,
    `<div style="display:flex;gap:10px;flex-wrap:wrap;padding:4px 10px">${["up", "down"].map(d => `<div style="flex:1;min-width:420px;${d === dir ? "" : "opacity:.85"}"><h4 style="margin:4px 0">${phDirL(d)} (${c[d]?.n ?? 0} sites)</h4>${tbl(d)}</div>`).join("")}</div>`);
}

/* ---------- overview across comparisons ---------- */
function phOver(box) {
  const pc = PA(PHR.comps), fdr = PHR.settings?.klFdr ?? 0.1;
  const topK = (c, d) => PA(c.kinases?.ser_thr?.[d]).filter(x => x.fisher_adj_pval <= fdr && x.log2_freq_factor > 0).slice(0, 8);
  const mot = (c, d) => { const M = PA(c[d]?.motifs); return (Array.isArray(M) && M[0]?.motif !== undefined ? M.map(m => m.motif) : PA(M.motif)).slice(0, 6); };
  const sum = `<table class="grid small" style="width:100%"><tr><th>Comparison</th><th>Sites</th><th>Up</th><th>Down</th><th>Up: kinases (adj p)</th><th>Down: kinases (adj p)</th><th>Up: motifs</th><th>Down: motifs</th></tr>
    ${pc.map(c => `<tr><td><b>${esc(c.name)}</b></td><td class="num">${c.with_window.toLocaleString()}</td><td class="num">${c.up.n}</td><td class="num">${c.down.n}</td>
      ${["up", "down"].map(d => `<td style="white-space:normal">${topK(c, d).map(x => `${esc(x.kinase)} (${phAdj(x.fisher_adj_pval)})`).join(", ") || `<span class="ev">none at FDR ${fdr}</span>`}</td>`).join("")}
      ${["up", "down"].map(d => `<td style="font-family:monospace">${mot(c, d).map(esc).join(" ") || `<span class="ev">none</span>`}</td>`).join("")}</tr>`).join("")}</table>`;
  // dot matrix: the top Ser/Thr kinases of every comparison and direction
  const cols = [], kin = new Set(), cell = new Map();
  pc.forEach(c => ["up", "down"].forEach(d => { const j = cols.length; cols.push(`${c.name} ${phDirL(d)}`);
    topK(c, d).slice(0, 6).forEach(x => kin.add(x.kinase));
    PA(c.kinases?.ser_thr?.[d]).forEach(x => cell.set(x.kinase + "|" + j, { v: -Math.log10(Math.max(x.fisher_adj_pval, 1e-300)), ff: x.log2_freq_factor, d, tip: `${x.fg_counts}/${x.fg_total} sites · log2 FF ${fmt(x.log2_freq_factor, 2)} · adj p ${phAdj(x.fisher_adj_pval)}` })); }));
  const kl = [...kin], lab = 120, cw = Math.max(70, Math.min(130, (box.clientWidth - lab - 200) / Math.max(1, cols.length))), rh = 22, top = 110, W = lab + cols.length * cw + 40, H = top + kl.length * rh + 20;
  const mx = Math.max(1, ...[...cell.values()].map(x => x.v));
  let g = cols.map((h, j) => `<text transform="translate(${lab + j * cw + cw / 2},${top - 8}) rotate(-35)" style="font-size:11px">${esc(h)}</text>`).join("");
  kl.forEach((k, i) => { const y = top + i * rh + rh / 2; g += `<text x="${lab - 8}" y="${y + 4}" text-anchor="end" style="font-size:11px">${esc(k)}</text><line x1="${lab}" x2="${lab + cols.length * cw}" y1="${y}" y2="${y}" stroke="#f0f0f0"/>`;
    cols.forEach((h, j) => { const x = cell.get(k + "|" + j); if (!x || x.ff <= 0) return;
      g += `<circle cx="${lab + j * cw + cw / 2}" cy="${y}" r="${3 + 8 * Math.min(1, x.v / mx)}" fill="${x.d === "up" ? "#d9534f" : "#5b8fd1"}" fill-opacity="${x.v >= -Math.log10(fdr) ? .9 : .25}" data-tip="<b>${esc(k)}</b><br>${esc(h)}: ${esc(x.tip)}"/>`; }); });
  box.innerHTML = phCard("Overview across comparisons", `Top Ser/Thr kinases (adj p ≤ ${fdr}, positive frequency factor) and the first motif-x motifs of every comparison. The dot matrix: the top kinases side by side (size = −log10 adj p; faded = above the FDR cutoff). DPDP's summary for Step 12.`,
    `<div style="padding:4px 10px">${sum}</div>${kl.length ? `<div style="overflow:auto;padding:4px 10px">${QC_.svg(W, H, g)}</div>` : `<div class="ev" style="padding:8px">No kinase passes the FDR cutoff.</div>`}`);
}

/* ---------- for Publish: the Excel sheets (as DPDP's Phospho_motifs_<norm>.xlsx) and the methods text ---------- */
function phSheets(S_, Nm) {
  const R = PHR, s = R.settings || {}, sh = [], pc = PA(R.comps);
  const about = [["Made", R.made], ["Kinase Library", `kinase-library ${R.kinase_library?.version}`], ["Method", `percentile rank, top ${R.kinase_library?.rank} kinases per site; Fisher's exact (BH), Up or Down v unchanged sites`],
    ["Phosphopeptides", `${R.n_peptides} (protein group + modified sequence), ${R.rollup === "limpa" ? "limpa DPC-Quant" : "sum of the imputed precursors"}; only phosphopeptides tested`],
    ["Localization", s.localized ? `sites of phosphopeptides whose every site has probability >= ${s.locMin}` : "every site"], ["Sequences", "UniProt (first accession), 15-residue windows"],
    ["Background", "tested sites of the comparison (logos, motif-x); unchanged sites (Kinase Library)"],
    ["Hits", s.hits === "custom" ? `custom: ${s.pType} p <= ${s.pCut}, |FC| >= ${s.fcCut}` : "the Compare calls"], ["motif-x", `min ${s.motifMin} occurrences, p < ${s.motifSig}`],
    ["Windows", `${R.windows?.with_window} of ${R.windows?.sites} sites`], ["Comparisons", pc.map(c => c.name).join("; ")]];
  sh.push({ name: "Phospho About", cols: [S_("Item", about.map(x => x[0])), S_("Value", about.map(x => String(x[1] ?? "")))] });
  pc.forEach((c, k) => { const C = `C${k + 1}`;
    ["ser_thr", "tyrosine"].forEach(kt => ["up", "down"].forEach(d => { const t = PA(c.kinases?.[kt]?.[d]); if (!t.length) return;
      sh.push({ name: `${C} ${phDirL(d)} kin ${kt === "ser_thr" ? "ST" : "Y"}`, cols: [S_("Kinase", t.map(x => x.kinase)), S_("Family", t.map(x => x.family || "")), Nm("Sites", t.map(x => x.fg_counts), "i"),
        Nm("Of sites", t.map(x => x.fg_total), "i"), Nm("Unchanged sites", t.map(x => x.bg_counts), "i"), Nm("Of unchanged", t.map(x => x.bg_total), "i"), Nm("% of sites", t.map(x => x.fg_percent)),
        Nm("log2 frequency factor", t.map(x => x.log2_freq_factor)), Nm("p", t.map(x => x.fisher_pval), "p"), Nm("adj p", t.map(x => x.fisher_adj_pval), "p")] }); }));
    ["up", "down"].forEach(d => { const M = PA(c[d]?.motifs); if (!M.length) return;
      sh.push({ name: `${C} ${phDirL(d)} motifs`, cols: [S_("Motif", M.map(m => m.motif)), S_("Central", M.map(m => m.central)), Nm("Score", M.map(m => m.score)), Nm("Sites", M.map(m => m.fg_matches), "i"),
        Nm("Of sites", M.map(m => m.fg_size), "i"), Nm("Background", M.map(m => m.bg_matches), "i"), Nm("Of background", M.map(m => m.bg_size), "i"), Nm("Fold", M.map(m => m.fold))] }); });
    const rows = phSitesOf(c);
    sh.push({ name: `${C} sites`, cols: [S_("Accession", rows.map(x => x.acc)), S_("Gene", rows.map(x => x.gene)), S_("Site", rows.map(x => x.site)), S_("Window", rows.map(x => x.window || "")),
      Nm("FC", rows.map(x => x.fc)), Nm("p", rows.map(x => x.p), "p"), Nm("BH p", rows.map(x => x.padj), "p"), S_("Call", rows.map(x => x.call > 0 ? "Up" : x.call < 0 ? "Down" : "")),
      Nm("Phosphopeptides", rows.map(x => x.peptides), "i"), S_("Top kinases (percentile)", rows.map(x => x.top))] });
    const pp = c.peptides, ids = PA(pp.pep), pos = new Map(PA(R.peps.id).map((id, j) => [id, j])), g = (f, id) => PA(R.peps[f])[pos.get(id)];
    sh.push({ name: `${C} phosphopeptides`, cols: [S_("Accession", ids.map(id => P[g("pi", id)]?.acc || "")), S_("Gene", ids.map(id => P[g("pi", id)]?.gene || "")), S_("Modified sequence", ids.map(id => g("mod", id))),
      S_("Sites", ids.map(id => g("site", id))), Nm("Localization", ids.map(id => g("loc", id))), Nm("FC", PA(pp.fc)), Nm("p", PA(pp.p), "p"), Nm("BH p", PA(pp.padj), "p"),
      S_("Call", PA(pp.call).map(x => x > 0 ? "Up" : x < 0 ? "Down" : ""))] });
  });
  return sh;
}
function phMethods() {
  const R = PHR, s = R.settings || {};
  return `Phosphosite analysis. Phosphopeptides (protein group and modified sequence) were ${R.rollup === "limpa" ? "estimated from their precursors with limpa's DPC-Quant" : "the sum of their imputed precursors"} and only phosphopeptides were tested, with the comparison's test and cutoffs. ` +
    `${s.localized ? `Sites of phosphopeptides whose every site had a localization probability ≥ ${s.locMin} (highest over runs and precursors) were kept, ` : "Every site was kept, "}one row per site (the most significant phosphopeptide), with 15-residue windows from UniProt. ` +
    `For each comparison the ${s.hits === "custom" ? `sites passing ${s.pType} p ≤ ${s.pCut} and fold change ≥ ${s.fcCut}` : "sites called up and down"} were tested separately: kinase enrichment with the Kinase Library ${R.kinase_library?.version} (Johnson et al. 2023; Yaron-Barir et al. 2024; a site counts as a kinase's substrate when the kinase ranks in its top ${R.kinase_library?.rank} by percentile; Fisher's exact test, BH, against the unchanged sites), ` +
    `enrichment logos (binomial, against every tested S/T site, Bonferroni 0.05) and motif-x (re-implemented; at least ${s.motifMin} occurrences, p < ${s.motifSig}, against the tested sites).`;
}
