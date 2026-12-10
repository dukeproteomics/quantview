/* ---------- Pathway (user, 2026-12-09: "build the Pathway view and whatever else we came up with, stringDB is very important").
   DPDP's Step 11 (best practice chosen with the user on 2026-11-13), run by the R engine (engine/pathway.R, copied from the DPDP
   pipeline): for each applied comparison, the Up and the Down proteins separately against the proteins tested in that comparison:
   over-representation through STRING (GO, KEGG, Reactome, WikiPathways, UniProt keywords, STRING clusters, ...), the STRING
   network of the hits with Louvain clusters and what each is enriched for, GSEA (no cutoff), GO with the hierarchy (topGO weight01,
   similar terms grouped), the GO slim profile, an overview across comparisons, and a drill-down of any term or cluster (volcano,
   heatmap, member table, protein view). Only accessions go to string-db.org. The result is saved beside the file and inside it
   (block qn-pathway), so the file shows it without the engine. Spliced into viewer.js by build.py at the PATHWAY marker. ---------- */
const PW_TABS = [["ora", "Over-representation"], ["net", "Network"], ["gsea", "GSEA"], ["go", "GO (topGO)"], ["slim", "GO slim"], ["over", "Overview"]];
const PW_TAXA = { "Homo sapiens": 9606, "Mus musculus": 10090, "Rattus norvegicus": 10116, "Saccharomyces cerevisiae": 4932, "Escherichia coli": 511145,
  "Cryptococcus neoformans": 214684, "Cryptococcus deneoformans": 214684, "Arabidopsis thaliana": 3702, "Drosophila melanogaster": 7227, "Danio rerio": 7955,
  "Caenorhabditis elegans": 6239, "Bos taurus": 9913, "Sus scrofa": 9823, "Gallus gallus": 9031, "Macaca mulatta": 9544, "Xenopus laevis": 8355,
  "Schizosaccharomyces pombe": 4896, "Bacillus subtilis": 224308, "Pseudomonas aeruginosa": 208964, "Staphylococcus aureus": 93061,
  "Mycobacterium tuberculosis": 83332, "Candida albicans": 237561, "Plasmodium falciparum": 36329 };
const PW_SRC = { Process: "GO process", Function: "GO function", Component: "GO component", KEGG: "KEGG", RCTM: "Reactome", WikiPathways: "WikiPathways",
  Keyword: "UniProt keyword", NetworkNeighborAL: "STRING cluster", Pfam: "Pfam", InterPro: "InterPro", SMART: "SMART", COMPARTMENTS: "Compartments",
  TISSUES: "Tissues", DISEASES: "Diseases", HPO: "Human phenotype", PMID: "Publications" };
const PA = x => x == null ? [] : Array.isArray(x) ? x : [x];   // R sends one-element vectors as scalars
const org2 = o => String(o || "").replace(/ \(.*$/, "").trim().split(/\s+/).slice(0, 2).join(" ");
var PWR = null, PWJ = null, pwPoll = null;
if ($("#qn-pathway")) try { PWR = JSON.parse(new TextDecoder().decode(await inflate("qn-pathway", "deflate"))); } catch (e) { console.error("pathway block could not be read", e); }
if (ENGINE) try { const j = await (await fetch("api/pathway", { cache: "no-store" })).json(); PWJ = j;
  if (!j.running && j.made && (!PWR || !PWR.made || j.made.slice(0, 16) >= PWR.made)) { const t = await fetch("api/pathway?result=1", { cache: "no-store" }); if (t.ok) PWR = await t.json(); }
  if (j.running) pwWatch(); } catch (e) { }

function pwSpecies(r) {   // organisms of the protein groups, most first
  const cnt = new Map(); Array.from(r?.prot.rows || []).forEach(pi => { const o = org2(P[pi].org); if (o) cnt.set(o, (cnt.get(o) || 0) + 1); });
  return [...cnt.entries()].sort((a, b) => b[1] - a[1]);
}
function pwDefaults(r) {
  const o = pwSpecies(r)[0]?.[0];
  return { species: PW_TAXA[o] || 9606, speciesOnly: true, leaveAdded: true, hits: "calls", pType: "adjusted", pCut: 0.05, fcCut: 1.5,
    go: true, kegg: true, reactome: true, wiki: true, keywords: true, clusters: true, domains: false, other: false, fdr: 0.05, minGenes: 3,
    gsea: true, gseaMin: 10, gseaMax: 500, topgo: true, topgoP: 0.01, topgoSim: 0.7, goslim: true, score: "400", netType: "functional", netMax: 300 };
}
const pwS = r => ({ ...pwDefaults(r), ...(st.pw || {}) });   // st.pw keeps only what the analyst changed (the organism is detected each time)
// what the result was made from: the applied chain and comparisons (a later Apply makes it out of date)
const pwSig = () => JSON.stringify([st.proc.filter, st.proc.norm, st.proc.impute, st.proc.rollup, st.proc.stats]);

function pwWatch() {
  clearTimeout(pwPoll);
  pwPoll = setTimeout(async () => {
    try { const j = await (await fetch("api/pathway", { cache: "no-store" })).json(); PWJ = j;
      if (j.running) { const el = $("#pwprog"); if (el) el.innerHTML = pwProgress(j); else if (st.view === "pathway") render(); pwWatch(); return; }
      if (!j.error) { const t = await fetch("api/pathway?result=1", { cache: "no-store" }); if (t.ok) { PWR = await t.json(); st.pwDrill = null; } }
      if (st.view === "pathway" || st.view === "publish") render();
    } catch (e) { pwWatch(); }
  }, 2000);
}
const pwProgress = j => `<div class="small"><b>Running</b> (${j.seconds ?? 0} s) <span class="ev">· STRING takes about a minute per comparison; you can keep working</span></div>
  <pre class="small" style="max-height:150px;overflow:auto;background:#f6f6f6;padding:4px;margin:4px 0;white-space:pre-wrap">${esc(PA(j.progress).slice(-8).join("\n"))}</pre>`;

async function pwRun(r) {
  const s = pwS(r), rows = Array.from(r.prot.rows), comps = st.proc.stats.comps || [];
  const prot = { pi: rows, acc: rows.map(pi => String(P[pi].acc || P[pi].g || "").split(/[;,]/)[0]), gene: rows.map(pi => P[pi].gene || ""), org: rows.map(pi => P[pi].org || ""), added: rows.map(pi => !!addedWhy(pi)) };
  const cs = comps.map((cp, k) => { const c = r.comps?.[k]; if (!c) return null; const ii = []; for (let i = 0; i < rows.length; i++) if (c.keepMF[i]) ii.push(i);
    return { name: compName(cp), rows: ii, fc: ii.map(i => c.fc[i]), p: ii.map(i => c.p[i]), padj: ii.map(i => c.padj[i]), call: ii.map(i => c.call[i] || 0) }; }).filter(Boolean);
  if (!cs.length) { alert("Apply at least one comparison in Compare first."); return; }
  const q = { settings: { ...s, sig: pwSig(), comps: cs.map(c => c.name) }, prot, comps: cs };
  const res = await fetch("api/pathway", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(q) });
  const j = await res.json(); if (!res.ok) { alert("Pathway: " + (j.error || res.status)); return; }
  PWJ = { running: true, progress: ["Starting"], seconds: 0 }; render(); pwWatch();
}

/* ---------- the view ---------- */
function renderPathway() {
  const v = $("#view-pathway"); if (!INPUT) procInit();
  if (PHOS) {   // user, 2026-12-10: "I'm not sure that the pathway analysis makes sense when we have a phosphopeptide analysis"
    v.innerHTML = `<div class="pane grow"><div class="pane-title">Pathway</div><div class="pane-body"><div class="empty" style="max-width:640px;margin:30px auto;text-align:left">
      <p><b>Not used for a phosphopeptide analysis.</b> This file has phospho localization, so its rows are phosphopeptides. STRING, GSEA and GO describe proteins: a protein with one site up and another down, or a site change that only follows the protein's amount, has no clear meaning there.</p>
      <p>The <a href="#" data-act="view-phospho">Phospho view</a> asks the site-level question instead: which kinases' substrates, logos and motifs are enriched among the Up and the Down sites.</p></div></div></div>`;
    return;
  }
  const r = PROC.res, s = pwS(r), comps = st.proc.stats.comps || [], running = !!PWJ?.running;
  if (!PW_TABS.some(t => t[0] === st.pwTab)) st.pwTab = "ora";
  const nComp = comps.filter((cp, k) => r?.comps?.[k]).length;
  const sp = pwSpecies(r).slice(0, 4).map(([o, n]) => `${esc(o)} ${n.toLocaleString()}`).join(", ");
  const ck = (k, l, tip) => `<label style="display:block;margin:2px 0" ${tip ? `data-tip="${esc(tip)}"` : ""}><input type="checkbox" data-pw="${k}" ${s[k] ? "checked" : ""}> ${l}</label>`;
  const nm = (k, step, w = 70) => `<input type="number" data-pw="${k}" value="${s[k]}" step="${step}" style="width:${w}px">`;
  const sl = (k, opts) => `<select data-pw="${k}">${opts.map(([a, b]) => `<option value="${a}" ${String(s[k]) === String(a) ? "selected" : ""}>${b}</option>`).join("")}</select>`;
  const sec = (t, note, body) => `<div style="border-top:1px solid #ddd;margin-top:6px;padding-top:4px"><b>${t}</b>${note ? `<div class="ev small" style="margin:2px 0">${note}</div>` : ""}${body}</div>`;
  const stale = PWR && PWR.settings?.sig && PWR.settings.sig !== pwSig();
  const left = `<div class="pane" style="width:360px"><div class="pane-title">Pathway <span class="ev">STRING, GSEA, GO; Up and Down separately</span></div>
    <div class="pane-body small">
      ${sec("Proteins", sp ? `In the data: ${sp}.` : "", `<div class="fgrid"><label>Organism (NCBI taxon)</label><span>${nm("species", 1, 90)} <span class="ev">${esc(Object.entries(PW_TAXA).find(([, t]) => t === +s.species)?.[0] || "")}</span></span></div>
        ${ck("speciesOnly", "Only proteins of this organism", "Leaves out other species (spike-ins, mixed designs, contaminants) from the hits and the background.")}
        ${ck("leaveAdded", "Leave out added material", "The contaminant list and spike-ins (the diamonds in Compare).")}`)}
      ${sec("Hits", "Up and Down are tested separately: pooling them hides or invents signal.", `<div class="fgrid"><label>Which proteins</label><span>${sl("hits", [["calls", "the Compare calls"], ["custom", "custom cutoffs"]])}</span>
        ${s.hits === "custom" ? `<label>p</label><span>${sl("pType", [["adjusted", "BH-adjusted"], ["raw", "raw"]])} ≤ ${nm("pCut", "any")}</span><label>Fold change ≥</label><span>${nm("fcCut", "any")}</span>` : ""}</div>`)}
      ${sec("Over-representation (STRING)", "Background: every protein tested in the comparison (what the experiment could see), not the genome.",
        ck("go", "GO (process, function, component)") + ck("kegg", "KEGG pathways") + ck("reactome", "Reactome pathways") + ck("wiki", "WikiPathways") + ck("keywords", "UniProt keywords") +
        ck("clusters", "STRING clusters") + ck("domains", "Protein domains (Pfam, InterPro, SMART)") + ck("other", "Compartments, tissues, diseases, publications") +
        `<div class="fgrid"><label>FDR ≤</label><span>${nm("fdr", "any")}</span><label>Minimum hits in a term</label><span>${nm("minGenes", 1)}</span></div>`)}
      ${sec("Ranked analysis (GSEA)", "Every tested protein ranked by sign(FC) × −log10 p: no cutoff; finds pathways where many proteins shift a little (fgsea). KEGG is not in STRING's downloads.",
        ck("gsea", "Run GSEA") + (s.gsea ? `<div class="fgrid"><label>Gene set size</label><span>${nm("gseaMin", 1, 55)} to ${nm("gseaMax", 10, 60)}</span></div>` : ""))}
      ${sec("GO with the hierarchy (topGO)", "weight01 (the method of the DPDP app's ViSEAGO): a parent term whose signal comes from a child is discounted; similar terms are grouped (GOSemSim, Wang).",
        ck("topgo", "Run topGO (needs GO above)") + (s.topgo ? `<div class="fgrid"><label>weight01 p ≤</label><span>${nm("topgoP", "any")} <span class="ev">not FDR-corrected, as topGO's authors advise</span></span><label>Group terms more similar than</label><span>${nm("topgoSim", 0.05)}</span></div>` : "") +
        ck("goslim", "GO slim profile", "Broad GO categories (GO Consortium's generic slim): the share of the Up, Down and tested proteins in each, Fisher's test; also the GO columns and filter of the Final data table (as Scaffold)."))}
      ${sec("Network (STRING)", "", `<div class="fgrid"><label>Confidence</label><span>${sl("score", [["150", "150 low"], ["400", "400 medium"], ["700", "700 high"], ["900", "900 highest"]])}</span>
        <label>Type</label><span>${sl("netType", [["functional", "functional (all evidence)"], ["physical", "physical (same complex)"]])}</span><label>Most proteins</label><span>${nm("netMax", 10)}</span></div>`)}
      <div class="acts" style="margin-top:8px"><button class="btn primary" data-pwact="run" ${!ENGINE || running || !nComp ? "disabled" : ""}>${PWR ? "Run again" : "Run"} (${nComp} comparison${nComp === 1 ? "" : "s"})</button>
        <button class="btn" data-pwact="defaults" ${running ? "disabled" : ""}>Defaults</button>${running ? ` <button class="btn" data-pwact="stop">Stop</button>` : ""}</div>
      ${!ENGINE ? `<div class="yellowbox small" style="margin-top:6px">Needs the R engine (<code>python3 -m quantview serve</code>); the file shows the last saved result.</div>` : ""}
      ${!nComp ? `<div class="yellowbox small" style="margin-top:6px">Apply a comparison in Compare first.</div>` : ""}
      <div id="pwprog">${running ? pwProgress(PWJ) : PWJ?.error ? `<div class="yellowbox small" style="margin-top:6px"><b>The last run failed:</b> ${esc(PWJ.error)}</div>` : ""}</div>
      ${PWR ? `<div class="ev small" style="margin-top:6px">Result: ${esc(PWR.made)} · STRING ${esc(PWR.string?.version)} (${esc(PWR.string?.base)}) · taxon ${PWR.species} · ${PWR.mapped?.toLocaleString()} of ${PWR.sent?.toLocaleString()} proteins in STRING${PWR.annotation ? "" : " · <b>no annotation file</b> (GSEA, topGO, GO slim not run)"}</div>` : ""}
      ${stale ? `<div class="yellowbox small" style="margin-top:6px">The processing or the comparisons changed since this result was made: run it again.</div>` : ""}
      <div class="ev small" style="margin-top:6px">Only the protein accessions are sent to string-db.org (the version's stable address); no intensities.</div>
    </div></div>`;
  const pc = PWR ? PA(PWR.comps) : [];
  if (!(st.pwComp >= 0 && st.pwComp < pc.length)) st.pwComp = 0;
  const csel = pc.length > 1 ? `<select id="pwcomp" style="margin-left:auto">${pc.map((c, k) => `<option value="${k}" ${k === st.pwComp ? "selected" : ""}>${esc(c.name)}</option>`).join("")}</select>` : pc.length ? `<span style="margin-left:auto;padding:4px 8px"><b>${esc(pc[0].name)}</b></span>` : "";
  v.innerHTML = `<div class="split-h grow">${left}
    <div class="pane grow"><div class="tabs">${PW_TABS.map(([k, l]) => `<div class="tab ${k === st.pwTab ? "active" : ""}" data-pwtab="${k}">${l}</div>`).join("")}${csel}</div>
      <div class="tabbody"><div class="plots" id="pwbody" style="display:block"></div></div></div></div>`;
  $$("[data-pw]", v).forEach(el => el.onchange = () => { const k = el.dataset.pw;
    st.pw = { ...(st.pw || {}), [k]: el.type === "checkbox" ? el.checked : el.type === "number" ? +el.value : el.value }; persist(); render(); });
  $$("[data-pwact]", v).forEach(b => b.onclick = async () => { const a = b.dataset.pwact;
    if (a === "run") pwRun(r);
    else if (a === "stop") { await fetch("api/pathway", { method: "POST", headers: { "Content-Type": "application/json" }, body: '{"cancel":true}' }); PWJ = { running: false, error: "stopped by the analyst" }; render(); }
    else { st.pw = {}; persist(); render(); } });
  $$("[data-pwtab]", v).forEach(t => t.onclick = () => { st.pwTab = t.dataset.pwtab; st.pwDrill = null; persist(); render(); });
  if ($("#pwcomp")) $("#pwcomp").onchange = e => { st.pwComp = +e.target.value; st.pwDrill = null; persist(); render(); };
  let box = $("#pwbody");
  if (!PWR) { box.innerHTML = `<div class="empty">${running ? "Running…" : "No Pathway result yet. Set the options on the left and press Run."}</div>`; return; }
  if (st.pop === "pw") { box.innerHTML = popHere(); box = popBox(`Pathway: ${esc(PW_TABS.find(t => t[0] === st.pwTab)[1])} · ${esc(pc[st.pwComp]?.name || "")}`); box.style.overflow = "auto"; }
  const c = pc[st.pwComp];
  ({ ora: pwORA, net: pwNet, gsea: pwGSEA, go: pwGO, slim: pwSlim, over: pwOver })[st.pwTab](box, r, c);
  if (st.pwTab !== "over") pwDrillDraw(box, r, c);
}

/* ---------- shared bits ---------- */
const pwName = pi => (PWR.names && PWR.names[pi]) || P[pi]?.gene || P[pi]?.acc || String(pi);
const pwFDR = v => v == null ? "" : v < 1e-3 ? Number(v).toExponential(1) : fmt(v, 3);
const pwCard = (title, help, body, extra = "") => `<div class="card" style="margin-bottom:10px"><h4>${title}${help ? `<span class="help" data-tip="${esc(help)}">?</span>` : ""}${extra}${isBig($("#popbody")) && st.pop === "pw" ? "" : popBtn("pw")}</h4>${body}</div>`;
function pwBarsDiv(rows, W, o = {}) {   // diverging horizontal bars: rows [{label, v (signed), color, tip, act}]
  const lab = o.lab || 300, rh = 18, H = rows.length * rh + 34, mid = lab + (W - lab - 20) / 2, half = (W - lab - 20) / 2, mx = Math.max(1e-9, ...rows.map(x => Math.abs(x.v)));
  let g = `<line x1="${mid}" y1="6" x2="${mid}" y2="${H - 24}" stroke="#888"/>`;
  rows.forEach((x, i) => { const y = 8 + i * rh, w = Math.abs(x.v) / mx * half, x0 = x.v >= 0 ? mid : mid - w;
    g += `<g ${x.act ? `data-pwdrill="${esc(x.act)}" style="cursor:pointer"` : ""} data-tip="${esc(x.tip || "")}"><rect x="0" y="${y - 2}" width="${W}" height="${rh}" fill="transparent"/>
      <text x="${lab - 6}" y="${y + 11}" text-anchor="end" class="lab" style="font-size:11px">${esc(x.label.length > 52 ? x.label.slice(0, 50) + "…" : x.label)}</text>
      <rect x="${x0}" y="${y}" width="${Math.max(1, w)}" height="${rh - 5}" fill="${x.color}"/>${x.note ? `<text x="${x.v >= 0 ? x0 + w + 3 : mid + 3}" y="${y + 11}" text-anchor="start" style="font-size:10px;fill:#555">${esc(x.note)}</text>` : ""}</g>`; });
  g += `<text x="${mid - half / 2}" y="${H - 8}" text-anchor="middle" style="font-size:11px;fill:#2c6fbb">${esc(o.left || "Down")}</text><text x="${mid + half / 2}" y="${H - 8}" text-anchor="middle" style="font-size:11px;fill:#c0392b">${esc(o.right || "Up")}</text>`;
  if (o.axis) g += `<text x="${mid}" y="${H - 8}" text-anchor="middle" style="font-size:11px">${esc(o.axis)}</text>`;
  return `<svg width="${W}" height="${H}" style="display:block">${g}</svg>`;
}
const pwTermsKey = (dir, t) => `term:${dir}:${t.term}`;
function pwTable(rows, cols, drillOf) {   // rows: objects; cols: [{h, f(row), num, tip}]
  return `<div style="overflow:auto;max-height:${isBig($("#pwbody")) || st.pop === "pw" ? "60vh" : "340px"}"><table class="grid small" style="white-space:nowrap;width:100%"><tr>${cols.map(c => `<th ${c.tip ? `data-tip="${esc(c.tip)}"` : ""}>${c.h}</th>`).join("")}</tr>
    ${rows.map(x => `<tr data-pwdrill="${esc(drillOf(x))}" style="cursor:pointer;${st.pwDrill === drillOf(x) ? "background:#e6f0fb" : ""}">${cols.map(c => `<td class="${c.num ? "num" : ""}" ${c.wrap ? `style="white-space:normal;min-width:${c.wrap}px"` : ""}>${c.f(x)}</td>`).join("")}</tr>`).join("")}</table></div>`;
}
document.addEventListener("click", e => { const el = e.target.closest?.("[data-pwdrill]"); if (!el || st.view !== "pathway") return; st.pwDrill = el.dataset.pwdrill; st.pwDrillProt = null; render(); });

/* ---------- over-representation ---------- */
function pwORA(box, r, c) {
  const src = st.pwSrc || "all", q = (st.pwQ || "").toLowerCase(), ok = t => (src === "all" || t.category === src) && (!q || (t.description + " " + t.term).toLowerCase().includes(q));
  const up = PA(c.up.terms).filter(ok), dn = PA(c.down.terms).filter(ok);
  const srcs = [...new Set([...PA(c.up.terms), ...PA(c.down.terms)].map(t => t.category))];
  const W = Math.min(1100, Math.max(700, box.clientWidth - 30));
  const top = [...dn.slice(0, 12).map(t => ({ label: `${t.description} (${PW_SRC[t.category] || t.category})`, v: -(-Math.log10(t.fdr)), color: "#5b8fd1", note: `${t.hits}/${t.size}`, act: pwTermsKey("down", t), tip: `<b>${esc(t.description)}</b><br>${esc(t.term)} · ${esc(t.source)}<br>Down: ${t.hits} of ${t.size} tested · fold ${t.fold} · FDR ${pwFDR(t.fdr)}` })).reverse(),
    ...up.slice(0, 12).map(t => ({ label: `${t.description} (${PW_SRC[t.category] || t.category})`, v: -Math.log10(t.fdr), color: "#d9534f", note: `${t.hits}/${t.size}`, act: pwTermsKey("up", t), tip: `<b>${esc(t.description)}</b><br>${esc(t.term)} · ${esc(t.source)}<br>Up: ${t.hits} of ${t.size} tested · fold ${t.fold} · FDR ${pwFDR(t.fdr)}` }))];
  const ctl = `<div style="display:flex;gap:8px;align-items:center;padding:4px 10px;flex-wrap:wrap"><select id="pwsrc"><option value="all">All sources</option>${srcs.map(k => `<option value="${k}" ${k === src ? "selected" : ""}>${esc(PW_SRC[k] || k)}</option>`).join("")}</select>
    <input id="pwq" placeholder="Search terms" value="${esc(st.pwQ || "")}" style="width:220px"><span class="ev">${c.tested.toLocaleString()} tested (${c.mapped.toLocaleString()} in STRING)${c.left_out ? `, ${c.left_out} left out` : ""} · Up ${c.up.n} (${c.up.mapped} mapped): ${esc(c.up.note)} · Down ${c.down.n} (${c.down.mapped} mapped): ${esc(c.down.note)}</span></div>`;
  const cols = dir => [{ h: "Term", f: t => `${esc(t.description)} <span class="ev">${esc(t.term)}</span>`, wrap: 260 }, { h: "Source", f: t => esc(PW_SRC[t.category] || t.category) },
    { h: "Hits", num: true, f: t => t.hits, tip: `${dir} proteins in the term` }, { h: "Term size", num: true, f: t => t.size, tip: "tested proteins in the term (background)" },
    { h: "Fold", num: true, f: t => t.fold, tip: "enrichment: share of hits in the term / share of tested proteins in the term" }, { h: "FDR", num: true, f: t => pwFDR(t.fdr) },
    { h: "Proteins", f: t => esc(PA(t.ids).slice(0, 12).map(pwName).join(", ") + (PA(t.ids).length > 12 ? " …" : "")), wrap: 240 }];
  box.innerHTML = pwCard(`Over-representation: ${esc(c.name)}`, "STRING enrichment of the Up and of the Down proteins against the proteins tested in this comparison. Bars: −log10 FDR of the top terms (hits / term size). Click a bar or a row for its proteins on the volcano, in a heatmap and as a table.",
      ctl + (top.length ? pwBarsDiv(top, W, { lab: Math.min(420, W * .45), axis: "−log10 FDR" }) : `<div class="empty">No enriched term${q || src !== "all" ? " matches the filter" : ""}.</div>`)) +
    `<div style="display:flex;gap:10px;flex-wrap:wrap">${[["up", "Up", up], ["down", "Down", dn]].map(([d, l, ts]) => `<div style="flex:1;min-width:480px">${pwCard(`${l}: ${ts.length} terms`, "", ts.length ? pwTable(ts, cols(l), t => pwTermsKey(d, t)) : `<div class="ev" style="padding:8px">${esc(c[d].note)}</div>`)}</div>`).join("")}</div>`;
  $("#pwsrc").onchange = e => { st.pwSrc = e.target.value; render(); };
  $("#pwq").oninput = e => { clearTimeout(pwORA.t); pwORA.t = setTimeout(() => { st.pwQ = e.target.value; render(); const el = $("#pwq"); el.focus(); el.setSelectionRange(el.value.length, el.value.length); }, 300); };
}

/* ---------- network ---------- */
const PW_CL = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#7f7f7f"];
function pwNet(box, r, c) {
  const N = c.network;
  if (!N) { box.innerHTML = pwCard("Network", "", `<div class="empty">Fewer than 2 mapped hits: no network.</div>`); return; }
  const nd = { pi: PA(N.nodes.pi), name: PA(N.nodes.name), fc: PA(N.nodes.fc), p: PA(N.nodes.p), call: PA(N.nodes.call), cl: PA(N.nodes.cluster), deg: PA(N.nodes.degree), x: PA(N.nodes.x), y: PA(N.nodes.y) };
  const ed = { a: PA(N.edges.a), b: PA(N.edges.b), s: PA(N.edges.score) }, n = nd.pi.length, colorBy = st.pwNetCol || "call", showLone = !!st.pwLone, labels = st.pwLabels !== false;
  const sel = st.pwDrill?.startsWith("cl:") ? new Set(PA(PA(N.clusters).find(x => "cl:" + x.cluster === st.pwDrill)?.members)) : st.pwDrill ? new Set(pwDrillMembers(c, st.pwDrill)) : null;
  const vis = i => showLone || nd.deg[i] > 0;
  const big = isBig(box), W = Math.max(600, Math.min(big ? 1400 : 1000, box.clientWidth - (big ? 380 : 340))), H = big ? Math.max(520, box.clientHeight - 120) : 560;
  const idx = [...Array(n).keys()].filter(vis), xs = idx.map(i => nd.x[i]), ys = idx.map(i => nd.y[i]);
  const zk = `pwnet:${st.pwComp}:${showLone}`, Z = zoomOf(zk);
  const xr = Z ? Z.xr : [Math.min(...xs), Math.max(...xs)], yr = Z ? Z.yr : [Math.min(...ys), Math.max(...ys)], m = 24;
  const sx = (xr[1] - xr[0]) || 1, sy = (yr[1] - yr[0]) || 1;
  const fr = { X: x => m + (x - xr[0]) / sx * (W - 2 * m), Y: y => H - m - (y - yr[0]) / sy * (H - 2 * m) };
  const l2 = f => f > 0 ? Math.log2(f) : -Math.log2(-f), rad = i => 4 + Math.min(8, Math.abs(l2(nd.fc[i])) * 2);
  const col = i => colorBy === "cluster" ? (nd.cl[i] ? PW_CL[(nd.cl[i] - 1) % PW_CL.length] : "#ccc") : nd.call[i] > 0 ? "#d9534f" : "#5b8fd1";
  let g = "";
  for (let e = 0; e < ed.a.length; e++) { const a = ed.a[e], b = ed.b[e]; if (!vis(a) || !vis(b)) continue;
    const hi = sel && sel.has(nd.pi[a]) && sel.has(nd.pi[b]);
    g += `<line x1="${fr.X(nd.x[a]).toFixed(1)}" y1="${fr.Y(nd.y[a]).toFixed(1)}" x2="${fr.X(nd.x[b]).toFixed(1)}" y2="${fr.Y(nd.y[b]).toFixed(1)}" stroke="${hi ? "#333" : "#999"}" stroke-opacity="${(sel && !hi ? .12 : .25 + .6 * ed.s[e])}" stroke-width="${.5 + 2 * ed.s[e]}"/>`; }
  idx.forEach(i => { const pi = nd.pi[i], dim = sel && !sel.has(pi), X = fr.X(nd.x[i]), Y = fr.Y(nd.y[i]);
    g += `<g data-pwnode="${pi}" style="cursor:pointer" data-tip="<b>${esc(nd.name[i])}</b> ${esc(P[pi]?.acc || "")}<br>${esc(P[pi]?.desc || "")}<br>FC ${fmtFC(nd.fc[i])} · p ${fmtP(nd.p[i])} · ${nd.call[i] > 0 ? "Up" : "Down"}<br>${nd.deg[i]} interaction${nd.deg[i] === 1 ? "" : "s"}${nd.cl[i] ? ` · cluster ${nd.cl[i]}` : ""}">
      <circle cx="${X.toFixed(1)}" cy="${Y.toFixed(1)}" r="${rad(i)}" fill="${col(i)}" fill-opacity="${dim ? .2 : .9}" stroke="${pi === st.cmpProt ? "#000" : "#fff"}" stroke-width="${pi === st.cmpProt ? 2.5 : 1}"/>
      ${labels && (!dim) ? `<text x="${(X + rad(i) + 2).toFixed(1)}" y="${(Y + 3).toFixed(1)}" style="font-size:${big ? 11 : 9.5}px;fill:#222;pointer-events:none">${esc(nd.name[i])}</text>` : ""}</g>`; });
  const clist = PA(N.clusters).map(x => `<tr data-pwdrill="cl:${x.cluster}" style="cursor:pointer;${st.pwDrill === "cl:" + x.cluster ? "background:#e6f0fb" : ""}"><td><span style="display:inline-block;width:10px;height:10px;background:${PW_CL[(x.cluster - 1) % PW_CL.length]}"></span> ${x.cluster}</td><td class="num">${x.size}</td><td style="white-space:normal">${PA(x.terms).length ? PA(x.terms).map(esc).join("<br>") : `<span class="ev">nothing enriched</span>`}</td></tr>`).join("");
  const nUp = nd.call.filter(x => x > 0).length, lone = nd.deg.filter(d => !d).length;
  box.innerHTML = pwCard(`STRING network: ${esc(c.name)}`, `The hits (Up red, Down blue; size = fold change) with STRING interactions of confidence ≥ ${N.score} (${N.type}). Clusters: Louvain on the confidence scores; clusters of 5+ proteins are tested for what they are enriched for. Click a protein for its view, a cluster for its members. Drag a rectangle to zoom in; double-click to zoom out.`,
    `<div style="display:flex;gap:10px;align-items:center;padding:4px 10px;flex-wrap:wrap">
      <select id="pwnetcol"><option value="call">Colour: Up / Down</option><option value="cluster" ${colorBy === "cluster" ? "selected" : ""}>Colour: cluster</option></select>
      <label><input type="checkbox" id="pwlone" ${showLone ? "checked" : ""}> proteins without interactions (${lone})</label><label><input type="checkbox" id="pwlab" ${labels ? "checked" : ""}> names</label>
      <span class="ev">${n} proteins (${nUp} Up, ${n - nUp} Down)${N.shown < N.of ? `: the ${N.shown} with the smallest p of ${N.of} hits` : ""} · ${ed.a.length} interactions${zoomNote(zk)}</span>
      ${N.link ? `<a href="${esc(N.link)}" target="_blank" rel="noopener" style="margin-left:auto">Open in STRING ↗</a>` : ""}</div>
    <div style="display:flex;gap:10px;align-items:flex-start"><div class="scat" id="pwnet" style="position:relative;width:${W}px;height:${H}px;border:1px solid #eee"><svg width="${W}" height="${H}" style="display:block">${g}</svg></div>
      <div style="flex:1;min-width:260px"><table class="grid small" style="width:100%"><tr><th>Cluster</th><th>Size</th><th>Enriched for (top 3)</th></tr>${clist || `<tr><td colspan="3" class="ev">No cluster of 5 or more proteins.</td></tr>`}</table>
        <div id="pwnprot" style="margin-top:8px"></div></div></div>`);
  $("#pwnetcol").onchange = e => { st.pwNetCol = e.target.value; render(); };
  $("#pwlone").onchange = e => { st.pwLone = e.target.checked; st.zoom = null; render(); };
  $("#pwlab").onchange = e => { st.pwLabels = e.target.checked; render(); };
  const scat = $("#pwnet");
  boxZoom(scat, fr, zk, xr, yr, e => { const g_ = e.target.closest?.("[data-pwnode]"); if (g_) { st.cmpProt = +g_.dataset.pwnode; render(); } });
  if (st.cmpProt != null && nd.pi.includes(st.cmpProt)) pwProtView($("#pwnprot"), r, c);
}
function pwProtView(el, r, c) {   // the protein view of the result's comparison (by name)
  const k = (st.proc.stats.comps || []).findIndex(cp => compName(cp) === c.name);
  protPanel(el, r, k >= 0 && r.comps?.[k] ? k : null);
}

/* ---------- GSEA ---------- */
function pwGSEA(box, r, c) {
  const G = c.gsea;
  if (!G) { box.innerHTML = pwCard("GSEA", "", `<div class="empty">GSEA was not run (switched off, or STRING's annotation file is not available).</div>`); return; }
  const ts = PA(G.terms), sig = ts.filter(t => t.fdr <= (PWR.settings?.fdr ?? .05)), src = st.pwSrc || "all", q = (st.pwQ || "").toLowerCase();
  const ok = t => (src === "all" || t.category === src) && (!q || (t.description + " " + t.term).toLowerCase().includes(q));
  const show = (st.pwAllG ? ts : sig).filter(ok), W = Math.min(1100, Math.max(700, box.clientWidth - 30));
  const bars = [...show.filter(t => t.NES < 0).slice(0, 12).reverse(), ...show.filter(t => t.NES > 0).slice(0, 12)].sort((a, b) => a.NES - b.NES)
    .map(t => ({ label: `${t.description} (${PW_SRC[t.category] || t.category})`, v: t.NES, color: t.NES > 0 ? "#d9534f" : "#5b8fd1", note: pwFDR(t.fdr), act: "gsea:" + t.term, tip: `<b>${esc(t.description)}</b><br>NES ${t.NES} · FDR ${pwFDR(t.fdr)} · ${t.size} tested proteins` }));
  const srcs = [...new Set(ts.map(t => t.category))];
  const cols = [{ h: "Gene set", f: t => `${esc(t.description)} <span class="ev">${esc(t.term)}</span>`, wrap: 260 }, { h: "Source", f: t => esc(PW_SRC[t.category] || t.category) },
    { h: "Size", num: true, f: t => t.size, tip: "tested proteins in the set" }, { h: "NES", num: true, f: t => `<span style="color:${t.NES > 0 ? "#c0392b" : "#2c6fbb"}">${t.NES}</span>`, tip: "normalized enrichment score: + higher in the numerator, − lower" },
    { h: "p", num: true, f: t => fmtP(t.p) }, { h: "FDR", num: true, f: t => pwFDR(t.fdr) }, { h: "Leading edge", f: t => esc(PA(t.leading).slice(0, 10).map(pwName).join(", ") + (PA(t.leading).length > 10 ? " …" : "")), wrap: 220 }];
  box.innerHTML = pwCard(`GSEA: ${esc(c.name)}`, "Every tested protein ranked by sign(FC) × −log10 p (no cutoff); fgsea on STRING's annotation of the species. NES > 0: the set sits towards the proteins higher in the numerator. Finds sets where many proteins shift a little; say so when it finds what the over-representation (few hits) misses. Click a bar or row for the running-score plot and its proteins.",
    `<div style="display:flex;gap:8px;align-items:center;padding:4px 10px;flex-wrap:wrap"><select id="pwsrc"><option value="all">All sources</option>${srcs.map(k => `<option value="${k}" ${k === src ? "selected" : ""}>${esc(PW_SRC[k] || k)}</option>`).join("")}</select>
      <input id="pwq" placeholder="Search gene sets" value="${esc(st.pwQ || "")}" style="width:220px"><label><input type="checkbox" id="pwallg" ${st.pwAllG ? "checked" : ""}> also sets above the FDR cutoff (top 300)</label><span class="ev">${esc(G.note)} · ${G.n.toLocaleString()} ranked proteins</span></div>
    ${bars.length ? pwBarsDiv(bars, W, { lab: Math.min(420, W * .45), axis: "NES", left: "lower in the numerator", right: "higher in the numerator" }) : `<div class="empty">No gene set passes the FDR cutoff.</div>`}
    <div id="pwes"></div>${pwTable(show, cols, t => "gsea:" + t.term)}`);
  $("#pwsrc").onchange = e => { st.pwSrc = e.target.value; render(); };
  $("#pwq").oninput = e => { clearTimeout(pwGSEA.t); pwGSEA.t = setTimeout(() => { st.pwQ = e.target.value; render(); const el = $("#pwq"); el.focus(); el.setSelectionRange(el.value.length, el.value.length); }, 300); };
  $("#pwallg").onchange = e => { st.pwAllG = e.target.checked; render(); };
  const t = st.pwDrill?.startsWith("gsea:") && ts.find(x => "gsea:" + x.term === st.pwDrill);
  if (t) $("#pwes").innerHTML = pwRunning(G, t, Math.min(900, W));
}
function pwRunning(G, t, W) {   // the classic running enrichment score: up by |stat| / sum over the set at a member, down by 1 / (N - n) elsewhere
  const stat = PA(G.ranked_stat), N = stat.length, ranks = new Set(PA(t.ranks)), nS = ranks.size, sum = PA(t.ranks).reduce((s, k) => s + Math.abs(stat[k]), 0) || 1;
  let es = 0, best = 0; const pts = [];
  for (let k = 0; k < N; k++) { es += ranks.has(k) ? Math.abs(stat[k]) / sum : -1 / Math.max(1, N - nS); if (Math.abs(es) > Math.abs(best)) best = es; if (k % Math.max(1, Math.floor(N / 900)) === 0 || ranks.has(k)) pts.push([k, es]); }
  const H = 220, m = { l: 50, r: 10, t: 10, b: 60 }, lo = Math.min(0, ...pts.map(p => p[1])), hi = Math.max(0, ...pts.map(p => p[1]));
  const X = k => m.l + k / (N - 1) * (W - m.l - m.r), Y = v => m.t + (hi - v) / ((hi - lo) || 1) * (H - m.t - m.b - 30);
  let g = `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(0)}" y2="${Y(0)}" stroke="#888"/><path d="M${pts.map(p => `${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join("L")}" fill="none" stroke="#2e9d2e" stroke-width="2"/>`;
  PA(t.ranks).forEach(k => g += `<line x1="${X(k).toFixed(1)}" x2="${X(k).toFixed(1)}" y1="${H - m.b - 22}" y2="${H - m.b - 6}" stroke="#000" stroke-width=".6"/>`);
  const grad = `<defs><linearGradient id="pwgr"><stop offset="0" stop-color="#d9534f"/><stop offset=".5" stop-color="#fff"/><stop offset="1" stop-color="#5b8fd1"/></linearGradient></defs>`;
  g += `${grad}<rect x="${m.l}" y="${H - m.b}" width="${W - m.l - m.r}" height="8" fill="url(#pwgr)"/><text x="${m.l}" y="${H - m.b + 22}" style="font-size:10px">higher in the numerator</text><text x="${W - m.r}" y="${H - m.b + 22}" text-anchor="end" style="font-size:10px">lower in the numerator</text>`;
  g += `<text x="12" y="${(m.t + H - m.b) / 2}" transform="rotate(-90 12 ${(m.t + H - m.b) / 2})" text-anchor="middle" style="font-size:11px">enrichment score</text><text x="${m.l + 4}" y="${m.t + 10}" style="font-size:11px"><tspan font-weight="bold">${esc(t.description)}</tspan> · ES ${fmt(best, 2)} · NES ${t.NES} · FDR ${pwFDR(t.fdr)} · ${nS} of ${N.toLocaleString()} ranked proteins</text>`;
  return `<svg width="${W}" height="${H}" style="display:block;margin:6px 10px">${g}</svg>`;
}

/* ---------- GO (topGO) ---------- */
function pwGO(box, r, c) {
  if (!c.go) { box.innerHTML = pwCard("GO (topGO)", "", `<div class="empty">topGO was not run (switched off, GO off, or no annotation file).</div>`); return; }
  const ont = st.pwOnt || "BP", reps = st.pwReps !== false, W = Math.min(1100, Math.max(700, box.clientWidth - 30)), O = { BP: "biological process", MF: "molecular function", CC: "cellular component" };
  const part = d => { const ts = PA(c.go[ont]?.[d]?.terms); return { ts, note: c.go[ont]?.[d]?.note || "" }; };
  const up = part("up"), dn = part("down"), grpN = ts => { const n = {}; ts.forEach(t => n[t.group] = (n[t.group] || 0) + 1); return n; };
  const nu = grpN(up.ts), nd_ = grpN(dn.ts), rp = (ts) => reps ? ts.filter(t => t.representative) : ts;
  const bars = [...rp(dn.ts).slice(0, 12).reverse().map(t => ({ label: t.description, v: Math.log10(t.p), color: "#5b8fd1", note: `${t.hits}/${t.annotated}${reps && nd_[t.group] > 1 ? ` +${nd_[t.group] - 1}` : ""}`, act: `go:down:${ont}:${t.term}`, tip: `<b>${esc(t.description)}</b> ${esc(t.term)}<br>Down: ${t.hits} of ${t.annotated} · fold ${t.fold} · weight01 p ${fmtP(t.p)} (classic ${fmtP(t.p_classic)})` })),
    ...rp(up.ts).slice(0, 12).map(t => ({ label: t.description, v: -Math.log10(t.p), color: "#d9534f", note: `${t.hits}/${t.annotated}${reps && nu[t.group] > 1 ? ` +${nu[t.group] - 1}` : ""}`, act: `go:up:${ont}:${t.term}`, tip: `<b>${esc(t.description)}</b> ${esc(t.term)}<br>Up: ${t.hits} of ${t.annotated} · fold ${t.fold} · weight01 p ${fmtP(t.p)} (classic ${fmtP(t.p_classic)})` }))];
  const cols = d => [{ h: "Group", num: true, f: t => t.representative ? `<b>${t.group}</b>` : t.group, tip: "similar terms share a group; bold: the group's most significant term" },
    { h: "GO term", f: t => `${t.representative ? "<b>" : ""}${esc(t.description)}${t.representative ? "</b>" : ""} <span class="ev">${esc(t.term)}</span>`, wrap: 260 },
    { h: "Hits", num: true, f: t => t.hits }, { h: "Annotated", num: true, f: t => t.annotated, tip: "tested proteins with this term (or a child term)" }, { h: "Fold", num: true, f: t => t.fold },
    { h: "weight01 p", num: true, f: t => fmtP(t.p) }, { h: "classic p", num: true, f: t => fmtP(t.p_classic), tip: "Fisher's test without the hierarchy, for comparison" },
    { h: "Proteins", f: t => esc(PA(t.ids).slice(0, 10).map(pwName).join(", ") + (PA(t.ids).length > 10 ? " …" : "")), wrap: 200 }];
  box.innerHTML = pwCard(`GO with the hierarchy (topGO weight01): ${esc(c.name)}`, "Up and Down separately against the tested proteins. weight01 discounts a parent term whose signal comes from a child term, so the list is short and specific. Similar terms (GOSemSim Wang similarity) are grouped; the bars show each group's most significant term, '+n' its similar terms. p is not FDR-corrected (topGO's authors' advice).",
    `<div style="display:flex;gap:8px;align-items:center;padding:4px 10px;flex-wrap:wrap"><select id="pwont">${Object.entries(O).map(([k, l]) => `<option value="${k}" ${k === ont ? "selected" : ""}>${l}</option>`).join("")}</select>
      <label><input type="checkbox" id="pwreps" ${reps ? "checked" : ""}> one bar per group of similar terms</label><span class="ev">Up: ${esc(up.note)} · Down: ${esc(dn.note)}</span></div>
    ${bars.length ? pwBarsDiv(bars, W, { lab: Math.min(420, W * .45), axis: "−log10 weight01 p" }) : `<div class="empty">No GO term passes.</div>`}`) +
    `<div style="display:flex;gap:10px;flex-wrap:wrap">${[["up", "Up", up], ["down", "Down", dn]].map(([d, l, x]) => `<div style="flex:1;min-width:480px">${pwCard(`${l}: ${x.ts.length} terms`, "", x.ts.length ? pwTable(x.ts, cols(l), t => `go:${d}:${ont}:${t.term}`) : `<div class="ev" style="padding:8px">${esc(x.note)}</div>`)}</div>`).join("")}</div>`;
  $("#pwont").onchange = e => { st.pwOnt = e.target.value; st.pwDrill = null; render(); };
  $("#pwreps").onchange = e => { st.pwReps = e.target.checked; render(); };
}

/* ---------- GO slim ---------- */
function pwSlim(box, r, c) {
  if (!c.slim) { box.innerHTML = pwCard("GO slim", "", `<div class="empty">The GO slim profile was not made (switched off, GO off, or no annotation file).</div>`); return; }
  const ont = st.pwOnt || "BP", S = c.slim[ont] || {}, ts = PA(S.terms).slice(0, 30), W = Math.min(1000, Math.max(640, box.clientWidth - 30)), lab = 290, rh = 26;
  const mx = Math.max(1, ...ts.flatMap(t => [t.pct_tested, t.pct_up, t.pct_down])), bw = W - lab - 70, H = ts.length * rh + 40, X = v => lab + v / mx * bw;
  let g = "";
  ts.forEach((t, i) => { const y = 6 + i * rh, star = f => f != null && f <= .05 ? " *" : "";
    g += `<g data-pwdrill="slim:${ont}:${t.term}" style="cursor:pointer" data-tip="<b>${esc(t.description)}</b> ${esc(t.term)}<br>tested ${t.tested} (${t.pct_tested}%) · Up ${t.up} (${t.pct_up}%, FDR ${pwFDR(t.fdr_up)}) · Down ${t.down} (${t.pct_down}%, FDR ${pwFDR(t.fdr_down)})">
      <rect x="0" y="${y - 2}" width="${W}" height="${rh}" fill="${st.pwDrill === `slim:${ont}:${t.term}` ? "#e6f0fb" : "transparent"}"/><text x="${lab - 6}" y="${y + 13}" text-anchor="end" style="font-size:11px">${esc(t.description)}</text>
      <rect x="${lab}" y="${y}" width="${X(t.pct_tested) - lab}" height="7" fill="#aaa"/><rect x="${lab}" y="${y + 7}" width="${X(t.pct_up) - lab}" height="7" fill="#d9534f"/><rect x="${lab}" y="${y + 14}" width="${X(t.pct_down) - lab}" height="7" fill="#5b8fd1"/>
      <text x="${X(Math.max(t.pct_tested, t.pct_up, t.pct_down)) + 4}" y="${y + 14}" style="font-size:10px;fill:#555">${t.pct_up.toFixed(0)}${star(t.fdr_up)} / ${t.pct_down.toFixed(0)}${star(t.fdr_down)}</text></g>`; });
  g += `<text x="${lab + bw / 2}" y="${H - 6}" text-anchor="middle" style="font-size:11px">% of the annotated proteins (grey tested ${S.annotated}, red Up ${S.up}, blue Down ${S.down}); * FDR ≤ 0.05</text>`;
  box.innerHTML = pwCard(`GO slim profile: ${esc(c.name)}`, "The GO Consortium's generic slim: broad categories (a protein counts in every category above its terms). The share of the annotated tested, Up and Down proteins in each; Fisher's test (Up or Down v tested), BH within the ontology. A descriptive overview for reports; the specific answer is in topGO and the over-representation. Click a category for its proteins.",
    `<div style="padding:4px 10px"><select id="pwont">${[["BP", "biological process"], ["MF", "molecular function"], ["CC", "cellular component"]].map(([k, l]) => `<option value="${k}" ${k === ont ? "selected" : ""}>${l}</option>`).join("")}</select> <span class="ev">the 30 largest categories</span></div>
    <svg width="${W}" height="${H}" style="display:block">${g}</svg>`);
  $("#pwont").onchange = e => { st.pwOnt = e.target.value; st.pwDrill = null; render(); };
}

/* ---------- overview across comparisons ---------- */
function pwOver(box, r) {
  const pc = PA(PWR.comps), kind = st.pwOverKind || "ora", W0 = box.clientWidth - 30;
  const cols = [], cell = new Map(), terms = new Map();
  pc.forEach((c, k) => {
    if (kind === "ora") [["up", "Up"], ["down", "Down"]].forEach(([d, l]) => { const j = cols.length; cols.push(`${c.name} ${l}`);
      PA(c[d].terms).forEach((t, n) => { if (n < 6) terms.set(t.term, t.description); cell.set(t.term + "|" + j, { v: -Math.log10(t.fdr), s: t.hits, dir: d === "up" ? 1 : -1, tip: `${t.hits}/${t.size} · FDR ${pwFDR(t.fdr)}` }); }); });
    else if (kind === "gsea" && c.gsea) { const j = cols.length; cols.push(c.name);
      const sig = PA(c.gsea.terms).filter(t => t.fdr <= (PWR.settings?.fdr ?? .05));
      [...sig.filter(t => t.NES > 0).slice(0, 5), ...sig.filter(t => t.NES < 0).slice(0, 5)].forEach(t => terms.set(t.term, t.description));
      PA(c.gsea.terms).forEach(t => cell.set(t.term + "|" + j, { v: -Math.log10(t.fdr), s: Math.abs(t.NES) * 4, dir: Math.sign(t.NES), tip: `NES ${t.NES} · FDR ${pwFDR(t.fdr)}` })); }
    else if (kind === "go" && c.go) [["up", "Up"], ["down", "Down"]].forEach(([d, l]) => { const j = cols.length; cols.push(`${c.name} ${l}`);
      PA(c.go.BP?.[d]?.terms).filter(t => t.representative).forEach((t, n) => { if (n < 6) terms.set(t.term, t.description); });
      PA(c.go.BP?.[d]?.terms).forEach(t => cell.set(t.term + "|" + j, { v: -Math.log10(t.p), s: t.hits, dir: d === "up" ? 1 : -1, tip: `${t.hits}/${t.annotated} · weight01 p ${fmtP(t.p)}` })); });
  });
  const tl = [...terms.entries()], lab = 330, cw = Math.max(70, Math.min(140, (W0 - lab) / Math.max(1, cols.length))), rh = 22, top = 110, W = lab + cols.length * cw + 160, H = top + tl.length * rh + 30;
  const mx = Math.max(1, ...[...cell.values()].map(x => x.v)), smx = Math.max(1, ...[...cell.values()].map(x => x.s));
  let g = cols.map((h, j) => `<text transform="translate(${lab + j * cw + cw / 2},${top - 8}) rotate(-35)" style="font-size:11px">${esc(h)}</text>`).join("");
  tl.forEach(([t, d], i) => { const y = top + i * rh + rh / 2; g += `<text x="${lab - 8}" y="${y + 4}" text-anchor="end" style="font-size:11px">${esc(d.length > 50 ? d.slice(0, 48) + "…" : d)}</text><line x1="${lab}" x2="${lab + cols.length * cw}" y1="${y}" y2="${y}" stroke="#f0f0f0"/>`;
    cols.forEach((h, j) => { const x = cell.get(t + "|" + j); if (!x) return; const a = Math.min(1, .25 + .75 * x.v / mx);
      g += `<circle cx="${lab + j * cw + cw / 2}" cy="${y}" r="${3 + 7 * Math.sqrt(x.s / smx)}" fill="${x.dir > 0 ? "#d9534f" : "#5b8fd1"}" fill-opacity="${a}" data-tip="<b>${esc(d)}</b><br>${esc(h)}: ${esc(x.tip)}"/>`; }); });
  box.innerHTML = pwCard("Overview across comparisons", "The top terms of every comparison side by side: colour = direction (red Up / higher, blue Down / lower), darker = more significant, size = hits (GSEA: |NES|). Terms that recur across comparisons stand out.",
    `<div style="padding:4px 10px"><select id="pwok">${[["ora", "Over-representation (top 6 per direction)"], ["gsea", "GSEA (top 5 each way)"], ["go", "GO biological process, topGO (top 6 groups)"]].map(([k, l]) => `<option value="${k}" ${k === kind ? "selected" : ""}>${l}</option>`).join("")}</select></div>
    ${tl.length ? `<div style="overflow:auto"><svg width="${W}" height="${H}" style="display:block">${g}</svg></div>` : `<div class="empty">Nothing to show.</div>`}`);
  $("#pwok").onchange = e => { st.pwOverKind = e.target.value; render(); };
}

/* ---------- drill-down: a term's (or cluster's) tested proteins on the volcano, in a heatmap and as a table ---------- */
function pwDrillMembers(c, key) {
  if (!key) return [];
  const [kind, a, b, ...rest] = key.split(":");
  if (kind === "term") return PA(c.members?.[key.slice(5 + a.length + 1)]);
  if (kind === "gsea") return PA(c.members?.[key.slice(5)]);
  if (kind === "cl") return PA(PA(c.network?.clusters).find(x => String(x.cluster) === a)?.members);
  if (kind === "go") { const t = PA(c.go?.[b]?.[a]?.terms).find(x => x.term === rest.join(":")); return PA(t?.members); }
  if (kind === "slim") { const t = PA(c.slim?.[a]?.terms).find(x => x.term === b + ":" + rest.join(":")); return PA(t?.members); }
  return [];
}
function pwDrillTitle(c, key) {
  const [kind, a, b, ...rest] = key.split(":");
  if (kind === "term") { const t = PA(c[a]?.terms).find(x => x.term === key.slice(5 + a.length + 1)); return t ? `${t.description} (${PW_SRC[t.category] || t.category}; ${a === "up" ? "Up" : "Down"} hits ${t.hits})${PA(c.partial).includes(t.term) ? " · members: the hits only (KEGG and terms STRING's file lacks)" : ""}` : key; }
  if (kind === "gsea") { const t = PA(c.gsea?.terms).find(x => "gsea:" + x.term === key); return t ? `${t.description} (GSEA, NES ${t.NES})` : key; }
  if (kind === "cl") return `Network cluster ${a}`;
  if (kind === "go") { const t = PA(c.go?.[b]?.[a]?.terms).find(x => x.term === rest.join(":")); return t ? `${t.description} (GO ${b}, ${a})` : key; }
  if (kind === "slim") { const t = PA(c.slim?.[a]?.terms).find(x => x.term === b + ":" + rest.join(":")); return t ? `${t.description} (GO slim ${a})` : key; }
  return key;
}
function pwDrillDraw(box, r, c) {
  const key = st.pwDrill; if (!key || !c) return;
  const mem = new Set(pwDrillMembers(c, key)), k = (st.proc.stats.comps || []).findIndex(cp => compName(cp) === c.name), C = k >= 0 ? r.comps?.[k] : null;
  const rows = Array.from(r.prot.rows), pos = new Map(rows.map((pi, i) => [pi, i])), mi = [...mem].map(pi => pos.get(pi)).filter(i => i != null);
  const d = document.createElement("div"); d.id = "pwdrill";
  if (!C) { d.innerHTML = pwCard(`Proteins: ${esc(pwDrillTitle(c, key))}`, "", `<div class="ev" style="padding:8px">The comparison ${esc(c.name)} is no longer applied.</div>`); box.appendChild(d); return; }
  const l2 = f => f > 0 ? Math.log2(f) : -Math.log2(-f), mm = INPUT.m;
  mi.sort((x, y) => (C.p[x] || 1) - (C.p[y] || 1));
  const tbl = `<div style="overflow:auto;max-height:420px"><table class="grid small" style="white-space:nowrap"><tr><th>Protein</th><th>Accession</th><th>FC</th><th>p</th><th>Call</th></tr>${mi.map(i => { const pi = rows[i];
    return `<tr data-pwprot="${pi}" style="cursor:pointer;${pi === st.cmpProt ? "background:#e6f0fb" : ""}"><td>${esc(pwName(pi))}</td><td>${esc(P[pi].acc)}</td><td class="num">${fmtFC(C.fc[i])}</td><td class="num">${fmtP(C.p[i])}</td><td>${callTxt(C.call[i] || 0)}</td></tr>`; }).join("")}</table></div>`;
  d.innerHTML = pwCard(`Proteins of: ${esc(pwDrillTitle(c, key))}`, "The term's proteins among those tested in this comparison: on the volcano (coloured; grey = the other tested proteins), in a heatmap of the comparison's samples (z-score per protein; the 60 with the smallest p) and as a table. Click a protein for its view.",
    `<div class="ev" style="padding:2px 10px">${mi.length} tested protein${mi.length === 1 ? "" : "s"} · ${mi.filter(i => C.call[i] > 0).length} Up, ${mi.filter(i => C.call[i] < 0).length} Down <button class="btn" data-pwclose style="margin-left:8px">Close</button></div>
    <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:flex-start;padding:4px 10px"><div id="pwdv"></div><div id="pwdh"></div><div style="min-width:320px">${tbl}</div><div id="pwdp" style="width:440px"></div></div>`);
  box.appendChild(d);
  // volcano
  const n = rows.length, xs = new Float32Array(n).fill(NaN), ys = new Float32Array(n).fill(NaN);
  for (let i = 0; i < n; i++) if (C.keepMF[i] && C.p[i] === C.p[i]) { xs[i] = l2(C.fc[i]); ys[i] = -Math.log10(C.p[i]); }
  const zk = `pwvolc:${key}`, Z = zoomOf(zk), xm = Math.max(2, QS.quantile(QS.sortNum(QS.finite(Array.from(xs, Math.abs))), .999) * 1.05), ymax = Math.max(3, QS.quantile(QS.sortNum(QS.finite(ys)), .999) * 1.08);
  const xr = Z ? Z.xr : [-xm, xm], yr = Z ? Z.yr : [0, ymax], inm = new Uint8Array(n); mi.forEach(i => inm[i] = 1);
  const el = $("#pwdv"), fr = QC_.scatter(el, 380, 340, xs, ys, { xl: "log2 fold change", yl: "-log10 p", xr, yr, color: i => "#c8c8c8", alpha: .5, r: 1.6 });
  const sv = el.querySelector("svg"); let over = "";
  mi.forEach(i => { if (xs[i] !== xs[i]) return; const X = fr.X(Math.max(xr[0], Math.min(xr[1], xs[i]))), Y = fr.Y(Math.max(yr[0], Math.min(yr[1], ys[i])));
    over += `<circle cx="${X}" cy="${Y}" r="${rows[i] === st.cmpProt ? 6 : 3.5}" fill="${C.call[i] > 0 ? "#d9534f" : C.call[i] < 0 ? "#5b8fd1" : "#555"}" stroke="${rows[i] === st.cmpProt ? "#000" : "#fff"}" stroke-width="${rows[i] === st.cmpProt ? 2 : .6}" data-pwprot="${rows[i]}" style="cursor:pointer" data-tip="<b>${esc(pwName(rows[i]))}</b><br>FC ${fmtFC(C.fc[i])} · p ${fmtP(C.p[i])}"/>`; });
  sv.insertAdjacentHTML("beforeend", over);
  el.insertAdjacentHTML("beforeend", `<div class="plotnote">${zoomNote(zk).replace(/^ · /, "")}</div>`);
  boxZoom(el.querySelector(".scat"), fr, zk, xr, yr, e => { const t = e.target.closest?.("[data-pwprot]"); if (t) { st.cmpProt = +t.dataset.pwprot; render(); } });
  // heatmap: the comparison's samples (+ SPQC), z-score per protein
  const side = [...[].concat(C.num), ...[].concat(C.den)], as = INPUT.cols.map((j, a) => side.includes(sGroup(j).name) ? a : -1).filter(a => a >= 0);
  const hm = mi.slice(0, 60);
  if (hm.length && as.length) { const cwid = Math.max(12, Math.min(26, 300 / as.length)), ch = 12, lab = 90, top = 60, W = lab + as.length * cwid + 10, H = top + hm.length * ch + 6;
    let g = as.map((a, j) => `<text transform="translate(${lab + j * cwid + cwid / 2},${top - 4}) rotate(-60)" style="font-size:9px;fill:${sColor(INPUT.cols[a])}">${esc(sLabel(INPUT.cols[a]))}</text>`).join("");
    hm.forEach((i, y) => { const v = as.map(a => r.prot.M[i * mm + a]), f = v.filter(x => x === x), mu = f.reduce((s, x) => s + x, 0) / (f.length || 1), sd = Math.sqrt(f.reduce((s, x) => s + (x - mu) ** 2, 0) / Math.max(1, f.length - 1)) || 1;
      g += `<text x="${lab - 4}" y="${top + y * ch + 9}" text-anchor="end" style="font-size:9px">${esc(pwName(rows[i]).slice(0, 14))}</text>`;
      v.forEach((x, j) => { const z = x === x ? (x - mu) / sd : NaN, t = Math.max(-2, Math.min(2, z)) / 2;
        const col = z !== z ? "#eee" : t > 0 ? `rgb(${255},${Math.round(255 - 180 * t)},${Math.round(255 - 180 * t)})` : `rgb(${Math.round(255 + 180 * t)},${Math.round(255 + 120 * t)},255)`;
        g += `<rect x="${lab + j * cwid}" y="${top + y * ch}" width="${cwid - .5}" height="${ch - .5}" fill="${col}" data-pwprot="${rows[i]}" style="cursor:pointer" data-tip="<b>${esc(pwName(rows[i]))}</b> · ${esc(sLabel(INPUT.cols[as[j]]))}<br>z ${fmt(z, 2)} · log2 ${fmt(x, 2)}"/>`; }); });
    $("#pwdh").innerHTML = `<svg width="${W}" height="${H}" style="display:block">${g}</svg>`; }
  $$("[data-pwprot]", d).forEach(t => t.onclick = e => { e.stopPropagation(); st.cmpProt = +t.dataset.pwprot; render(); });
  $("[data-pwclose]", d).onclick = () => { st.pwDrill = null; render(); };
  if (st.cmpProt != null && mem.has(st.cmpProt)) protPanel($("#pwdp"), r, k);
}

/* ---------- for Publish: the Excel sheets (as DPDP's Pathway_STRING_<norm>.xlsx), the methods text, and every protein's GO slim
   categories (Scaffold's GO annotation columns and GO filter: the Final data table) ---------- */
function pwSlimBy() {
  if (!PWR?.slim_all) return null; if (PWR._slimBy) return PWR._slimBy;
  const out = {}; ["BP", "MF", "CC"].forEach(o => { const m = new Map(); PA(PWR.slim_all[o]).forEach(t => PA(t.members).forEach(pi => { if (!m.has(pi)) m.set(pi, []); m.get(pi).push(t.name); })); out[o] = m; });
  return (PWR._slimBy = out);
}
function pwSheets(S_, Nm) {
  const R = PWR, s = R.settings || {}, sh = [], pc = PA(R.comps), names = ids => PA(ids).map(pwName).join(", ");
  const about = [["Made", R.made], ["STRING version", R.string?.version], ["STRING address", R.string?.base], ["Species (NCBI taxon)", String(R.species)],
    ["Proteins in STRING", `${R.mapped} of ${R.sent}`], ["Background", "the proteins tested in each comparison"],
    ["Hits", s.hits === "custom" ? `custom: ${s.pType} p <= ${s.pCut}, fold change >= ${s.fcCut}` : "the Compare calls"],
    ["Only this organism", String(!!s.speciesOnly)], ["Added material left out", String(!!s.leaveAdded)],
    ["Databases", PA(R.categories).map(k => PW_SRC[k] || k).join(", ")], ["FDR cutoff", String(s.fdr)], ["Minimum hits", String(s.minGenes)],
    ["GSEA", s.gsea ? `fgsea multilevel (eps 1e-10), rank sign(FC) x -log10 p, gene sets ${s.gseaMin}-${s.gseaMax}` : "not run"],
    ["topGO", s.topgo ? `weight01 Fisher, p <= ${s.topgoP}, groups GOSemSim Wang >= ${s.topgoSim}` : "not run"], ["GO slim", s.goslim ? "GO Consortium generic slim, Fisher (greater), BH" : "not made"],
    ["Network", `STRING ${s.netType}, confidence >= ${s.score}, at most ${s.netMax} hits (smallest p), Louvain clusters`], ["Comparisons", pc.map(c => c.name).join("; ")]];
  sh.push({ name: "Pathway About", cols: [S_("Item", about.map(x => x[0])), S_("Value", about.map(x => String(x[1] ?? "")))] });
  pc.forEach((c, k) => { const C = `C${k + 1}`;
    ["up", "down"].forEach(d => { const ts = PA(c[d].terms);
      sh.push({ name: `${C} ${d === "up" ? "Up" : "Down"}`, cols: [S_("Comparison", ts.map(() => c.name)), S_("Source", ts.map(t => PW_SRC[t.category] || t.category)), S_("Term", ts.map(t => t.term)),
        S_("Description", ts.map(t => t.description)), Nm("Hits", ts.map(t => t.hits), "i"), Nm("Term size", ts.map(t => t.size), "i"), Nm("Fold enrichment", ts.map(t => t.fold)),
        Nm("p", ts.map(t => t.p), "p"), Nm("FDR", ts.map(t => t.fdr), "p"), S_("Proteins", ts.map(t => names(t.ids)))] }); });
    if (c.gsea) { const ts = PA(c.gsea.terms);
      sh.push({ name: `${C} GSEA`, cols: [S_("Source", ts.map(t => PW_SRC[t.category] || t.category)), S_("Gene set", ts.map(t => t.term)), S_("Description", ts.map(t => t.description)),
        Nm("Size", ts.map(t => t.size), "i"), Nm("NES", ts.map(t => t.NES)), Nm("p", ts.map(t => t.p), "p"), Nm("FDR", ts.map(t => t.fdr), "p"), S_("Leading edge", ts.map(t => names(t.leading)))] }); }
    if (c.go) { const rows = []; ["BP", "MF", "CC"].forEach(o => ["up", "down"].forEach(d => PA(c.go[o]?.[d]?.terms).forEach(t => rows.push({ o, d, ...t }))));
      sh.push({ name: `${C} GO topGO`, cols: [S_("Ontology", rows.map(t => t.o)), S_("Direction", rows.map(t => t.d)), Nm("Group", rows.map(t => t.group), "i"), S_("Representative", rows.map(t => t.representative ? "yes" : "")),
        S_("GO term", rows.map(t => t.term)), S_("Description", rows.map(t => t.description)), Nm("Hits", rows.map(t => t.hits), "i"), Nm("Annotated", rows.map(t => t.annotated), "i"),
        Nm("Expected", rows.map(t => t.expected)), Nm("Fold", rows.map(t => t.fold)), Nm("weight01 p", rows.map(t => t.p), "p"), Nm("classic p", rows.map(t => t.p_classic), "p"), S_("Proteins", rows.map(t => names(t.ids)))] }); }
    if (c.slim) { const rows = []; ["BP", "MF", "CC"].forEach(o => PA(c.slim[o]?.terms).forEach(t => rows.push({ o, ...t })));
      sh.push({ name: `${C} GO slim`, cols: [S_("Ontology", rows.map(t => t.o)), S_("GO term", rows.map(t => t.term)), S_("Category", rows.map(t => t.description)), Nm("Tested", rows.map(t => t.tested), "i"),
        Nm("Up", rows.map(t => t.up), "i"), Nm("Down", rows.map(t => t.down), "i"), Nm("% tested", rows.map(t => t.pct_tested)), Nm("% Up", rows.map(t => t.pct_up)), Nm("% Down", rows.map(t => t.pct_down)),
        Nm("FDR Up", rows.map(t => t.fdr_up), "p"), Nm("FDR Down", rows.map(t => t.fdr_down), "p")] }); }
    if (c.network) { const n = c.network.nodes, pis = PA(n.pi);
      sh.push({ name: `${C} network`, cols: [S_("Protein", PA(n.name)), S_("Accession", pis.map(pi => P[pi]?.acc || "")), S_("Gene", pis.map(pi => P[pi]?.gene || "")), Nm("FC", PA(n.fc)), Nm("p", PA(n.p), "p"),
        S_("Call", PA(n.call).map(x => x > 0 ? "Up" : "Down")), Nm("Cluster", PA(n.cluster), "i"), Nm("Interactions", PA(n.degree), "i")] }); }
  });
  return sh;
}
function pwMethods() {
  const R = PWR, s = R.settings || {}, cats = PA(R.categories).map(k => PW_SRC[k] || k);
  return `Pathway analysis. For each comparison the ${s.hits === "custom" ? `proteins passing ${s.pType} p ≤ ${s.pCut} and fold change ≥ ${s.fcCut}` : "proteins called up and down"} were tested separately for over-representation with STRING ${R.string?.version} (${R.string?.base}; NCBI taxon ${R.species}) against the proteins tested in that comparison as background${s.speciesOnly ? ", only proteins of this organism" : ""}${s.leaveAdded ? ", leaving out contaminants and spike-ins" : ""} (${cats.join(", ")}; FDR ≤ ${s.fdr}, at least ${s.minGenes} proteins per term). ` +
    `The hits (at most ${s.netMax}) were drawn as a STRING ${s.netType} network (confidence ≥ ${s.score}) with Louvain clusters (igraph). ` +
    (s.gsea ? `Gene set enrichment analysis ranked every tested protein by sign(fold change) × −log10 p (fgsea multilevel, gene sets of ${s.gseaMin}–${s.gseaMax} tested proteins from STRING's annotation of the species). ` : "") +
    (s.topgo ? `GO terms were also tested with the GO hierarchy (topGO weight01 Fisher, p ≤ ${s.topgoP}) and similar terms grouped (GOSemSim, Wang similarity ≥ ${s.topgoSim}). ` : "") +
    (s.goslim ? `A GO slim profile (GO Consortium generic slim) compared the share of up, down and tested proteins per category (Fisher's test, BH).` : "");
}
