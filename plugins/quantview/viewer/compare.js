/* ---------- Compare (phase 3): the comparisons, their tests and calls, volcano, proteins, heatmap, Venn and the protein view ----------
   Spliced into viewer.js (same scope) by build.py. The comparisons live in st.proc.stats.comps ([{num: [groups], den: [groups]}];
   several groups on one side are pooled), so they are a draft like every Process setting: Apply recomputes, Accept records. */
const CMP_TABS = [["volcano", "Volcano"], ["scatter", "Scatter"], ["table", ROW.Many === "Protein groups" ? "Proteins" : ROW.Many], ["heatmap", "Heatmap"], ["venn", "Venn"]];
const compName = c => c ? `${[].concat(c.num).join("+") || "?"} v ${[].concat(c.den).join("+") || "?"}` : "?";
const testGroups = () => (INPUT?.groups || []).filter(g => !g.spqc).map(g => g.name);
const fmtP = p => p !== p || p == null ? "–" : p < 0.001 ? p.toExponential(1) : fmt(p, 3);
const fmtFC = f => f !== f || f == null ? "–" : fmt(f, 2);
const callTxt = c => c > 0 ? `<b style="color:#c0392b">Up</b>` : c < 0 ? `<b style="color:#2c6fbb">Down</b>` : "";
const starred = () => new Set(st.stars || []);

/* per-result, per-comparison extras: rows tested, measured in one side only, flags, chance level */
const CMPX = new WeakMap();
function cmpExtra(r, k) {
  let all = CMPX.get(r); if (!all) CMPX.set(r, all = []);
  if (all[k]) return all[k];
  const c = r.comps?.[k], cp = st.proc.stats.comps?.[k]; if (!c || !cp) return null;
  const m = INPUT.m, rows = r.prot.rows, nr = rows.length, G = INPUT.groups;
  const nc = G.filter(g => [].concat(cp.num).includes(g.name)).flatMap(g => g.cols), dc = G.filter(g => [].concat(cp.den).includes(g.name)).flatMap(g => g.cols);
  const onoff = new Uint8Array(nr);   // measured (not imputed) on one side only
  for (let i = 0; i < nr; i++) { const a = nc.some(j => r.meas[i * m + j]), b = dc.some(j => r.meas[i * m + j]); onoff[i] = a !== b ? 1 : 0; }
  const P0 = st.proc.stats, tested = [], pv = [];
  for (let i = 0; i < nr; i++) if (c.keepMF[i]) { tested.push(i); pv.push(c.p[i]); }
  const fin = pv.filter(x => x === x), pi0 = Math.min(1, 2 * fin.filter(x => x > 0.5).length / Math.max(1, fin.length));
  const nRaw = fin.filter(x => x <= P0.p).length, chance = Math.round(pi0 * fin.length * P0.p);
  const hits = []; for (let i = 0; i < nr; i++) if (c.call[i]) hits.push(i);
  const flagged = hits.filter(i => addedWhy(rows[i])), oo = hits.filter(i => onoff[i]);
  return all[k] = { nc, dc, onoff, tested, nRaw, chance, real: Math.max(0, nRaw - chance), pi0, hits, flagged, oo,
    flagUp: flagged.filter(i => c.call[i] > 0).length, flagDown: flagged.filter(i => c.call[i] < 0).length };
}
/* the code's checks on the comparisons (shown with the other checks and written to the run log) */
function compareChecks(r, Pp) {
  const w = [];
  (Pp.stats.comps || []).forEach((cp, k) => {
    const c = r.comps?.[k], nm = compName(cp);
    if (!c) { w.push(`${nm}: not usable (each side needs at least one group, and no group on both sides).`); return; }
    const x = cmpExtra(r, k); if (!x) return;
    if (x.nc.length < 2 || x.dc.length < 2) w.push(`${nm}: fewer than 2 samples on one side; the test has almost no power.`);
    if (!Pp.stats.adj && c.up + c.down > 0 && c.upA + c.downA === 0) w.push(`${nm}: ${c.up + c.down} calls on raw p and none pass BH; about ${x.chance.toLocaleString()} of the ${x.nRaw.toLocaleString()} ${ROW.many} with raw p ≤ ${Pp.stats.p} are expected by chance.`);
    if (x.flagged.length >= 3 && (!x.flagUp || !x.flagDown)) w.push(`${nm}: ${x.flagged.length} of the calls are added material (contaminants, spike-ins), all ${x.flagUp ? "up" : "down"}: one side may carry more contamination.`);
    if (x.hits.length >= 10 && x.oo.length / x.hits.length > 0.3) w.push(`${nm}: ${fmt(100 * x.oo.length / x.hits.length, 0)}% of the calls are measured on one side only; their fold changes rest on missing or modelled values.`);
  });
  return w;
}

function renderCompare() {
  const v = $("#view-compare"); if (!INPUT) procInit();
  const r = PROC.res, p = pdraft(), comps = p.stats.comps || [], gs = testGroups(), applied = st.proc.stats.comps || [];
  if (!(st.cmpSel >= 0 && st.cmpSel < applied.length)) st.cmpSel = 0;
  if (!CMP_TABS.some(t => t[0] === st.cmpTab)) st.cmpTab = "volcano";
  const gchk = (k, side, c) => gs.map(g => `<label class="gpick" style="border-color:${grp(g).color}"><input type="checkbox" data-cg="${k}:${side}:${esc(g)}" ${[].concat(c[side]).includes(g) ? "checked" : ""}> ${esc(g)}</label>`).join("");
  const rowsHtml = comps.map((c, k) => `<div class="crow"><div class="cside">${gchk(k, "num", c)}</div><b class="cv">v</b><div class="cside">${gchk(k, "den", c)}</div>
      <button class="btn" data-cact="swap:${k}" title="Swap the sides">⇄</button><button class="btn" data-cact="del:${k}" title="Remove this comparison">×</button></div>`).join("")
    || `<p class="ev">No comparison yet: add one.</p>`;
  const tests = TEST_OPTS(p);
  // summary of the applied comparisons
  let sum = "";
  if (r && applied.length) {
    sum = `<table class="grid cmpsum" style="width:100%;margin-top:6px"><tr><th>Comparison</th><th data-tip="${ROW.Many === "Protein groups" ? "Proteins" : ROW.Many} tested (missing factor ≥ ${st.proc.stats.mf})">Tested</th><th>Up</th><th>Down</th><th data-tip="Calls that also pass Benjamini-Hochberg at p ≤ ${st.proc.stats.p}">BH</th><th data-tip="${ROW.Many === "Protein groups" ? "Proteins" : ROW.Many} with raw p ≤ ${st.proc.stats.p} expected by chance (flat level of the p-values above 0.5), of all with raw p ≤ ${st.proc.stats.p}">Chance</th><th data-tip="Calls that are added material (contaminant list, spike-ins)">Flag</th><th data-tip="Calls measured on one side only">1-side</th></tr>`;
    applied.forEach((cp, k) => { const c = r.comps?.[k], x = c && cmpExtra(r, k);
      sum += c ? `<tr class="${k === st.cmpSel ? "csel" : ""}" data-csel="${k}" style="cursor:pointer" data-tip="${x.nc.length} v ${x.dc.length} samples · ${esc(TESTS[c.test] || c.test)}"><td><b>${esc(compName(cp))}</b></td><td class="num">${c.tested.toLocaleString()}</td>
          <td class="num" style="color:#c0392b">${c.up}</td><td class="num" style="color:#2c6fbb">${c.down}</td><td class="num" style="color:#2e9d2e"><b>${c.upA + c.downA}</b></td>
          <td class="num ev">${x.chance.toLocaleString()}/${x.nRaw.toLocaleString()}</td><td class="num">${x.flagged.length || ""}</td><td class="num">${x.oo.length || ""}</td></tr>`
        : `<tr><td>${esc(compName(cp))}</td><td colspan="7" class="ev">not usable: check the groups on each side</td></tr>`; });
    sum += `</table><div class="ev" style="margin-top:3px">Calls: fold change ≥ ${st.proc.stats.fc}, ${st.proc.stats.adj ? "BH-adjusted" : "raw"} p ≤ ${st.proc.stats.p}, missing factor ≥ ${st.proc.stats.mf}. Click a row to show it.</div>`;
  }
  const checks = r ? compareChecks(r, st.proc) : [];
  const left = `<div class="pane" style="width:470px"><div class="pane-title">Comparisons <span class="ev">numerator v denominator; ticking several groups on a side pools them</span></div>
    <div class="pane-body">
      ${rowsHtml}
      <div class="acts" style="margin:6px 0"><button class="btn" data-cact="add">+ Add comparison</button>${gs.length > 2 ? ` <button class="btn" data-cact="pairs">+ Every pair of groups</button>` : ""}</div>
      <div class="fgrid" style="margin-top:8px"><label>Test</label><span>${sel("stats.test", tests, p.stats.test)}</span>
        <label>Fold change ≥</label><span>${num("stats.fc", p.stats.fc, .1)}</span>
        <label>p ≤</label><span>${num("stats.p", p.stats.p, .01)} ${chk("stats.adj", p.stats.adj)} use the BH-adjusted p for the calls</span>
        <label>Missing factor ≥</label><span>${num("stats.mf", p.stats.mf, .1)} <span class="ev">share of samples measured, on the better side</span></span></div>
      ${applyBar("stats")}
      ${sum}
      ${checks.length ? `<div class="yellowbox small" style="margin-top:8px"><b>Checks:</b><ul style="margin:4px 0 0 16px;padding:0">${checks.map(c => `<li>${esc(c)}</li>`).join("")}</ul></div>` : ""}
      <div class="yellowbox small" style="margin-top:8px"><b>Recommended.</b> ${esc(recommend("stats").text.replace(/<[^>]+>/g, ""))}</div>
    </div></div>`;
  const csel = applied.length ? `<select id="cmpsel" style="margin-left:auto">${applied.map((cp, k) => `<option value="${k}" ${k === st.cmpSel ? "selected" : ""}>${esc(compName(cp))}${r?.comps?.[k] ? "" : " (not usable)"}</option>`).join("")}</select>` : "";
  v.innerHTML = `<div class="split-h grow">${left}
    <div class="pane grow"><div class="tabs">${CMP_TABS.map(([k, l]) => `<div class="tab ${k === st.cmpTab ? "active" : ""}" data-ctab="${k}">${l}</div>`).join("")}${csel}</div>
      <div class="tabbody"><div class="plots" id="cmpbody"></div></div></div></div>`;
  if (PROC.readOnly) $$("[data-p]:not([data-p^='stats.']), [data-act^='p-']:not([data-act='p-apply']):not([data-act='p-discard'])", v).forEach(el => el.disabled = true);   // saved R processing: the comparisons and statistics stay live
  // settings and comparisons: drafts, nothing runs until Apply
  $$("[data-p]", v).forEach(el => el.onchange = () => { const [s, k] = el.dataset.p.split("."), val = el.type === "checkbox" ? el.checked : el.type === "number" ? +el.value : el.value;
    editProc(d => { d[s][k] = val; }); });
  $$("[data-cg]", v).forEach(el => el.onchange = () => { const [k, side, g] = el.dataset.cg.split(":"), other = side === "num" ? "den" : "num";
    editProc(d => { const c = d.stats.comps[+k]; c[side] = [].concat(c[side]).filter(x => x !== g); if (el.checked) { c[side].push(g); c[other] = [].concat(c[other]).filter(x => x !== g); }
      c[side].sort((a, b) => gs.indexOf(a) - gs.indexOf(b)); }); });
  $$("[data-cact]", v).forEach(el => el.onclick = () => { const [a, k] = el.dataset.cact.split(":");
    if (a === "pairs") { const n = gs.length * (gs.length - 1) / 2; if (n > 10 && !confirm(`That is ${n} comparisons. Add them all?`)) return; }
    editProc(d => { const C = d.stats.comps;
      if (a === "swap") { const c = C[+k]; [c.num, c.den] = [c.den, c.num]; }
      if (a === "del") C.splice(+k, 1);
      if (a === "add") C.push({ num: gs[1] ? [gs[1]] : [], den: gs[0] ? [gs[0]] : [] });
      if (a === "pairs") for (let i = 0; i < gs.length; i++) for (let j = i + 1; j < gs.length; j++) if (!C.some(c => compName(c) === compName({ num: [gs[j]], den: [gs[i]] }))) C.push({ num: [gs[j]], den: [gs[i]] }); }); });
  $$("[data-csel]", v).forEach(el => el.onclick = () => { st.cmpSel = +el.dataset.csel; render(); });
  $$("[data-ctab]", v).forEach(el => el.onclick = () => { st.cmpTab = el.dataset.ctab; persist(); render(); });
  if ($("#cmpsel")) $("#cmpsel").onchange = e => { st.cmpSel = +e.target.value; render(); };
  let box = $("#cmpbody");
  if (st.pop === "cmp" && r && r.comps?.[st.cmpSel]) {
    box.innerHTML = popHere("cmp");
    box = popBox(`Compare · ${esc(compName(applied[st.cmpSel]))}`, `<span class="poptabs">${CMP_TABS.filter(t => t[0] !== "table").map(([kk, l]) => `<button class="btn ${kk === st.cmpTab ? "primary" : ""}" data-ptabc="${kk}">${l}</button>`).join("")}</span>`);
    $$("[data-ptabc]").forEach(el => el.onclick = () => { st.cmpTab = el.dataset.ptabc; persist(); render(); });
  }
  if (!r) { box.innerHTML = `<div class="empty">Computing the chain…</div>`; return; }
  if (!applied.length) { box.innerHTML = `<div class="empty">Add a comparison on the left and press Apply.</div>`; return; }
  if (!r.comps?.[st.cmpSel]) { box.innerHTML = `<div class="empty">${pending("stats") ? "Press Apply to compute the comparisons." : "This comparison is not usable: check the groups on each side."}</div>`; return; }
  ({ volcano: cmpVolcano, scatter: cmpScatter, table: cmpTable, heatmap: cmpHeatmap, venn: cmpVenn })[st.cmpTab](box, r, st.cmpSel);
}


/* ---------- pop-out window (user, 2026-12-09): ⤢ on a plot opens it in a big window inside the page, redrawn at that size; ⤡, Esc
   or a click outside puts it back. st.pop = "cmp" (the Compare tab: volcano / scatter / heatmap / Venn, with the protein view) or
   "prot" (the protein view alone). While popped out, the plot is drawn only in the window (element ids stay unique). ---------- */
var POPN = 0;   // pop-out windows filled during this render; render() closes the window when nothing used it
const popBtn = kind => `<button class="btn popbtn" data-pop="${kind}" title="Open in a big window (Esc to put it back)">⤢</button>`;
function popBox(title, extra = "") {
  POPN++;
  let ov = $("#popov");
  if (!ov) { ov = document.createElement("div"); ov.id = "popov"; document.body.appendChild(ov);
    ov.innerHTML = `<div class="popwin"><div class="pophead"><span id="poptitle"></span><span id="popextra"></span><button class="btn" data-unpop title="Put it back (Esc)">⤡ Back</button></div><div id="popbody"></div></div>`; }
  $("#poptitle").innerHTML = title; $("#popextra").innerHTML = extra;
  const b = $("#popbody"); b.removeAttribute("style"); b.innerHTML = ""; return b;
}
const isBig = el => !!el && (el.id === "popbody" || !!el.closest?.("#popbody"));
function popDone() { if (!POPN) { st.pop = null; $("#popov")?.remove(); } }
const popHere = kind => `<div class="empty" style="padding:30px">Shown in the big window. <button class="btn" data-unpop>⤡ Put it back</button></div>`;
document.addEventListener("click", e => {
  const b = e.target.closest?.("[data-pop]"); if (b) { st.pop = b.dataset.pop; render(); return; }
  if (e.target.closest?.("[data-unpop]") || e.target.id === "popov") { st.pop = null; render(); }
});
document.addEventListener("keydown", e => { if (e.key === "Escape" && st.pop && !$("#modal:not(.hidden)")) { st.pop = null; render(); } });

/* ---------- box zoom on the volcano and the scatter: drag a rectangle to zoom in, double-click (or Reset zoom) to go back ---------- */
function zoomOf(key) { return st.zoom && st.zoom.key === key ? st.zoom : null; }
function boxZoom(scat, fr, key, xr, yr, onClick) {
  const inv = (px, py) => [xr[0] + (px - fr.X(xr[0])) / (fr.X(xr[1]) - fr.X(xr[0])) * (xr[1] - xr[0]), yr[0] + (py - fr.Y(yr[0])) / (fr.Y(yr[1]) - fr.Y(yr[0])) * (yr[1] - yr[0])];
  let d0 = null, rect = null;
  const at = e => { const b = scat.getBoundingClientRect(); return [e.clientX - b.left, e.clientY - b.top]; };
  scat.onmousedown = e => { if (e.button) return; e.preventDefault(); d0 = at(e); };
  const move = e => { if (!d0) return; const [x, y] = at(e), dx = x - d0[0], dy = y - d0[1];
    if (!rect && Math.abs(dx) + Math.abs(dy) > 6) { rect = document.createElement("div"); rect.className = "zrect"; scat.appendChild(rect); }
    if (rect) { Object.assign(rect.style, { left: Math.min(x, d0[0]) + "px", top: Math.min(y, d0[1]) + "px", width: Math.abs(dx) + "px", height: Math.abs(dy) + "px" });
      const sv = scat.querySelector("svg"); if (sv) sv.dataset.tip = ""; } };
  const up = e => { window.removeEventListener("mousemove", move); window.removeEventListener("mouseup", up);
    if (!d0) return; const [x, y] = at(e), a = d0; d0 = null;
    if (rect && Math.abs(x - a[0]) > 6 && Math.abs(y - a[1]) > 6) { rect.remove(); rect = null;
      const [x0, y0] = inv(Math.min(x, a[0]), Math.max(y, a[1])), [x1, y1] = inv(Math.max(x, a[0]), Math.min(y, a[1]));
      st.zoom = { key, xr: [x0, x1], yr: [y0, y1] }; render(); return; }
    if (rect) { rect.remove(); rect = null; return; }
    onClick(e); };
  scat.addEventListener("mousedown", () => { window.addEventListener("mousemove", move); window.addEventListener("mouseup", up); });
  scat.ondblclick = () => { if (zoomOf(key)) { st.zoom = null; render(); } };
}
const zoomNote = key => zoomOf(key) ? ` · <b>zoomed</b> <button class="btn" data-unzoom style="padding:0 6px">Reset zoom</button>` : ` · drag to zoom`;
document.addEventListener("click", e => { if (e.target.closest?.("[data-unzoom]")) { st.zoom = null; render(); } });

/* ---------- volcano with hover and click; the protein view next to it ---------- */
function cmpVolcano(box, r, k) {
  const c = r.comps[k], x = cmpExtra(r, k), P0 = st.proc.stats, rows = r.prot.rows, n = rows.length, stars = starred();
  const big = isBig(box), Wt = box.clientWidth - 20, W = big ? Math.max(560, Math.floor(Wt * .62)) : Math.max(440, Math.min(760, Math.floor(Wt * .56))), H = big ? Math.max(460, box.clientHeight - 110) : 460;
  const zk = `volc:${k}`, Z = zoomOf(zk);
  box.innerHTML = `<div class="card" style="width:${W + 20}px"><h4>Volcano: ${esc(compName(st.proc.stats.comps[k]))}${big ? "" : popBtn("cmp")}<span class="help" data-tip="Each point is a ${ROW.one === "protein" ? "protein group" : ROW.one} tested in this comparison. Green: passes the cutoffs with BH-adjusted p; yellow: raw p only; grey: not called. Diamonds: added material (contaminant list, spike-ins). Rings: called but measured on one side only. Stars: your starred ${ROW.many}. Click a point for the ${ROW.one} view. Drag a rectangle to zoom in; double-click to zoom out.">?</span></h4><div id="volc"></div>
    <div class="plotnote"><b style="color:#2e9d2e">${c.upA + c.downA}</b> pass BH · <b style="color:#b38f00">${c.up + c.down}</b> called (${c.up} up, ${c.down} down) · ${c.tested.toLocaleString()} tested · about ${x.chance.toLocaleString()} of ${x.nRaw.toLocaleString()} with raw p ≤ ${P0.p} expected by chance${zoomNote(zk)}</div></div>
    <div id="cmpprot" style="flex:1;min-width:380px"></div>`;
  box.style.display = "flex"; box.style.gap = "10px"; box.style.alignItems = "flex-start";
  const xs = new Float32Array(n), ys = new Float32Array(n), cl = new Array(n), lfc = Math.log2(P0.fc), lp = -Math.log10(P0.p);
  for (let i = 0; i < n; i++) { const f = c.fc[i], l = f > 0 ? Math.log2(f) : -Math.log2(-f); xs[i] = c.keepMF[i] && c.p[i] === c.p[i] ? l : NaN; ys[i] = -Math.log10(c.p[i]);
    cl[i] = c.call[i] && c.padj[i] <= P0.p ? "#2e9d2e" : c.call[i] ? "#e5b800" : "#9a9a9a"; }
  const ymax = Math.max(3, QS.quantile(QS.sortNum(QS.finite(ys)), .999) * 1.08), xm = Math.max(2, QS.quantile(QS.sortNum(QS.finite(Array.from(xs, Math.abs))), .999) * 1.05);
  const xr = Z ? Z.xr : [-xm, xm], yr = Z ? Z.yr : [0, ymax], lines = [];
  if (lp >= yr[0] && lp <= yr[1]) lines.push({ pts: [[xr[0], lp], [xr[1], lp]], color: "#c00", dash: "4 3", width: 1 });
  [lfc, -lfc].forEach(v => { if (v >= xr[0] && v <= xr[1]) lines.push({ pts: [[v, yr[0]], [v, yr[1]]], color: "#c00", dash: "4 3", width: 1 }); });
  const el = $("#volc"), fr = QC_.scatter(el, W, H, xs, ys, { xl: `log2 fold change (${esc(c.num)} / ${esc(c.den)})`, yl: "-log10 p", xr, yr, color: i => cl[i], alpha: .75, r: big ? 2.6 : 2, lines });
  const sv = el.querySelector("svg"), X = i => fr.X(Math.max(xr[0], Math.min(xr[1], xs[i]))), Y = i => fr.Y(Math.max(yr[0], Math.min(yr[1], ys[i])));
  const vis = i => xs[i] === xs[i] && (!Z || (xs[i] >= xr[0] && xs[i] <= xr[1] && ys[i] >= yr[0] && ys[i] <= yr[1]));
  let over = "";
  for (let i = 0; i < n; i++) { if (!vis(i)) continue; const pi = rows[i];
    if (addedWhy(pi)) over += `<path d="M${X(i)},${Y(i) - 5}l5,5l-5,5l-5,-5z" fill="none" stroke="#8e44ad" stroke-width="1.5"/>`;
    else if (c.call[i] && x.onoff[i]) over += `<circle cx="${X(i)}" cy="${Y(i)}" r="4.5" fill="none" stroke="#333"/>`;
    if (stars.has(pi)) over += `<text x="${X(i)}" y="${Y(i) + 5}" text-anchor="middle" style="font-size:15px;fill:#d35400">★</text><text x="${X(i) + 8}" y="${Y(i) + 4}" class="lab">${esc(P[pi].gene || P[pi].acc)}</text>`;
    if (pi === st.cmpProt) over += `<circle cx="${X(i)}" cy="${Y(i)}" r="7" fill="none" stroke="#000" stroke-width="2"/>`; }
  sv.insertAdjacentHTML("beforeend", over);
  // hover / click: the nearest point within 8 px
  const scat = el.querySelector(".scat"), near = e => { const b = scat.getBoundingClientRect(), mx = e.clientX - b.left, my = e.clientY - b.top; let best = -1, bd = 64;
    for (let i = 0; i < n; i++) { if (!vis(i)) continue; const d = (X(i) - mx) ** 2 + (Y(i) - my) ** 2; if (d < bd) { bd = d; best = i; } } return best; };
  scat.style.cursor = "crosshair";
  scat.onmousemove = e => { if (e.buttons) return; const i = near(e); sv.dataset.tip = i < 0 ? "" : protTip(r, k, i); };
  boxZoom(scat, fr, zk, xr, yr, e => { const i = near(e); if (i >= 0) { st.cmpProt = rows[i]; render(); } });
  protPanel($("#cmpprot"), r, k);
}

/* ---------- X v Y scatter: group means, single samples or the fold changes of two comparisons, coloured by the calls of the
   selected comparison; hover and click as in the volcano ---------- */
function scatAxes(r) {
  const cols = INPUT.cols, out = [];
  INPUT.groups.forEach(g => out.push({ id: "g:" + g.name, kind: "int", lab: `${g.name} (group mean)`, opt: "Group means" }));
  cols.forEach((j, a) => out.push({ id: "s:" + a, kind: "int", lab: `${sLabel(j)} (${sGroup(j).name})`, opt: "Samples" }));
  (st.proc.stats.comps || []).forEach((cp, kk) => r.comps[kk] && out.push({ id: "c:" + kk, kind: "fc", lab: `log2 FC ${compName(cp)}`, opt: "Fold changes" }));
  return out;
}
function scatVals(r, id) {
  const n = r.prot.rows.length, m = INPUT.m, M = r.prot.M, v = new Float32Array(n).fill(NaN), [t, key] = [id.slice(0, 1), id.slice(2)];
  if (t === "c") { const c = r.comps[+key]; for (let i = 0; i < n; i++) { const f = c.fc[i]; if (c.keepMF[i] && f === f && f) v[i] = f > 0 ? Math.log2(f) : -Math.log2(-f); } return v; }
  const as = t === "s" ? [+key] : INPUT.cols.map((j, a) => sGroup(j).name === key ? a : -1).filter(a => a >= 0);
  for (let i = 0; i < n; i++) { let s = 0, c = 0; for (const a of as) { const x = M[i * m + a]; if (x === x) { s += x; c++; } } if (c) v[i] = s / c; }
  return v;
}
function cmpScatter(box, r, k) {
  const c = r.comps[k], cp = st.proc.stats.comps[k], rows = r.prot.rows, n = rows.length, P0 = st.proc.stats, stars = starred(), AX = scatAxes(r);
  const ok = id => AX.some(a => a.id === id);
  if (!ok(st.scX) || !ok(st.scY)) { st.scX = "g:" + [].concat(cp.den)[0]; st.scY = "g:" + [].concat(cp.num)[0]; }
  const ax = id => AX.find(a => a.id === id), ox = ax(st.scX), oy = ax(st.scY);
  const sel = (nm, cur) => `<select id="${nm}">${["Group means", "Samples", "Fold changes"].map(o => { const it = AX.filter(a => a.opt === o); return it.length ? `<optgroup label="${o}">${it.map(a => `<option value="${esc(a.id)}" ${a.id === cur ? "selected" : ""}>${esc(a.lab)}</option>`).join("")}</optgroup>` : ""; }).join("")}</select>`;
  const xs = scatVals(r, st.scX), ys = scatVals(r, st.scY);
  // Pearson r and the counts, on the proteins with both values
  let sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0, nn = 0;
  for (let i = 0; i < n; i++) { const a = xs[i], b = ys[i]; if (a === a && b === b) { sx += a; sy += b; sxx += a * a; syy += b * b; sxy += a * b; nn++; } }
  const rr = nn > 2 ? (nn * sxy - sx * sy) / Math.sqrt((nn * sxx - sx * sx) * (nn * syy - sy * sy)) : NaN;
  const big = isBig(box), Wt = box.clientWidth - 20, W = big ? Math.max(560, Math.floor(Wt * .6)) : Math.max(440, Math.min(700, Math.floor(Wt * .52))), H = big ? Math.max(460, box.clientHeight - 150) : 460;
  const zk = `scat:${st.scX}:${st.scY}:${k}`, Z = zoomOf(zk);
  box.innerHTML = `<div class="card" style="width:${W + 20}px"><h4>Scatter${big ? "" : popBtn("cmp")}<span class="help" data-tip="Each point is a ${ROW.one === "protein" ? "protein group" : ROW.one}. Pick what goes on each axis: a group's mean (processed log2), one sample, or the log2 fold change of a comparison. Colours are the calls of the comparison selected above: red Up, blue Down (filled: passes BH; pale: raw p only), grey not called. The dashed line is x = y; for intensities the dotted lines mark the fold-change cutoff. Diamonds: added material. Stars: your starred ${ROW.many}. Click a point for the ${ROW.one} view. Drag a rectangle to zoom in; double-click to zoom out.">?</span></h4>
    <div style="padding:4px 10px;display:flex;gap:10px;flex-wrap:wrap;align-items:center">X ${sel("scx", st.scX)} Y ${sel("scy", st.scY)} <button class="btn" id="scswap" title="Swap the axes">⇄</button></div>
    <div id="scat2"></div>
    <div class="plotnote">${nn.toLocaleString()} proteins with both values · Pearson r = <b>${rr === rr ? fmt(rr, 3) : "–"}</b> · colours: calls in ${esc(compName(cp))} (${c.up} up, ${c.down} down)${zoomNote(zk)}</div></div>
    <div id="cmpprot" style="flex:1;min-width:380px"></div>`;
  box.style.display = "flex"; box.style.gap = "10px"; box.style.alignItems = "flex-start";
  $("#scx").onchange = e => { st.scX = e.target.value; persist(); render(); };
  $("#scy").onchange = e => { st.scY = e.target.value; persist(); render(); };
  $("#scswap").onclick = () => { [st.scX, st.scY] = [st.scY, st.scX]; persist(); render(); };
  const fin = v => QS.sortNum(QS.finite(Array.from(v))), range = v => { const s = fin(v); return s.length ? [QS.quantile(s, .001), QS.quantile(s, .999)] : [0, 1]; };
  const [x0, x1] = range(xs), [y0, y1] = range(ys), same = ox.kind === oy.kind;
  let lo = Math.min(x0, y0), hi = Math.max(x1, y1), pad = (hi - lo) * .04 || 1;
  const xr0 = same ? [lo - pad, hi + pad] : [x0 - (x1 - x0) * .04, x1 + (x1 - x0) * .04], yr0 = same ? xr0 : [y0 - (y1 - y0) * .04, y1 + (y1 - y0) * .04];
  const xr = Z ? Z.xr : xr0, yr = Z ? Z.yr : yr0;
  const diag = (d, color, dash) => { const a = Math.max(xr[0], yr[0] - d), b = Math.min(xr[1], yr[1] - d); if (a < b) lines.push({ pts: [[a, a + d], [b, b + d]], color, dash, width: 1 }); };
  const col = i => !c.call[i] ? "#9a9a9a" : c.padj[i] <= P0.p ? (c.call[i] > 0 ? "#c0392b" : "#2c6fbb") : (c.call[i] > 0 ? "#f0a39a" : "#9fc0e6");
  const lfc = Math.log2(P0.fc), lines = [];
  if (same) { diag(0, "#555", "4 3"); if (ox.kind === "int") [lfc, -lfc].forEach(d => diag(d, "#c00", "2 3")); }
  // called proteins drawn last so they sit on top
  const ord = Array.from({ length: n }, (_, i) => i).sort((a, b) => (!!c.call[a]) - (!!c.call[b]));
  const XS = Float32Array.from(ord, i => xs[i]), YS = Float32Array.from(ord, i => ys[i]);
  const el = $("#scat2"), fr = QC_.scatter(el, W, H, XS, YS, { xl: esc(ox.kind === "int" ? "log2 " + ox.lab : ox.lab), yl: esc(oy.kind === "int" ? "log2 " + oy.lab : oy.lab), xr, yr, color: z => col(ord[z]), alpha: .75, r: big ? 2.6 : 2, lines });
  const sv = el.querySelector("svg"), cl = (v, a) => Math.max(a[0], Math.min(a[1], v)), X = i => fr.X(cl(xs[i], xr)), Y = i => fr.Y(cl(ys[i], yr));
  const has = i => xs[i] === xs[i] && ys[i] === ys[i] && (!Z || (xs[i] >= xr[0] && xs[i] <= xr[1] && ys[i] >= yr[0] && ys[i] <= yr[1]));
  let over = "";
  for (let i = 0; i < n; i++) { if (!has(i)) continue; const pi = rows[i];
    if (addedWhy(pi)) over += `<path d="M${X(i)},${Y(i) - 5}l5,5l-5,5l-5,-5z" fill="none" stroke="#8e44ad" stroke-width="1.5"/>`;
    if (stars.has(pi)) over += `<text x="${X(i)}" y="${Y(i) + 5}" text-anchor="middle" style="font-size:15px;fill:#d35400">★</text><text x="${X(i) + 8}" y="${Y(i) + 4}" class="lab">${esc(P[pi].gene || P[pi].acc)}</text>`;
    if (pi === st.cmpProt) over += `<circle cx="${X(i)}" cy="${Y(i)}" r="7" fill="none" stroke="#000" stroke-width="2"/>`; }
  sv.insertAdjacentHTML("beforeend", over);
  const scat = el.querySelector(".scat"), near = e => { const b = scat.getBoundingClientRect(), mx = e.clientX - b.left, my = e.clientY - b.top; let best = -1, bd = 64;
    for (let i = 0; i < n; i++) { if (!has(i)) continue; const d = (X(i) - mx) ** 2 + (Y(i) - my) ** 2; if (d < bd) { bd = d; best = i; } } return best; };
  scat.style.cursor = "crosshair";
  scat.onmousemove = e => { if (e.buttons) return; const i = near(e); sv.dataset.tip = i < 0 ? "" : protTip(r, k, i) + `<br>x ${fmt(xs[i], 2)} · y ${fmt(ys[i], 2)}`; };
  boxZoom(scat, fr, zk, xr, yr, e => { const i = near(e); if (i >= 0) { st.cmpProt = rows[i]; render(); } });
  protPanel($("#cmpprot"), r, k);
}
function protTip(r, k, i) {
  const c = r.comps[k], pi = r.prot.rows[i], x = cmpExtra(r, k), q = P[pi];
  return `${rowName(q)}<br>${PHOS ? `<span style="color:#666">${esc(q.n || "")}</span>` : esc(q.desc)}<br>FC ${fmtFC(c.fc[i])} · p ${fmtP(c.p[i])} · BH ${fmtP(c.padj[i])} · MF ${fmt(c.mf[i], 2)}${c.call[i] ? `<br>${c.call[i] > 0 ? "Up" : "Down"}` : ""}${addedWhy(pi) ? `<br><i>${esc(addedWhy(pi))}</i>` : ""}${x.onoff[i] ? "<br><i>measured on one side only</i>" : ""}`;
}
/* the protein view: stats in every comparison, the value per sample, its precursors */
function protPanel(el, r, k) {
  if (!el) return;
  if (st.pop === "prot" && !isBig(el)) { el.innerHTML = popHere("prot"); el = popBox("Protein view"); }
  const big = isBig(el) && st.pop === "prot";
  const rows = r.prot.rows, pos = new Map(); rows.forEach((pi, i) => pos.set(pi, i));
  let pi = st.cmpProt; if (pi == null || !pos.has(pi)) { const c = r.comps?.[k]; let best = -1; if (c) for (let i = 0; i < rows.length; i++) if (c.call[i] && (best < 0 || c.p[i] < c.p[best])) best = i; pi = best >= 0 ? rows[best] : rows[0]; }
  const i = pos.get(pi), q = P[pi], m = INPUT.m, cols = INPUT.cols, W = Math.max(360, el.clientWidth - 24), on = starred().has(pi);
  const applied = st.proc.stats.comps || [];
  const ctab = `<table class="grid" style="width:100%"><tr><th>Comparison</th><th>FC</th><th>p</th><th>BH p</th><th>MF</th><th>Call</th></tr>${applied.map((cp, kk) => { const c = r.comps[kk];
    return c ? `<tr ${kk === k ? `style="background:#e6f0fb"` : ""}><td>${esc(compName(cp))}</td><td class="num">${fmtFC(c.fc[i])}</td><td class="num">${fmtP(c.p[i])}</td><td class="num">${fmtP(c.padj[i])}</td><td class="num">${fmt(c.mf[i], 2)}${c.keepMF[i] ? "" : " (not tested)"}</td><td>${callTxt(c.call[i])}</td></tr>` : ""; }).join("")}</table>`;
  // value per sample (processed, log2); not measured = from imputation or the detection model
  const ser = Array.from({ length: m }, (_, a) => a).map(a => { const v = r.prot.M[i * m + a], ms = r.meas[i * m + a];
    return { label: sLabel(cols[a]), color: ms ? sColor(cols[a]) : "#ccc", segs: [{ v: v === v ? v : 0, color: ms ? sColor(cols[a]) : "#d6d6d6" }],
      tip: `<b>${esc(sLabel(cols[a]))}</b> (${esc(sGroup(cols[a]).name)})<br>log2 ${fmt(v, 2)}${ms ? `<br>${detCount(r)[i * m + a]} of ${r.prot.np[i]} precursors measured` : "<br><i>no measured precursor: the value comes from imputation or the detection model</i>"}` }; });
  const bars = QC_.bars(W, big ? 320 : 220, ser, "log2 intensity", { label: (s, a) => a ? fmt(a, 1) : "", mb: 60, ...SZ(m) });
  const pp = pepPlot(r, pi, k, W, big);
  el.innerHTML = `<div class="card" style="width:${W + 20}px"><h4>${PHOS ? `<b>${esc(q.gene)}</b>` : `${esc(q.gene || q.acc)} <span class="ev">${esc(q.g)}</span>`}
      <button class="btn" id="starbtn" style="margin-left:auto" title="Starred ${ROW.many} are marked in the volcano and can be listed and heat-mapped">${on ? "★ Starred" : "☆ Star"}</button>${big || st.pop ? "" : popBtn("prot")}</h4>
    ${PHOS ? `<div style="padding:2px 10px 0;font-family:monospace;font-size:.92em;word-break:break-all">${esc(q.mod || q.seq || "")}</div>
    ${q.sites ? `<div style="padding:2px 10px 0" data-tip="${esc(locTip())}">Localization: ${locHTML(q)}</div>` : ""}` : ""}
    <div style="padding:2px 10px 6px">${PHOS ? `${esc(q.g)} · ` : ""}${esc(q.desc)} · <i>${esc(q.org)}</i>${addedWhy(pi) ? ` · <b style="color:#8e44ad">${esc(addedWhy(pi))}</b>` : ""} · ${r.prot.np[i]} precursor${r.prot.np[i] === 1 ? "" : "s"} ${PHOS ? "summed" : "used"}</div>
    <div style="padding:0 10px">${ctab}</div>${bars}<div class="plotnote">${SZ(m).zr ? "" : "Drag across samples to zoom in; double-click to zoom out. "}Grey bars: no measured precursor in that sample.</div>${pp}</div>`;
  bindPepPlot(el);

  $("#starbtn").onclick = () => { const s = starred(); s.has(pi) ? s.delete(pi) : s.add(pi); st.stars = [...s]; st.cmpProt = pi; persist(); render(); };
}

/* ---------- the peptides of a protein (the DPDP app's Stats > Protein Plot, peptide panel; pipeline 10e_explore): each peptide's
   mean ± SD per group, as log2 intensity or z-score (each peptide centred on its mean over the shown samples, in SDs, as the app's
   peptide_zscore), in protein position order; or its precursors per sample. Values: normalized, measured (r.Ln); a peptide =
   the sum of its precursors. ---------- */
const PPO = () => ({ show: "pep", scale: "log2", order: "pos", samples: "comp", spqc: true, ...(st.pp || {}) });
function pepSamples(k) {   // the sample columns shown and their groups in order: the comparison's sides (+ SPQC) or all
  const o = PPO(), cols = INPUT.cols, cp = k != null ? st.proc.stats.comps?.[k] : null, gOf = a => sGroup(cols[a]).name;
  let gs;
  if (o.samples === "comp" && cp) gs = [...[].concat(cp.num), ...[].concat(cp.den), ...(o.spqc ? INPUT.groups.filter(g => g.spqc).map(g => g.name) : [])];
  else gs = INPUT.groups.map(g => g.name);
  gs = [...new Set(gs)];
  const as = cols.map((j, a) => a).filter(a => gs.includes(gOf(a))).sort((x, y) => gs.indexOf(gOf(x)) - gs.indexOf(gOf(y)));
  return { as, gs: gs.filter(g => as.some(a => gOf(a) === g)), gOf };
}
function pepRows(r, pi) {   // the protein's peptides {seq, pos, v: log2 per sample column} and its precursors
  const m = INPUT.m, byPep = new Map(), prec = [];
  for (let t = 0; t < r.keep.length; t++) { const ki = r.keep[t]; if (INPUT.prot[ki] !== pi) continue;
    const s = PR.s[ki]; if (!byPep.has(s)) byPep.set(s, new Float64Array(m));
    const acc = byPep.get(s), v = new Float32Array(m);
    for (let a = 0; a < m; a++) { const x = r.Ln[t * m + a]; v[a] = x; if (x === x) acc[a] += 2 ** x; }
    prec.push({ name: (PR.mod[ki] || PR.seqs[s]) + "/" + PR.z[ki] + "+", seq: PR.seqs[s], pos: PR.pos?.[s] || 0, v }); }
  const peps = [...byPep].map(([s, acc]) => ({ seq: PR.seqs[s], pos: PR.pos?.[s] || 0, v: Float32Array.from(acc, x => x > 0 ? Math.log2(x) : NaN) }));
  return { peps, prec };
}
const zRow = (v, as) => { const x = as.map(a => v[a]).filter(y => y === y); if (x.length < 2) return as.map(() => NaN);
  const mu = x.reduce((s, y) => s + y, 0) / x.length, sd = Math.sqrt(x.reduce((s, y) => s + (y - mu) ** 2, 0) / (x.length - 1));
  return as.map(a => v[a] === v[a] && sd > 0 ? (v[a] - mu) / sd : NaN); };
const meanSD = x => { const y = x.filter(v => v === v); if (!y.length) return [NaN, NaN, 0]; const mu = y.reduce((s, v) => s + v, 0) / y.length;
  return [mu, y.length > 1 ? Math.sqrt(y.reduce((s, v) => s + (v - mu) ** 2, 0) / (y.length - 1)) : 0, y.length]; };
function pepPlot(r, pi, k, W, big) {
  const o = PPO(); if (PHOS) o.show = "prec";   // phospho file: the row is one peptide, so show its precursors
  const { as, gs, gOf } = pepSamples(k), { peps, prec } = pepRows(r, pi), cols = INPUT.cols, z = o.scale === "z";
  const opt = (id, cur, list) => `<select data-pp="${id}">${list.map(([v, l]) => `<option value="${v}" ${v === cur ? "selected" : ""}>${l}</option>`).join("")}</select>`;
  const comp = k != null && o.samples === "comp";
  const ctl = `<div style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;padding:4px 10px">
    ${PHOS ? "" : opt("show", o.show, [["pep", "Peptides: mean ± SD per group"], ["prec", "Precursors: per sample"]])}
    ${opt("scale", o.scale, [["log2", "log2 intensity"], ["z", "z-score"]])}
    ${o.show === "pep" ? opt("order", o.order, [["pos", "in protein order"], ["int", "by intensity"]]) : ""}
    ${opt("samples", comp ? "comp" : "all", [...(k != null ? [["comp", "this comparison's samples"]] : []), ["all", "all samples"]])}
    ${comp ? `<label><input type="checkbox" data-pp="spqc" ${o.spqc ? "checked" : ""}> SPQC</label>` : ""}</div>`;
  const rows = o.show === "pep" ? peps : prec;
  if (!rows.length) return `<h4 style="border-top:1px solid #ddd">${PHOS ? "Precursors" : "Peptides"}</h4>${ctl}<div class="plotnote">No measured ${PHOS ? "precursors" : "peptides"} after the filters.</div>`;
  const mean = v => meanSD(as.map(a => v[a]))[0];
  const hasPos = rows.some(x => x.pos > 0);
  const ord = rows.slice();
  if (o.show === "pep" && o.order === "pos" && hasPos) ord.sort((x, y) => (x.pos || 1e9) - (y.pos || 1e9) || x.seq.localeCompare(y.seq));
  else ord.sort((x, y) => (mean(y.v) || -99) - (mean(x.v) || -99));
  const zk = `${pi}:${o.show}:${o.order}:${ord.length}`, PZ = o.show === "pep" && st.ppZoom?.key === zk ? st.ppZoom : null;
  const MAX = o.show === "pep" ? 300 : 30, off = PZ ? PZ.a : 0, shown = PZ ? ord.slice(PZ.a, PZ.b + 1) : ord.slice(0, MAX);
  const vals = shown.map(x => z ? zRow(x.v, as) : as.map(a => x.v[a]));   // [row][index into as]
  const H = big ? Math.max(300, Math.floor(window.innerHeight * .95 - 560)) : 260, refs = (g, mg, Y) => z ? [0, 1, -1].map(y => `<line x1="${mg.l}" x2="${W - mg.r}" y1="${Y(y)}" y2="${Y(y)}" stroke="#333" stroke-dasharray="1 3"/>`).join("") : "";
  let body;
  if (o.show === "pep") {
    const S2 = vals.map(v => gs.map(g => meanSD(as.map((a, j) => gOf(a) === g ? v[j] : NaN))));
    const ext = S2.flat().filter(s => s[0] === s[0]).flatMap(s => [s[0] - s[1], s[0] + s[1]]);
    let lo = Math.min(0, ...ext), hi = Math.max(z ? 1.2 : 1, ...ext); const pd = (hi - lo) * .05; lo = z ? lo - pd : 0; hi += pd;
    const labs = shown.map(x => x.pos ? `${x.pos}-${x.pos + x.seq.length - 1}` : x.seq.slice(0, 14));
    // wide enough for every peptide (at least 4 px a bar, 13 px a label); scrolls sideways when the protein has many
    const G0 = gs.length, Wp = Math.max(W, 62 + shown.length * Math.max(13, G0 * 4 + 4));
    const mg = { l: 52, r: 10, t: 10, b: 66 }, { Xc, bw, Y, g } = QC_.catFrame(Wp, H, mg, labs, lo, hi, z ? "z-score (mean ± SD)" : "log2 intensity (mean ± SD)");
    let b = g + (z ? [0, 1, -1].map(y => `<line x1="${mg.l}" x2="${Wp - mg.r}" y1="${Y(y)}" y2="${Y(y)}" stroke="#333" stroke-dasharray="1 3"/>`).join("") : ""); const G = gs.length, w = Math.max(2, Math.min(14, bw * .8 / G));
    const gcol = gn => sColor(cols[as.find(a => gOf(a) === gn)]);
    shown.forEach((x, i) => gs.forEach((gn, gi) => { const [mu, sd, n] = S2[i][gi]; if (mu !== mu) return;
      const cx = Xc(i) + (gi - (G - 1) / 2) * w, y0 = Y(Math.max(lo, 0)), y1 = Y(mu);
      const tip = `<b>${esc(x.seq)}</b>${x.pos ? ` (${x.pos}-${x.pos + x.seq.length - 1})` : ""}<br>${esc(gn)}: mean ${fmt(mu, 2)} ± ${fmt(sd, 2)} (${n} sample${n === 1 ? "" : "s"})`;
      b += `<rect x="${cx - w / 2}" y="${Math.min(y0, y1)}" width="${w}" height="${Math.max(.5, Math.abs(y0 - y1))}" fill="${gcol(gn)}" stroke="#333" stroke-width=".5" data-tip="${esc(tip)}"/>`;
      if (sd > 0) b += `<path d="M${cx},${Y(mu - sd)}V${Y(mu + sd)}M${cx - w / 4},${Y(mu + sd)}h${w / 2}M${cx - w / 4},${Y(mu - sd)}h${w / 2}" stroke="#222" fill="none"/>`; }));
    const leg = gs.map(gn => `<span style="margin-right:8px"><i class="swatch" style="background:${gcol(gn)}"></i>${esc(gn)}</span>`).join("");
    body = `<div style="overflow-x:auto;max-width:${W}px"><div class="ppz" style="position:relative;width:${Wp}px;cursor:crosshair" data-w="${Wp}" data-key="${esc(zk)}" data-ml="${mg.l}" data-bw="${bw}" data-off="${off}" data-n="${shown.length}">${QC_.svg(Wp, H, b).replace("<svg ", `<svg style="width:${Wp}px;max-width:none" `)}</div></div>` +
      `<div class="plotnote">${PZ ? `<b>Zoomed</b>: peptides ${PZ.a + 1}–${PZ.b + 1} of ${peps.length} <button class="btn" data-ppunzoom style="padding:0 6px">Reset zoom</button> · ` : peps.length > 1 ? "Drag across peptides to zoom in; double-click to zoom out. " : ""}${leg}${peps.length} peptide${peps.length === 1 ? "" : "s"}${!PZ && peps.length > MAX ? `, the first ${MAX} shown` : ""}${Wp > W ? " (scroll sideways)" : ""}; ${o.order === "pos" && hasPos ? "x: position in the protein (start-stop)" : hasPos ? "sorted by intensity" : "no positions in this report: sorted by intensity"}${z ? ". z-score: each peptide centred on its mean over the shown samples, in SDs" : ""}. Hover a bar for the sequence.</div>`;
  } else {
    const fl = vals.flat().filter(v => v === v); let lo = Math.min(...fl), hi = Math.max(...fl); const pd = (hi - lo) * .05 || .5; lo -= pd; hi += pd;
    const mg = { l: 52, r: 10, t: 10, b: 60 }, { Xc, Y, g } = QC_.catFrame(W, H, mg, as.map(a => sLabel(cols[a])), lo, hi, z ? "z-score" : "log2 (normalized)", { colors: as.map(a => sColor(cols[a])), bold: true });
    let b = g + refs(g, mg, Y);
    shown.forEach((x, zz) => { const hue = `hsl(${(zz * 47) % 360} 55% 45%)`, pts = [];
      vals[zz].forEach((v, j) => { if (v === v) pts.push([Xc(j), Y(v)]); });
      if (pts.length > 1) b += `<path d="M${pts.map(p => p.map(v => v.toFixed(1)).join(",")).join("L")}" fill="none" stroke="${hue}" stroke-width="1.4" data-tip="${esc(x.name)}"/>`;
      pts.forEach(p => b += `<circle cx="${p[0]}" cy="${p[1]}" r="2.5" fill="${hue}" data-tip="${esc(x.name)}"/>`); });
    body = QC_.svg(W, H, b) + `<div class="plotnote">${prec.length} precursor${prec.length === 1 ? "" : "s"}${prec.length > MAX ? `, the ${MAX} most intense shown` : ""}. Hover a line for the precursor.</div>`;
  }
  return `<h4 style="border-top:1px solid #ddd">${o.show === "pep" ? "Peptides" : "Precursors"}</h4>${ctl}${body}`;
}
function bindPepPlot(el) {
  $$("[data-pp]", el).forEach(c => c.onchange = () => { const o = PPO(); o[c.dataset.pp] = c.type === "checkbox" ? c.checked : c.value; st.pp = o; persist(); render(); });
  $$("[data-ppunzoom]", el).forEach(b => b.onclick = () => { st.ppZoom = null; render(); });
  $$(".ppz", el).forEach(z => xRangeZoom(z, (a, b) => { st.ppZoom = { key: z.dataset.key, a, b }; render(); }, () => { if (st.ppZoom) { st.ppZoom = null; render(); } }));
}
/* zoom on a category axis: drag across categories (bars, peptides) to keep a range; z carries the layout in data-*:
   w (drawn width; the SVG may be scaled to its box), ml / mb (margins), bw (category width), off (index of the first shown), n */
function dragX(z, mb, onPx, onReset) {   // drag across z; onPx(left, right) in drawn units (the SVG may be scaled to its box)
  const sc = () => z.getBoundingClientRect().width / (+z.dataset.w || z.getBoundingClientRect().width), at = e => (e.clientX - z.getBoundingClientRect().left) / sc();
  let x0 = null, rect = null;
  const move = e => { if (x0 == null) return; const x = at(e);
    if (!rect && Math.abs(x - x0) > 6) { rect = document.createElement("div"); rect.className = "zrect"; z.appendChild(rect); }
    if (rect) Object.assign(rect.style, { left: Math.min(x, x0) * sc() + "px", width: Math.abs(x - x0) * sc() + "px", top: 10 * sc() + "px", bottom: mb * sc() + "px" }); };
  const up = e => { window.removeEventListener("mousemove", move); window.removeEventListener("mouseup", up);
    if (x0 == null) return; const x = at(e), a = x0; x0 = null; if (!rect) return; rect.remove(); rect = null;
    if (Math.abs(x - a) > 6) onPx(Math.min(x, a), Math.max(x, a)); };
  z.onmousedown = e => { if (e.button) return; e.preventDefault(); x0 = at(e); window.addEventListener("mousemove", move); window.addEventListener("mouseup", up); };
  z.ondblclick = onReset;
}
/* zoom on a category axis (bars, boxes, peptides): data-* ml, mb, bw (category width), off (first shown), n (shown), w (drawn width) */
function xRangeZoom(z, onRange, onReset) {
  const ml = +z.dataset.ml, bw = +z.dataset.bw, off = +z.dataset.off, n = +z.dataset.n;
  dragX(z, +(z.dataset.mb || 66), (p0, p1) => { const i0 = Math.max(0, Math.floor((p0 - ml) / bw)), i1 = Math.min(n - 1, Math.floor((p1 - ml) / bw));
    if (i1 >= i0 && !(i0 === 0 && i1 === n - 1)) onRange(off + i0, off + i1); }, onReset);
}
/* zoom on a numeric x axis (lines, histograms): data-* ml, mr, mb, w, x0, x1 (the range drawn) */
function numRangeZoom(z, onRange, onReset) {
  const ml = +z.dataset.ml, mr = +z.dataset.mr, W = +z.dataset.w, x0 = +z.dataset.x0, x1 = +z.dataset.x1, v = p => x0 + (p - ml) / (W - ml - mr) * (x1 - x0);
  dragX(z, +(z.dataset.mb || 38), (p0, p1) => { const a = Math.max(x0, v(p0)), b = Math.min(x1, v(p1)); if (b > a) onRange(a, b); }, onReset);
}

/* ---------- the proteins table: search, filter, sort, stars ---------- */
function cmpTable(box, r, k) {
  const c = r.comps[k], x = cmpExtra(r, k), rows = r.prot.rows, stars = starred(), f = st.cmpFilter || "called", q = (st.cmpQ || "").toLowerCase();
  let ids = []; for (let i = 0; i < rows.length; i++) {
    const pi = rows[i];
    if (f === "called" && !c.call[i]) continue; if (f === "up" && c.call[i] <= 0) continue; if (f === "down" && c.call[i] >= 0) continue;
    if (f === "tested" && !c.keepMF[i]) continue; if (f === "starred" && !stars.has(pi)) continue; if (f === "flagged" && !addedWhy(pi)) continue;
    if (PHOS && !P[pi].phos) continue;   // phospho files: only the phosphopeptides (the tested rows)
    if (st.cmpLoc === "Y" && P[pi].cls !== "Y") continue; if (st.cmpLoc === "YP" && P[pi].cls !== "Y" && P[pi].cls !== "P") continue;
    if (q && !`${P[pi].gene} ${P[pi].g} ${P[pi].n} ${P[pi].desc} ${P[pi].mod || ""}`.toLowerCase().includes(q)) continue;
    ids.push(i); }
  const key = st.cmpSort || "p", dir = st.cmpDir || 1, val = { p: i => c.p[i], fc: i => Math.abs(c.fc[i]), gene: i => P[rows[i]].gene || P[rows[i]].acc, padj: i => c.padj[i], mf: i => c.mf[i], np: i => r.prot.np[i] }[key];
  ids.sort((a, b) => { const va = val(a), vb = val(b); if (typeof va === "string") return dir * va.localeCompare(vb); return dir * ((va === va ? va : Infinity) - (vb === vb ? vb : Infinity)); });
  const pg = Math.min(st.cmpPage || 0, Math.max(0, Math.ceil(ids.length / 100) - 1)), page = ids.slice(pg * 100, pg * 100 + 100);
  const th = (k2, l, t) => `<th data-csort="${k2}" style="cursor:pointer" title="${t || "sort"}">${l}${key === k2 ? (dir > 0 ? " ▲" : " ▼") : ""}</th>`;
  box.style.display = "flex"; box.style.gap = "10px"; box.style.alignItems = "flex-start";
  box.innerHTML = `<div class="card" style="flex:1.4;min-width:560px"><h4>${ROW.Many}: ${esc(compName(st.proc.stats.comps[k]))}</h4>
    <div class="acts" style="padding:4px 10px;display:flex;gap:6px;align-items:center;flex-wrap:wrap">
      <select id="cmpf">${Object.entries({ called: "Called (up or down)", up: "Up", down: "Down", tested: "All tested", all: "All", starred: "Starred", flagged: "Added material" }).map(([v, l]) => `<option value="${v}" ${v === f ? "selected" : ""}>${l}</option>`).join("")}</select>
      ${PHOS ? `<select id="cmploc" data-tip="${esc(locTip())}">${[["", "any localization"], ["Y", "localized (Y)"], ["YP", "≥ 1 site localized (Y or P)"]].map(([v, l]) => `<option value="${v}" ${v === (st.cmpLoc || "") ? "selected" : ""}>${l}</option>`).join("")}</select>` : ""}
      <input id="cmpq" value="${esc(st.cmpQ || "")}" placeholder="search gene, ${PHOS ? "site, sequence" : "accession"}, description" style="width:240px">
      <span class="ev">${ids.length.toLocaleString()} ${ROW.many}</span>
      <span style="margin-left:auto">${pg > 0 ? `<button class="btn" data-cpage="${pg - 1}">‹</button>` : ""} page ${pg + 1} of ${Math.max(1, Math.ceil(ids.length / 100))} ${(pg + 1) * 100 < ids.length ? `<button class="btn" data-cpage="${pg + 1}">›</button>` : ""}</span></div>
    <div style="max-height:calc(100vh - 290px);overflow:auto"><table class="grid" style="width:100%"><tr><th>★</th>${th("gene", PHOS ? "Phosphopeptide" : "Gene")}<th>${PHOS ? "Modified sequence" : "Protein group"}</th>${PHOS ? `<th data-tip="${esc(locTip())}">Localization</th>` : "<th>Description</th>"}${th("np", "Prec.", "precursors used")}${th("fc", "FC", "sort by the size of the fold change")}${th("p", "p")}${th("padj", "BH p")}${th("mf", "MF", "missing factor")}<th>Call</th><th>Note</th></tr>
    ${page.map(i => { const pi = rows[i]; return `<tr data-cprot="${pi}" style="cursor:pointer;${pi === st.cmpProt ? "background:#e6f0fb" : ""}"><td data-cstar="${pi}" style="color:#d35400">${stars.has(pi) ? "★" : "☆"}</td><td><b>${esc(P[pi].gene)}</b></td>${PHOS ? `<td style="font-family:monospace">${esc(P[pi].mod)}</td><td style="white-space:nowrap">${locHTML(P[pi])}</td>` : `<td>${esc(P[pi].g)}</td><td>${esc(P[pi].desc)}</td>`}
      <td class="num">${r.prot.np[i]}</td><td class="num">${fmtFC(c.fc[i])}</td><td class="num">${fmtP(c.p[i])}</td><td class="num">${fmtP(c.padj[i])}</td><td class="num">${fmt(c.mf[i], 2)}</td><td>${callTxt(c.call[i])}</td>
      <td class="ev">${[addedWhy(pi), x.onoff[i] ? "one side only" : ""].filter(Boolean).map(esc).join("; ")}</td></tr>`; }).join("")}</table></div></div>
    <div id="cmpprot" style="flex:1;min-width:380px"></div>`;
  $("#cmpf").onchange = e => { st.cmpFilter = e.target.value; st.cmpPage = 0; render(); };
  if ($("#cmploc")) $("#cmploc").onchange = e => { st.cmpLoc = e.target.value; st.cmpPage = 0; render(); };
  $("#cmpq").oninput = e => { clearTimeout(cmpTable.t); cmpTable.t = setTimeout(() => { st.cmpQ = e.target.value; st.cmpPage = 0; render(); const el = $("#cmpq"); el.focus(); el.setSelectionRange(el.value.length, el.value.length); }, 300); };
  $$("[data-csort]", box).forEach(el => el.onclick = () => { const k2 = el.dataset.csort; st.cmpDir = st.cmpSort === k2 ? -(st.cmpDir || 1) : (k2 === "fc" || k2 === "mf" || k2 === "np" ? -1 : 1); st.cmpSort = k2; render(); });
  $$("[data-cpage]", box).forEach(el => el.onclick = () => { st.cmpPage = +el.dataset.cpage; render(); });
  $$("[data-cstar]", box).forEach(el => el.onclick = e => { e.stopPropagation(); const pi = +el.dataset.cstar, s = starred(); s.has(pi) ? s.delete(pi) : s.add(pi); st.stars = [...s]; persist(); render(); });
  $$("[data-cprot]", box).forEach(el => el.onclick = () => { st.cmpProt = +el.dataset.cprot; render(); });
  protPanel($("#cmpprot"), r, k);
}

/* ---------- heatmap: z-scores of the chosen proteins, rows and samples clustered (average linkage) ---------- */
var hmDragged = false;   // a drag on the heatmap is not a click on a cell
function hclustOrder(n, dist) {   // average-linkage agglomerative clustering; returns the leaf order
  const D = Array.from({ length: n }, (_, i) => Float64Array.from({ length: n }, (_, j) => i === j ? 0 : dist(i, j)));
  const size = new Array(n).fill(1), members = Array.from({ length: n }, (_, i) => [i]), alive = new Set(Array.from({ length: n }, (_, i) => i));
  while (alive.size > 1) {
    let a = -1, b = -1, best = Infinity; const al = [...alive];
    for (let x = 0; x < al.length; x++) for (let y = x + 1; y < al.length; y++) { const d = D[al[x]][al[y]]; if (d < best) { best = d; a = al[x]; b = al[y]; } }
    for (const c of alive) if (c !== a && c !== b) { const d = (D[a][c] * size[a] + D[b][c] * size[b]) / (size[a] + size[b]); D[a][c] = D[c][a] = d; }
    members[a] = members[a].concat(members[b]); size[a] += size[b]; alive.delete(b);
  }
  return members[[...alive][0]] || [];
}
function cmpHeatmap(box, r, k) {
  const c = r.comps[k], x = cmpExtra(r, k), rows = r.prot.rows, m = INPUT.m, stars = starred(), mode = st.hmRows || "this", scope = st.hmCols || "comp";
  let ids = [];
  for (let i = 0; i < rows.length; i++) {
    if (mode === "this" && !c.call[i]) continue;
    if (mode === "any" && !(r.comps || []).some(cc => cc && cc.call[i])) continue;
    if (mode === "starred" && !stars.has(rows[i])) continue; ids.push(i); }
  ids.sort((a, b) => c.p[a] - c.p[b]); const capped = ids.length > 400; ids = ids.slice(0, 400);
  const cols = scope === "comp" ? [...x.nc, ...x.dc] : Array.from({ length: m }, (_, a) => a).filter(a => st.showSPQC || !INPUT.groups.find(g => g.cols.includes(a))?.spqc);
  const Z = ids.map(i => { const v = cols.map(a => r.prot.M[i * m + a]), f = v.filter(t => t === t), mu = QS.mean(f), sd = QS.sd(f) || 1; return v.map(t => t === t ? (t - mu) / sd : NaN); });
  const rd = (p, q) => { let s = 0, n = 0; for (let j = 0; j < cols.length; j++) { const d = Z[p][j] - Z[q][j]; if (d === d) { s += d * d; n++; } } return n ? Math.sqrt(s / n) : 9; };
  const cd = (p, q) => { let s = 0, n = 0; for (let t = 0; t < ids.length; t++) { const d = Z[t][p] - Z[t][q]; if (d === d) { s += d * d; n++; } } return n ? Math.sqrt(s / n) : 9; };
  let ro = ids.length > 1 ? hclustOrder(ids.length, rd) : ids.map((_, t) => t); const co = cols.length > 1 && ids.length > 1 ? hclustOrder(cols.length, cd) : cols.map((_, t) => t);
  const hk = `${k}:${mode}:${scope}:${ids.length}`, HZ = st.hmZoom?.key === hk ? st.hmZoom : null, roAll = ro;
  if (HZ) ro = ro.slice(HZ.a, HZ.b + 1);
  const big = isBig(box), W = big ? Math.max(600, Math.floor((box.clientWidth - 30) * .62)) : Math.min(1100, box.clientWidth - 30), lab = 130, top = 90, cw = Math.max(10, Math.min(big ? 80 : 46, (W - lab - 20) / cols.length)), ch = ro.length ? Math.max(2, Math.min(big ? 18 : 14, (big ? box.clientHeight - 220 : 620) / ro.length)) : 10;
  const col = z => { if (z !== z) return "#eee"; const t = Math.max(-1, Math.min(1, z / 2.5)), a = t > 0 ? [192, 57, 43] : [44, 111, 187], w = Math.abs(t); return `rgb(${[0, 1, 2].map(i => Math.round(255 + (a[i] - 255) * w))})`; };
  let b = "";
  co.forEach((cj, xj) => { const a = cols[cj]; b += `<text transform="translate(${lab + (xj + .6) * cw} ${top - 5}) rotate(-55)" class="lab" style="fill:${sColor(INPUT.cols[a])}">${esc(sLabel(INPUT.cols[a]))}</text>`; });
  ro.forEach((t, y) => { const i = ids[t], pi = rows[i];
    if (ch >= 9) b += `<text x="${lab - 4}" y="${top + y * ch + ch * .8}" text-anchor="end" class="lab" style="cursor:pointer" data-hprot="${pi}">${stars.has(pi) ? "★ " : ""}${esc(P[pi].gene || P[pi].acc)}</text>`;
    co.forEach((cj, xj) => { const a = cols[cj], z = Z[t][cj];
      b += `<rect x="${lab + xj * cw}" y="${top + y * ch}" width="${cw - .5}" height="${Math.max(1, ch - .3)}" fill="${col(z)}" data-hprot="${pi}" style="cursor:pointer" data-tip="<b>${esc(P[pi].gene || P[pi].acc)}</b> · ${esc(sLabel(INPUT.cols[a]))}<br>z ${fmt(z, 2)} · log2 ${fmt(r.prot.M[i * m + a], 2)}${r.meas[i * m + a] ? "" : "<br><i>not measured</i>"}"/>`; }); });
  const H = top + ro.length * ch + 30;
  box.style.display = "flex"; box.style.gap = "10px"; box.style.alignItems = "flex-start";
  box.innerHTML = `<div class="card" style="width:${W + 20}px"><h4>Heatmap${big ? "" : popBtn("cmp")}<span class="help" data-tip="z-score of the processed log2 value per ${ROW.one} (row) across the samples shown; rows and samples are ordered by average-linkage clustering. Red above the row's mean, blue below; grey = no value.">?</span></h4>
    <div class="acts" style="padding:4px 10px;display:flex;gap:6px;align-items:center;flex-wrap:wrap">Proteins
      <select id="hmrows">${Object.entries({ this: "called in this comparison", any: "called in any comparison", starred: "starred" }).map(([v, l]) => `<option value="${v}" ${v === mode ? "selected" : ""}>${l}</option>`).join("")}</select>
      Samples <select id="hmcols"><option value="comp" ${scope === "comp" ? "selected" : ""}>this comparison's</option><option value="all" ${scope === "all" ? "selected" : ""}>all${st.showSPQC ? " (with SPQC)" : ""}</option></select>
      <span class="ev">${ids.length.toLocaleString()} ${ROW.many}${capped ? " (the 400 with the lowest p)" : ""}${HZ ? ` · <b>zoomed</b>: rows ${HZ.a + 1}–${HZ.b + 1} <button class="btn" data-hmunzoom style="padding:0 6px">Reset zoom</button>` : ids.length > 1 ? " · drag down the rows to zoom in" : ""}</span></div>
    ${ids.length ? `<div id="hmbox" style="position:relative;cursor:ns-resize" data-w="${W}">${QC_.svg(W, H, b)}</div>` : `<div class="empty">No ${ROW.many} to show.</div>`}</div><div id="cmpprot" style="flex:1;min-width:380px"></div>`;
  $("#hmrows").onchange = e => { st.hmRows = e.target.value; render(); };
  $("#hmcols").onchange = e => { st.hmCols = e.target.value; render(); };
  $$("[data-hprot]", box).forEach(el => el.onclick = () => { if (!hmDragged) { st.cmpProt = +el.dataset.hprot; render(); } });
  $$("[data-hmunzoom]", box).forEach(el => el.onclick = () => { st.hmZoom = null; render(); });
  const hb = $("#hmbox");
  if (hb) {   // drag down the rows to keep that range; double-click goes back
    const sc = () => hb.getBoundingClientRect().width / W, at = e => (e.clientY - hb.getBoundingClientRect().top) / sc(), off = HZ ? HZ.a : 0;
    let y0 = null, rect = null;
    const move = e => { if (y0 == null) return; const y = at(e);
      if (!rect && Math.abs(y - y0) > 6) { rect = document.createElement("div"); rect.className = "zrect"; hb.appendChild(rect); }
      if (rect) Object.assign(rect.style, { top: Math.min(y, y0) * sc() + "px", height: Math.abs(y - y0) * sc() + "px", left: lab * sc() + "px", right: "0px" }); };
    const up = e => { window.removeEventListener("mousemove", move); window.removeEventListener("mouseup", up);
      if (y0 == null) return; const y = at(e), a = y0; y0 = null; if (!rect) return; rect.remove(); rect = null; hmDragged = true; setTimeout(() => { hmDragged = false; }, 0);
      const r0 = Math.max(0, Math.floor((Math.min(y, a) - top) / ch)), r1 = Math.min(ro.length - 1, Math.floor((Math.max(y, a) - top) / ch));
      if (r1 > r0 && !(r0 === 0 && r1 === ro.length - 1)) { st.hmZoom = { key: hk, a: off + r0, b: off + r1 }; render(); } };
    hb.onmousedown = e => { if (e.button) return; e.preventDefault(); y0 = at(e); window.addEventListener("mousemove", move); window.addEventListener("mouseup", up); };
    hb.ondblclick = () => { if (st.hmZoom) { st.hmZoom = null; render(); } };
  }
  if (box.clientWidth - W > 420) protPanel($("#cmpprot"), r, k);
  else if ($("#cmpprot")) $("#cmpprot").remove();
}

/* ---------- Venn: the called proteins of 2 or 3 comparisons ---------- */
function cmpVenn(box, r, k) {
  const applied = st.proc.stats.comps || [], ok = applied.map((_, kk) => kk).filter(kk => r.comps[kk]);
  let selV = (st.vennSel || []).filter(kk => ok.includes(kk)); if (selV.length < 2) selV = ok.slice(0, 3);
  const dir = st.vennDir || "any", rows = r.prot.rows;
  const setOf = kk => { const c = r.comps[kk], s = new Set(); for (let i = 0; i < rows.length; i++) if (dir === "up" ? c.call[i] > 0 : dir === "down" ? c.call[i] < 0 : c.call[i]) s.add(i); return s; };
  const picks = `<div class="acts" style="padding:4px 10px;display:flex;gap:10px;align-items:center;flex-wrap:wrap">${ok.map(kk => `<label><input type="checkbox" data-vsel="${kk}" ${selV.includes(kk) ? "checked" : ""}> ${esc(compName(applied[kk]))}</label>`).join("")}
    <select id="vdir">${Object.entries({ any: "up or down", up: "up", down: "down" }).map(([v, l]) => `<option value="${v}" ${v === dir ? "selected" : ""}>${l}</option>`).join("")}</select></div>`;
  box.style.display = "block";
  if (selV.length < 2) { box.innerHTML = `<div class="card"><h4>Venn</h4>${picks}<div class="empty">The Venn needs at least two usable comparisons.</div></div>`; bindVenn(box, selV); return; }
  selV = selV.slice(0, 3); const S = selV.map(setOf), all = new Set(S.flatMap(s => [...s])), region = i => S.map(s => s.has(i) ? 1 : 0).join("");
  const counts = {}; for (const i of all) { const key = region(i); counts[key] = (counts[key] || 0) + 1; }
  const W = 560, H = selV.length === 2 ? 330 : 470, R0 = 125, cs = ["#257de0", "#f47230", "#2e9d2e"];
  const ctr = selV.length === 2 ? [[210, 165], [350, 165]] : [[215, 165], [345, 165], [280, 280]];
  const pos = selV.length === 2 ? { "10": [150, 170], "01": [410, 170], "11": [280, 170] }
    : { "100": [160, 130], "010": [400, 130], "001": [280, 360], "110": [280, 115], "101": [200, 260], "011": [360, 260], "111": [280, 205] };
  let b = ctr.map(([cx, cy], t) => `<circle cx="${cx}" cy="${cy}" r="${R0}" fill="${cs[t]}" fill-opacity=".14" stroke="${cs[t]}" stroke-width="2"/>`).join("");
  b += selV.map((kk, t) => { const [cx, cy] = ctr[t], ty = selV.length === 3 && t === 2 ? cy + R0 + 18 : cy - R0 - 8; return `<text x="${cx}" y="${ty}" text-anchor="middle" style="font-weight:bold;fill:${cs[t]}">${esc(compName(applied[kk]))} (${S[t].size})</text>`; }).join("");
  b += Object.entries(pos).map(([key, [x0, y0]]) => `<text x="${x0}" y="${y0}" text-anchor="middle" data-vreg="${key}" style="font-size:18px;cursor:pointer;font-weight:${st.vennReg === key ? "bold" : "normal"};text-decoration:${st.vennReg === key ? "underline" : "none"}" data-tip="click for the list">${counts[key] || 0}</text>`).join("");
  const reg = st.vennReg && st.vennReg.length === selV.length ? st.vennReg : null, list = reg ? [...all].filter(i => region(i) === reg) : [];
  const tbl = reg ? `<h4 style="border-top:1px solid #ddd">${list.length} ${ROW.many}: ${selV.map((kk, t) => (reg[t] === "1" ? "in " : "not in ") + compName(applied[kk])).map(esc).join(", ")}</h4>
    <div style="max-height:${isBig(box) ? "calc(95vh - 520px)" : "320px"};overflow:auto"><table class="grid" style="width:100%"><tr>${PHOS ? "<th>Phosphopeptide</th><th>Modified sequence</th><th>Localization</th>" : "<th>Gene</th><th>Protein group</th><th>Description</th>"}${selV.map(kk => `<th>FC ${esc(compName(applied[kk]))}</th>`).join("")}</tr>
    ${list.slice(0, 500).map(i => `<tr data-cprot="${rows[i]}" style="cursor:pointer">${PHOS ? `<td><b>${esc(P[rows[i]].gene)}</b></td><td style="font-family:monospace">${esc(P[rows[i]].mod || "")}</td><td style="white-space:nowrap">${locHTML(P[rows[i]])}</td>` : `<td><b>${esc(P[rows[i]].gene)}</b></td><td>${esc(P[rows[i]].g)}</td><td>${esc(P[rows[i]].desc)}</td>`}${selV.map(kk => `<td class="num">${fmtFC(r.comps[kk].fc[i])}</td>`).join("")}</tr>`).join("")}</table></div>` : `<div class="plotnote">Click a number for its ${ROW.many}.</div>`;
  box.innerHTML = `<div class="card" style="width:${W + 260}px"><h4>Venn: ${ROW.many} called (${dir === "any" ? "up or down" : dir})${isBig(box) ? "" : popBtn("cmp")}<span class="help" data-tip="${ROW.Many === "Protein groups" ? "Proteins" : ROW.Many} called in each comparison with the current cutoffs. Up to three comparisons.">?</span></h4>${picks}${QC_.svg(W, H, b)}${tbl}</div>`;
  bindVenn(box, selV);
  $$("[data-vreg]", box).forEach(el => el.onclick = () => { st.vennReg = el.dataset.vreg; render(); });
  $$("[data-cprot]", box).forEach(el => el.onclick = () => { st.cmpProt = +el.dataset.cprot; st.cmpTab = "volcano"; render(); });
}
function bindVenn(box, selV) {
  $$("[data-vsel]", box).forEach(el => el.onchange = () => { const kk = +el.dataset.vsel; let s = selV.filter(x => x !== kk); if (el.checked) s.push(kk); st.vennSel = s.sort((a, b) => a - b).slice(0, 3); st.vennReg = null; render(); });
  if ($("#vdir")) $("#vdir").onchange = e => { st.vennDir = e.target.value; st.vennReg = null; render(); };
}
