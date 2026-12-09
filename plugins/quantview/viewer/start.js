/* QuantView New Experiment page (served by the R engine in start mode: python3 -m quantview start).
   Steps: 1 search report -> 2 sample list from PAMLIMS -> 3 samples & groups -> 4 build and open. */
"use strict";
const $ = s => document.querySelector(s);
const esc = s => String(s ?? "").replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const api = async (path, body) => {
  const r = await fetch("api/" + path, body ? { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) } : {});
  const j = await r.json(); if (!r.ok && !j.error) j.error = "HTTP " + r.status; return j;
};
const mb = n => n > 1e9 ? (n / 1e9).toFixed(1) + " GB" : n > 1e6 ? (n / 1e6).toFixed(1) + " MB" : n > 1e3 ? (n / 1e3).toFixed(0) + " kB" : n + " B";
const row = (ok, k, val, ev) => `<div class="steprow"><span class="ic ${ok === true ? "ok" : ok === false ? "bad" : "warn"}">${ok === true ? "✔" : ok === false ? "✖" : "▲"}</span><span class="k">${k}</span><span>${val}${ev ? `<div class="ev">${ev}</div>` : ""}</span></div>`;

const st = JSON.parse(localStorage.getItem("qnStart") || "null") || { step: 1, dir: "", report: "", det: null, lims: null };
const save = () => localStorage.setItem("qnStart", JSON.stringify(st));

const STEPS = [
  [1, "Search report", '<rect x="9" y="3" width="24" height="32" fill="#fff" stroke="#666"/><g stroke="#3d85c6" stroke-width="2"><line x1="13" y1="10" x2="29" y2="10"/><line x1="13" y1="16" x2="29" y2="16"/><line x1="13" y1="22" x2="24" y2="22"/></g><circle cx="33" cy="27" r="6" fill="none" stroke="#f47230" stroke-width="2.5"/><line x1="37" y1="31" x2="42" y2="36" stroke="#f47230" stroke-width="3"/>'],
  [2, "Sample list (PAMLIMS)", '<rect x="6" y="5" width="34" height="28" fill="#fff" stroke="#666"/><path d="M6 12 H40 M6 19 H40 M6 26 H40 M16 5 V33" stroke="#9bc"/><rect x="6" y="5" width="34" height="7" fill="#2e8b57" opacity=".75"/><path d="M27 22 l4 4 l9 -10" stroke="#2e8b2e" stroke-width="3" fill="none"/>'],
  [3, "Samples & groups", '<rect x="3" y="6" width="12" height="28" fill="#e3f0fb" stroke="#257de0"/><rect x="18" y="6" width="12" height="28" fill="#fde9dc" stroke="#f47230"/><rect x="33" y="6" width="12" height="28" fill="#eee" stroke="#888"/>'],
  [4, "Build & open", '<g fill="#fff" stroke="#3d85c6" stroke-width="2"><rect x="4" y="10" width="16" height="20" rx="2"/></g><path d="M22 20 H34" stroke="#3d85c6" stroke-width="3"/><path d="M30 14 l6 6 l-6 6" stroke="#3d85c6" stroke-width="3" fill="none"/><rect x="37" y="8" width="8" height="24" fill="#2e8b2e" opacity=".7"/>'],
];
const reached = n => n === 1 || (n === 2 && st.det && !st.det.error) || (n === 3 && st.lims && st.lims.written_or_kept) || (n === 4 && !!st.sheet?.saved && !st.sheet.dirty);

function nav() {
  $("#nav").innerHTML = STEPS.map(([n, l, svg]) => `<div class="navbtn ${n === st.step ? "active" : ""} ${reached(n) ? "" : "locked"} ${reached(n + 1) && n < st.step ? "done" : ""}" data-step="${n}">
    <svg viewBox="0 0 48 40">${svg}</svg><span>${n}. ${l}</span></div>`).join("") +
    `<div id="dashboard" style="overflow-wrap:anywhere">${st.report ? `<b>project ${esc(st.det?.project || "")}</b><br>${esc(st.report.split("/").pop())}` : "New experiment"}${st.lims?.order ? `<br>order ${esc(st.lims.order.order_id)}<br>${st.lims.order.samples.length} LIMS samples` : ""}</div>`;
  document.querySelectorAll("#nav .navbtn").forEach(b => b.onclick = () => go(+b.dataset.step));
}
function go(n) { st.step = n; save(); render(); }
function render() {
  nav();
  $("#tbtext").textContent = ["", "Step 1 of 4: choose the Spectronaut report", "Step 2 of 4: get the sample list from PAMLIMS", "Step 3 of 4: samples and groups", "Step 4 of 4: build the QuantView file"][st.step];
  [null, step1, step2, step3, step4][st.step]();
}

/* ---------- Step 1: the search report ---------- */
async function step1() {
  const v = $("#view-step");
  v.innerHTML = `<div class="pane grow"><div class="pane-title">Step 1: choose the search report</div><div class="pane-body setup">
    <h2>Which Spectronaut report is this experiment?</h2>
    <p class="ev">Pick the precursor report (.tsv) exported from Spectronaut. QuantView reads the project number from its run names and
    file name, then finds the sample list in PAMLIMS. Nothing is changed in the folder except the sample list you save in step 2.</p>
    <div class="fpath"><button class="btn" id="up" title="Parent folder">⬆ Up</button><input id="dir" value="${esc(st.dir)}" spellcheck="false"><button class="btn" id="goDir">Open folder</button></div>
    <div class="flist" id="flist"><div class="busy">Reading the folder...</div></div>
    <div id="chosen"></div></div></div>`;
  const ls = async d => {
    const r = await api("ls?dir=" + encodeURIComponent(d || ""));
    if (r.error) { $("#flist").innerHTML = `<div class="errbox">${esc(r.error)}</div>`; return; }
    st.dir = r.dir; save(); $("#dir").value = r.dir;
    const files = r.files.slice().sort((a, b) => (a.kind !== "report") - (b.kind !== "report") || a.name.localeCompare(b.name));
    $("#flist").innerHTML = `<table class="grid"><tr><th>Name</th><th>Size</th><th>Modified</th><th></th></tr>
      ${r.dirs.map(d => `<tr class="dir" data-dir="${esc(r.dir + "/" + d)}"><td>${esc(d)}</td><td></td><td></td><td></td></tr>`).join("")}
      ${files.map(f => `<tr class="${f.kind}" ${f.kind === "report" ? `data-file="${esc(r.dir + "/" + f.name)}"` : ""}><td>${esc(f.name)}</td><td class="num">${mb(f.size)}</td><td>${esc(f.modified)}</td>
        <td>${f.kind === "report" ? `<button class="btn primary" data-use="${esc(r.dir + "/" + f.name)}">Use this report</button>` : f.kind === "lims" ? "PAMLIMS sample list" : ""}</td></tr>`).join("")}
      ${!r.dirs.length && !files.length ? `<tr><td colspan="4" class="ev">empty folder</td></tr>` : ""}</table>`;
    $("#flist").querySelectorAll("tr[data-dir]").forEach(t => t.ondblclick = t.onclick = () => ls(t.dataset.dir));
    $("#flist").querySelectorAll("[data-use]").forEach(b => b.onclick = e => { e.stopPropagation(); useReport(b.dataset.use); });
  };
  $("#up").onclick = () => ls(st.dir.replace(/\/[^/]+$/, "") || "/");
  $("#goDir").onclick = () => ls($("#dir").value.trim());
  $("#dir").onkeydown = e => { if (e.key === "Enter") ls($("#dir").value.trim()); };
  await ls(st.dir);
  if (st.det && st.report) showDetect();
}
async function useReport(path) {
  st.report = path; st.det = null; st.lims = null; save();
  $("#chosen").innerHTML = `<div class="busy">Reading the columns of ${esc(path.split("/").pop())}...</div>`;
  const d = await api("detect", { report: path });
  const proj = {}; (d.runs || []).forEach(r => { const m = r.match(/_(\d{5})_\d{6}$/); if (m) proj[m[1]] = (proj[m[1]] || 0) + 1; });
  const fm = path.split("/").pop().match(/(?<!\d)(\d{5})(?!\d)/);
  const c = [...new Set([...Object.keys(proj), ...(fm ? [fm[1]] : [])])];
  st.det = { ...d, fromRuns: proj, fromName: fm ? fm[1] : "", project: c.length === 1 ? c[0] : "", candidates: c };
  save(); nav(); showDetect();
}
function showDetect() {
  const d = st.det;
  if (d.error) { $("#chosen").innerHTML = `<div class="errbox">${esc(d.error)}</div>`; return; }
  const lvl = { precursor: "Precursor level (rolls up to peptides and proteins)", protein: "Protein level", ptm: "PTM site level" }[d.level] || d.level;
  const nr = d.runs.length, pr = Object.entries(d.fromRuns).map(([k, n]) => `${k} in ${n} of ${nr} run names`).join(", ");
  $("#chosen").innerHTML = `<h2 style="margin-top:16px">${esc(st.report.split("/").pop())}</h2>
    ${row(true, "Search report", esc(st.report), `${mb(d.size)} · ${d.n_columns} columns`)}
    ${row(d.format.startsWith("Spectronaut (pivot") ? true : false, "Format", esc(d.format), d.format.startsWith("Spectronaut (pivot") ? "Spectronaut pivot report: one column set per run" : "QuantView reads Spectronaut pivot reports for now")}
    ${row(true, "Data level", esc(lvl), esc(d.evidence[0]))}
    ${row(nr >= 2 ? true : false, "Runs", `${nr} runs`, d.runs.map(esc).join("<br>"))}
    ${row(d.project ? true : d.candidates.length ? null : false, "Project number", d.project ? `<b>${esc(d.project)}</b>` : d.candidates.length ? "unclear: " + d.candidates.map(esc).join(", ") : "not found",
        `${pr || "not in the run names"}; file name: ${esc(d.fromName || "none")}`)}
    <div class="acts"><button class="btn primary" id="next" ${d.project ? "" : "disabled"}>Next: find the sample list in PAMLIMS ▶</button></div>`;
  $("#next").onclick = () => go(2);
}

/* ---------- Step 2: the sample list from PAMLIMS ---------- */
async function step2(order) {
  const v = $("#view-step"), d = st.det;
  v.innerHTML = `<div class="pane grow"><div class="pane-title">Step 2: the sample list from PAMLIMS</div><div class="pane-body setup">
    <h2>Project ${esc(d.project)} ${order ? `<span class="badge">order ${esc(order)}</span>` : ""}</h2><div id="lres"><div class="busy">Logging in to PAMLIMS and ${order ? "reading order " + esc(order) : "searching for project " + esc(d.project)}...
    (a few seconds)</div></div></div></div>`;
  if (!st.lims || st.lims.report !== st.report || order) {
    const r = await api("lims", { report: st.report, order: order || "", save: false });
    st.lims = { ...r, report: st.report }; save();
  }
  showLims();
}
function showLims() {
  const r = st.lims, d = st.det, el = $("#lres");
  if (r.error) {
    const login = /login/i.test(r.error);
    el.innerHTML = `<div class="errbox">${esc(r.error)}</div>${login ? `<p>QuantView needs your PAMLIMS login once per computer account. In a terminal, run
      <code>python3 -m quantview lims-login</code> (it asks for your email and password; the password is not shown and is saved only for your account), then press Try again.</p>` : ""}
      <div class="acts"><button class="btn primary" id="again">Try again</button></div>`;
    $("#again").onclick = () => { st.lims = null; step2(); }; return;
  }
  const orders = r.orders || [];
  let h = row(true, "Project number", `<b>${esc(r.project)}</b>`, "from the report's run names and file name") +
    row(orders.length === 1 || r.order ? true : orders.length ? null : false, "PAMLIMS search", `${orders.length} order${orders.length === 1 ? "" : "s"} of project ${esc(r.project)}`,
      `search hits: ${(r.hits || []).map(esc).join(", ") || "none"} (the search also finds orders that only mention the number; only orders whose project number is ${esc(r.project)} are kept)`);
  if (!r.order) {
    h += orders.length ? `<p>This project has several orders. Which one is this report?</p><table class="grid"><tr><th>Order</th><th>Customer</th><th>PI</th><th>Samples</th><th>Status</th><th>Submitted</th><th></th></tr>
      ${orders.map(o => `<tr><td>${esc(o.order_id)}</td><td>${esc(o.customer)}</td><td>${esc(o.pi)}</td><td>${o.samples}</td><td>${esc(o.status)}</td><td>${esc(o.submitted)}</td><td><button class="btn" data-o="${esc(o.order_id)}">Use</button></td></tr>`).join("")}</table>`
      : `<p>No PAMLIMS order has project number ${esc(r.project)}. If you know the order ID, enter it:</p>`;
    h += `<div class="acts">Order ID <input id="oid" size="8"> <button class="btn" id="ouse">Read this order</button></div>`;
    el.innerHTML = h;
    el.querySelectorAll("[data-o]").forEach(b => b.onclick = () => step2(b.dataset.o));
    $("#ouse").onclick = () => $("#oid").value.trim() && step2($("#oid").value.trim());
    return;
  }
  const o = r.order, det = o.details || {}, S = o.samples;
  const runsOf = id => d.runs.filter(x => x.includes("ID" + id) || x.includes(id));
  const unmatched = d.runs.filter(x => !S.some(s => x.includes(String(s.ID))));
  const cols = ["ID", "Name", "Notes", "Solvent", "Volume", "pH"].filter(c => c === "ID" || c === "Name" || S.some(s => s[c] != null && s[c] !== ""));
  h += row(true, "Order", `<b>${esc(o.order_id)}</b> · ${esc(o.customer)} · PI ${esc(o.pi)}`, `status ${esc(o.status)}${o.label ? " · " + esc(o.label) : ""}`) +
    (r.warning ? row(false, "Project check", esc(r.warning)) : "") +
    row(true, "Order details", Object.entries(det).filter(([k, x]) => x && x !== "none").map(([k, x]) => `${esc(k.replace(/([A-Z])/g, " $1").toLowerCase())}: <b>${esc(x)}</b>`).join(" · ")) +
    row(unmatched.length ? null : true, "Samples vs runs", `${S.length} LIMS samples, ${d.runs.length} runs`,
      unmatched.length ? "runs with no LIMS sample ID in their name: " + unmatched.map(esc).join(", ") : "every run name has a LIMS sample ID; a sample run more than once (e.g. the SPQC pool) has one LIMS row") +
    `<table class="grid" style="margin:10px 0"><tr><th>#</th>${cols.map(c => `<th>${c}</th>`).join("")}<th>Runs in the report</th></tr>
      ${S.map((s, i) => { const rr = runsOf(s.ID); return `<tr><td>${i + 1}</td>${cols.map(c => `<td>${esc(s[c])}</td>`).join("")}<td>${rr.length ? rr.map(x => esc(x.replace(/_SPD.*$/, ""))).join(", ") : '<span style="color:#c0392b">none</span>'}</td></tr>`; }).join("")}</table>`;
  const fname = r.export.split("/").pop(), folder = r.export.replace(/\/[^/]+$/, "");
  if (r.written) h += `<div class="okbox">✔ Saved <b>${esc(fname)}</b> in ${esc(folder)} (the PAMLIMS sample list, same layout as its "download sample list" file).</div>`;
  else if (r.export_existed) h += row(null, "Sample list file", `<b>${esc(fname)}</b> is already in the report folder`, "keep it, or replace it with what PAMLIMS has now");
  else h += row(null, "Sample list file", `not saved yet`, `will be saved as ${esc(fname)} next to the report, in ${esc(folder)}`);
  h += `<div class="acts">${r.written || r.export_existed ? "" : `<button class="btn primary" id="savex">Save the sample list next to the report</button>`}
    ${r.export_existed && !r.written ? `<button class="btn primary" id="keep">Keep the file in the folder</button><button class="btn" id="replace">Replace it with the PAMLIMS version</button>` : ""}
    ${r.written_or_kept ? `<button class="btn primary" id="next">Next: samples and groups ▶</button>` : ""}
    <button class="btn" id="relook">Look up again</button></div>`;
  el.innerHTML = h;
  const saveX = async force => { el.querySelector(".acts").innerHTML = `<div class="busy">Saving the sample list...</div>`;
    const w = await api("lims", { report: st.report, order: o.order_id, save: true, force });
    st.lims = w.error ? { ...st.lims, error: w.error } :
      { ...w, orders: st.lims.orders, hits: st.lims.hits, report: st.report, written_or_kept: !!(w.written || w.export_existed) };   // keep what the search found
    save(); nav(); showLims(); };
  $("#savex") && ($("#savex").onclick = () => saveX(false));
  $("#replace") && ($("#replace").onclick = () => saveX(true));
  $("#keep") && ($("#keep").onclick = () => { st.lims.written_or_kept = true; st.lims.kept = true; save(); nav(); showLims(); });
  $("#next") && ($("#next").onclick = () => go(3));
  $("#relook").onclick = () => { st.lims = null; step2(); };
}

/* ---------- Step 3: samples and groups (the DPDP Step 0 draft, engine/samplesheet.R; edited here, checked by the engine) ---------- */
const PAL = ["#257de0", "#f47230", "#00b894", "#9b59b6", "#e84393", "#c49a00", "#16a085", "#8e5b3a"];
const gcol = (g, order) => g === "SPQC" ? "#888" : !g ? "#c0392b" : PAL[Math.max(0, order.indexOf(g)) % PAL.length];
const groupsOf = rows => { const o = []; rows.forEach(r => { if (r.Group && r.Group !== "SPQC" && !o.includes(r.Group)) o.push(r.Group); }); return o; };

// ss_number + ss_sort + ss_spike (engine/samplesheet.R), so the table re-sorts as the analyst types
function renumber(sh) {
  const rows = sh.rows, byId = rows.slice().sort((a, b) => a.id_order - b.id_order), n = {};
  byId.forEach(r => {
    r.spqc = r.Group === "SPQC";
    if (!sh.follow) return;
    if (!r.Group) { r.Replicate = null; if (!sh.edited[r.Raw_Order]) r.Label = ""; return; }
    r.Replicate = n[r.Group] = (n[r.Group] || 0) + 1;
    if (!sh.edited[r.Raw_Order]) r.Label = r.Group + "_" + r.Replicate;
  });
  const real = byId.filter(r => r.Group && r.Group !== "SPQC").map(r => r.Group);
  // group order: the analyst's order, then new groups by first row (so a group typed lower down comes after)
  const byRow = rows.filter(r => r.Group && r.Group !== "SPQC").map(r => r.Group);
  sh.order = [...new Set([...sh.order.filter(g => real.includes(g)), ...byRow])];
}
// the rows as the analysis uses them: each group in one block (group order), ID order within a group, no group next, SPQC last
function sortRows(sh) {
  sh.rows.sort((a, b) => (a.Group === "SPQC") - (b.Group === "SPQC") || (!a.Group) - (!b.Group) ||
    sh.order.indexOf(a.Group) - sh.order.indexOf(b.Group) || a.id_order - b.id_order);
}
// ss_blocks_ok: every group in one block of rows, SPQC at the end
function blocksOk(rows) {
  const g = rows.map(r => r.Group), runs = g.filter((x, i) => i === 0 || x !== g[i - 1]);
  return new Set(runs).size === runs.length && (!g.includes("SPQC") || g.indexOf("SPQC") >= g.length - g.filter(x => x === "SPQC").length);
}
function respike(sh) {
  if (sh.spike === "none") { sh.rows.forEach(r => r["QC Spike Level"] = 0); return; }
  const smp = [...new Set(sh.rows.filter(r => r.Group !== "SPQC").sort((a, b) => a.id_order - b.id_order).map(r => r.sample))];
  sh.rows.forEach(r => r["QC Spike Level"] = r.Group === "SPQC" ? 1.5 : [1, 2][smp.indexOf(r.sample) % 2]);
}

async function step3() {
  const v = $("#view-step");
  v.innerHTML = `<div class="pane grow"><div class="pane-title">Step 3: samples and groups</div><div class="pane-body setup" id="s3"><div class="busy">Drafting the sample sheet from the PAMLIMS list and the run names...</div></div></div>`;
  if (!st.sheet || st.sheet.report !== st.report || st.sheet.limsFile !== st.lims.export) {
    const d = await api("draft", { report: st.report, lims: st.lims.export, spike: "standard" });
    if (d.error) { $("#s3").innerHTML = `<div class="errbox">${esc(d.error)}</div>`; return; }
    d.problems = [].concat(d.problems || []); d.notes = [].concat(d.notes || []); d.existing = [].concat(d.existing || []);
    st.sheet = { ...d, report: st.report, limsFile: st.lims.export, follow: true, spike: "standard", edited: {}, order: [], saved: null };
    renumber(st.sheet);
    // a sample sheet saved before (here or in Organize) is the analyst's: start from it, not from the PAMLIMS names
    const prev = [].concat(d.existing_paths || [])[0];
    if (prev) { st.sheet.saved = prev; st.sheet.savedMtime = 0; await syncFromFile(st.sheet, true); }
    save();
  } else if (st.sheet.saved && !st.sheet.dirty) await syncFromFile(st.sheet);
  draw3();
}
// the saved sheet changed on disk (e.g. groups renamed later in Organize): take its groups and labels
async function syncFromFile(sh, first = false) {
  const r = await api("readsheet", { path: sh.saved });
  if (r.missing) { sh.saved = null; sh.dirty = false; save(); return; }
  if (!r.rows || !(r.mtime > (sh.savedMtime || 0) + 1)) return;
  const fileRows = [].concat(r.rows);
  if (fileRows.length !== sh.rows.length || !fileRows.every(x => sh.rows.some(y => y.Raw_Order === +x.Raw_Order))) {   // not this report's sheet
    if (first) { sh.saved = null; sh.savedMtime = 0; } return; }
  sh.loadedFrom = first ? sh.saved.split("/").pop() : sh.loadedFrom;
  const byRO = Object.fromEntries([].concat(r.rows).map(x => [+x.Raw_Order, x]));
  const pos = Object.fromEntries([].concat(r.rows).map((x, i) => [+x.Raw_Order, i]));
  sh.rows.forEach(row => { const x = byRO[row.Raw_Order]; if (!x) return;
    row.Group = x.Group || ""; row.Label = x.Label || ""; row["QC Spike Level"] = x["QC Spike Level"] == null ? null : +x["QC Spike Level"]; });
  sh.rows.sort((a, b) => (pos[a.Raw_Order] ?? 999) - (pos[b.Raw_Order] ?? 999));
  sh.order = []; renumber(sh, true);
  sh.rows.forEach(row => { const x = byRO[row.Raw_Order]; if (x && x.Label !== row.Group + "_" + row.Replicate) { row.Label = x.Label; sh.edited[row.Raw_Order] = true; } });
  sh.savedMtime = r.mtime; sh.synced = true;
  if (st.build && st.build.res) st.build.sheetMtime = r.mtime;   // Organize already wrote these names into the built file
  save();
}

let checkTimer = null;
function changed(full = true, sort = false) {
  const sh = st.sheet; sh.dirty = true; sh.synced = false; renumber(sh); if (sort) sortRows(sh); save();
  // redraw after the event, so a click on a button that ended the edit (e.g. Save) still lands on it
  setTimeout(() => { if (full) draw3(); else { drawTable(); drawChecks(); } }, 0);
  clearTimeout(checkTimer); checkTimer = setTimeout(check3, 200);
}
// once the sheet has been saved, every change is written to the same file as soon as the sheet passes the checks
async function autosave() {
  const sh = st.sheet; if (!sh.saved || !sh.dirty || (sh.problems || []).length) return;
  sh.saving = true; drawChecks();
  const r = await api("sheet", { report: st.report, project: sh.lims.project, rows: sh.rows, path: sh.saved, force: true });
  sh.saving = false;
  if (r.ok) { sh.dirty = false; sh.savedMtime = r.mtime; sh.savedTime = new Date().toLocaleTimeString(); } else if (r.problems) sh.problems = [].concat(r.problems);
  else sh.saveError = r.error;
  save(); nav(); drawChecks();
}
async function check3() {
  const r = await api("check", { report: st.report, rows: st.sheet.rows });
  st.sheet.problems = r.error ? [r.error] : [].concat(r.problems || []); save(); drawChecks(); nav();
  autosave();
}

function draw3() {
  const sh = st.sheet, el = $("#s3"), L = sh.lims, cands = sh.candidates || {};
  const gs = groupsOf(sh.rows), nspqc = sh.rows.filter(r => r.Group === "SPQC").length;
  const fromTxt = sh.loadedFrom ? `your saved sample sheet <b>${esc(sh.loadedFrom)}</b>` : sh.group_from ? `the LIMS <b>${esc(sh.group_from)}</b> column (${esc(cands[sh.group_from]?.rule || "")})` : "nothing: the LIMS names and notes don't give groups";
  el.innerHTML = `<h2>Sample sheet for project ${esc(L.project)} <span class="badge">order ${esc(L.order_id)}</span></h2>
    <p class="ev">Drafted from ${esc(L.file)} and the report's run names, with the same rules as the DPDP sample sheet step. The groups come from the
    sample owner's names in PAMLIMS: check them (and rename them) before you save. One row per run. Rows stay put while you assign groups; Sort rows
    then puts each group in one block (SPQC last), the order the QuantView file uses.</p>
    ${row(!!sh.group_from || null, "Groups from", fromTxt, gs.map(g => `<span class="badge" style="border-color:${gcol(g, sh.order)}">${esc(g)} ×${sh.rows.filter(r => r.Group === g).length}</span>`).join(" ") + (nspqc ? ` + <span class="badge">SPQC ×${nspqc}</span>` : ""))}
    ${(sh.notes || []).map(n => row(null, "Note", esc(n))).join("")}
    <div style="display:flex;gap:14px;flex-wrap:wrap;margin:12px 0">
      <div class="card" style="min-width:330px"><h4>Groups (order = the order of the comparisons)</h4><div style="padding:6px 10px">
        ${sh.order.map((g, i) => `<div style="display:flex;align-items:center;gap:6px;margin:3px 0"><span class="swatch" style="background:${gcol(g, sh.order)};width:12px;height:12px;display:inline-block"></span>
          <input value="${esc(g)}" data-ren="${esc(g)}" size="14" title="Rename the group"> <span class="ev">${sh.rows.filter(r => r.Group === g).length} samples</span>
          <button class="btn" data-up="${i}" ${i ? "" : "disabled"} title="Move up">▲</button><button class="btn" data-dn="${i}" ${i < sh.order.length - 1 ? "" : "disabled"} title="Move down">▼</button></div>`).join("")}
        ${nspqc ? `<div style="margin:3px 0 0 18px" class="ev">SPQC (${nspqc} injections): quality control, always last, never in a comparison</div>` : ""}</div></div>
      <div class="card" style="min-width:420px"><h4>Tools</h4><div style="padding:6px 10px;line-height:2">
        Groups from <select id="gfrom">${Object.keys(cands).map(c => `<option value="${esc(c)}" ${c === sh.group_from ? "selected" : ""}>LIMS ${esc(c)} (${cands[c].n} groups)</option>`).join("")}<option value="" ${sh.group_from ? "" : "selected"}>none (type them)</option></select><br>
        Set group <input id="rg" size="10" placeholder="name"> for LIMS # <input id="r1" size="2"> to <input id="r2" size="2"> <button class="btn" id="rset">Set</button><br>
        QC spike levels <select id="spk"><option value="standard" ${sh.spike === "standard" ? "selected" : ""}>lab casein layout (1, 2, 1, 2 ... in ID order; SPQC 1.5)</option><option value="none" ${sh.spike === "none" ? "selected" : ""}>none (0 everywhere)</option></select><br>
        <label><input type="checkbox" id="follow" ${sh.follow ? "checked" : ""}> Replicate and Label follow the group (a label you type is kept)</label><br>
        <button class="btn ${blocksOk(sh.rows) ? "" : "primary"}" id="sortr">Sort rows</button> <span class="ev">groups together in the group order, ID order within a group, SPQC last</span></div></div>
    </div>
    <div id="s3table"></div><div id="s3checks"></div>`;
  el.querySelectorAll("[data-ren]").forEach(i => i.onchange = () => { const o = i.dataset.ren, n = i.value.trim(); if (!n || n === o) return;
    // labels that follow the old name (<old>_<n>) follow the rename; other typed labels are kept
    sh.rows.forEach(r => { if (r.Group !== o) return; r.Group = n; const mm = (r.Label || "").match(/_(\d+)$/);
      if (mm && r.Label === o + "_" + mm[1]) { delete sh.edited[r.Raw_Order]; r.Label = n + "_" + mm[1]; } });
    sh.order = sh.order.map(g => g === o ? n : g); changed(); });
  el.querySelectorAll("[data-up],[data-dn]").forEach(b => b.onclick = () => { const i = +(b.dataset.up ?? b.dataset.dn), j = b.dataset.up != null ? i - 1 : i + 1;
    [sh.order[i], sh.order[j]] = [sh.order[j], sh.order[i]]; changed(true, blocksOk(sh.rows)); });
  $("#gfrom").onchange = () => { const c = $("#gfrom").value; sh.group_from = c;
    sh.rows.forEach(r => { if (r.Group === "SPQC") return; r.Group = c ? (cands[c].group[r.sample] || "") : ""; }); sh.order = []; changed(); };
  $("#sortr").onclick = () => changed(true, true);
  $("#rset").onclick = () => { const g = $("#rg").value.trim(), a = +$("#r1").value, b = +($("#r2").value || a); if (!g || !a) return;
    sh.rows.forEach(r => { if (r.lims_pos >= a && r.lims_pos <= b) r.Group = g; }); changed(); };
  $("#spk").onchange = () => { sh.spike = $("#spk").value; respike(sh); changed(); };
  $("#follow").onchange = () => { sh.follow = $("#follow").checked; changed(); };
  drawTable(); drawChecks();
  if (!sh.problems) check3();
}

function drawTable() {
  const sh = st.sheet, ok = blocksOk(sh.rows);
  const sb = $("#sortr"); if (sb) sb.classList.toggle("primary", !ok);
  $("#s3table").innerHTML = (ok ? "" : `<div class="yellowbox small" style="margin:6px 0">▲ The groups are not together yet (rows stay where they are while you assign groups).
    When the groups are right, press <button class="btn primary" id="sortr2">Sort rows</button> to put each group in one block, SPQC last. The QuantView file uses this row order.</div>`) + `<table class="grid" style="margin:6px 0"><tr><th>Row</th><th title="The sample's place in the PAMLIMS list (ID order)">LIMS #</th><th title="Raw_Order: the run's column in the report (how QuantView finds its data)">Report column</th><th>Run</th>
    <th>LIMS name</th><th>LIMS notes</th><th>ID</th><th>Group</th><th>Replicate</th><th>Label</th><th>QC Spike Level</th><th>Set</th></tr>
    ${sh.rows.map((r, i) => `<tr><td>${i + 1}</td><td>${r.lims_pos ?? ""}</td><td>${r.Raw_Order}</td><td class="ev">${esc(r.run)}</td><td>${esc(r.lims_name)}</td><td>${esc(r.lims_notes)}</td>
      <td>${esc(r.ID)}</td><td><span class="swatch" style="background:${gcol(r.Group, sh.order)};width:9px;height:9px;display:inline-block"></span> <input list="glist" value="${esc(r.Group)}" data-g="${r.Raw_Order}" size="11"></td>
      <td>${r.Replicate ?? ""}</td><td><input value="${esc(r.Label)}" data-l="${r.Raw_Order}" size="12" ${sh.edited[r.Raw_Order] ? 'style="font-weight:bold" title="typed by hand"' : ""}></td>
      <td><input value="${r["QC Spike Level"] ?? ""}" data-s="${r.Raw_Order}" size="4"></td><td>${r.Set}</td></tr>`).join("")}</table>
    <datalist id="glist">${[...sh.order, "SPQC"].map(g => `<option value="${esc(g)}">`).join("")}</datalist>`;
  const byRO = k => sh.rows.find(r => r.Raw_Order === +k);
  $("#sortr2") && ($("#sortr2").onclick = () => changed(true, true));
  document.querySelectorAll("[data-g]").forEach(i => i.onchange = () => { byRO(i.dataset.g).Group = i.value.trim(); changed(); });
  document.querySelectorAll("[data-l]").forEach(i => i.onchange = () => { const r = byRO(i.dataset.l); r.Label = i.value.trim(); sh.edited[r.Raw_Order] = true; changed(false); });
  document.querySelectorAll("[data-s]").forEach(i => i.onchange = () => { byRO(i.dataset.s)["QC Spike Level"] = i.value.trim() === "" ? null : +i.value; changed(false); });
}

function drawChecks() {
  const sh = st.sheet, p = sh.problems, el = $("#s3checks"); if (!el) return;
  const folder = st.report.replace(/\/[^/]+$/, "");
  let h = p == null ? `<div class="busy">Checking...</div>` : p.length ? row(false, "Checks", `${p.length} problem${p.length > 1 ? "s" : ""} to fix before saving`, p.map(esc).join("<br>"))
    : row(true, "Checks", "the sheet passes QuantView's (and DPDP Load's) checks", "every run has a group, no one-sample group, unique IDs and labels, every ID matches its run, groups together, SPQC last");
  const fn = sh.saved ? esc(sh.saved.split("/").pop()) : "";
  if (sh.saved && sh.saving) h += `<div class="busy">Saving your changes into ${fn}...</div>`;
  else if (sh.saved && sh.dirty) h += row(false, "Not saved yet", `your last changes are not in ${fn} yet`, (p || []).length ? "fix the problems above; the sheet is saved as soon as it passes the checks" : (sh.saveError ? esc(sh.saveError) : "checking..."));
  else if (sh.saved) h += `<div class="okbox">✔ All changes saved in <b>${fn}</b> in ${esc(folder)}${sh.savedTime ? ` (last save ${esc(sh.savedTime)})` : ""}${sh.synced ? (sh.loadedFrom ? "; groups and labels as you saved them (not the PAMLIMS names; <i>Start again from the PAMLIMS list</i> drafts them again)" : "; groups and labels updated from the file (changed in Organize)") : ""}. Changes you make here are saved into it as you go.</div>`;
  else if (sh.existing && sh.existing.length) h += row(null, "Sample sheets in the folder", sh.existing.map(esc).join(", "), "saving writes " + esc(sh.sheet) + (sh.existing.includes(sh.sheet) ? " (replaces the one with that name)" : "; the others are kept"));
  h += `<div class="acts">${sh.saved ? `<button class="btn primary" id="next" ${sh.dirty ? "disabled" : ""}>Next: build the QuantView file ▶</button>` :
    `<button class="btn primary" id="ssave" ${p && !p.length ? "" : "disabled"}>Save the sample sheet next to the report</button><span class="ev">as ${esc(sh.sheet)}</span>`}
    <button class="btn" id="redraft">Start again from the PAMLIMS list</button></div>`;
  el.innerHTML = h;
  $("#ssave") && ($("#ssave").onclick = async () => {
    let r = await api("sheet", { report: st.report, project: sh.lims.project, rows: sh.rows });
    if (r.exists && confirm(`${r.exists} is already in the folder. Replace it?`)) r = await api("sheet", { report: st.report, project: sh.lims.project, rows: sh.rows, force: true });
    if (r.problems) { sh.problems = [].concat(r.problems); } else if (r.ok) { sh.saved = r.file; sh.dirty = false; sh.savedMtime = r.mtime; sh.savedTime = new Date().toLocaleTimeString(); }
    save(); nav(); drawChecks(); });
  $("#next") && ($("#next").onclick = async () => {   // finish the last edit's check and save first
    if (st.sheet.dirty) { clearTimeout(checkTimer); await check3(); if (st.sheet.dirty) await autosave(); }
    if (st.sheet.dirty) { drawChecks(); return; }
    go(4); });
  $("#redraft").onclick = async () => {
    if (sh.saved && !confirm(`Draft the groups again from the PAMLIMS names? Your groups and labels in ${sh.saved.split("/").pop()} are replaced (it is saved as you go).`)) return;
    const d = await api("draft", { report: st.report, lims: st.lims.export, spike: "standard" });
    if (d.error) return;
    d.problems = [].concat(d.problems || []); d.notes = [].concat(d.notes || []); d.existing = [].concat(d.existing || []);
    const keepFile = sh.saved;   // the file stays the same; the PAMLIMS draft goes into it once saved
    st.sheet = { ...d, report: st.report, limsFile: st.lims.export, follow: true, spike: "standard", edited: {}, order: [], saved: keepFile, dirty: !!keepFile };
    renumber(st.sheet); save(); draw3(); };
}

/* ---------- Step 4: build the QuantView file and open it ---------- */
function step4() {
  const sh = st.sheet, folder = st.report.replace(/\/[^/]+$/, ""), proj = st.det.project;
  st.build = st.build && st.build.sheet === sh.saved ? st.build : { sheet: sh.saved, name: proj, dir: folder + "/QuantView", res: null };
  if (st.build.res && st.build.res.ok && (sh.savedMtime || 0) > (st.build.sheetMtime || 0) + 1) st.build.stale = true;
  const b = st.build, gs = groupsOf(sh.rows), nspqc = sh.rows.filter(r => r.Group === "SPQC").length;
  $("#view-step").innerHTML = `<div class="pane grow"><div class="pane-title">Step 4: build and open</div><div class="pane-body setup">
    <h2>Build the QuantView file for project ${esc(proj)}</h2>
    <p class="ev">QuantView reads the report, takes the samples in the sheet's row order (each row finds its run by its report column) and packs
    everything into one .html file. The file opens in any browser, also without the engine; with the engine, processing runs in R.</p>
    ${row(true, "Search report", esc(st.report.split("/").pop()), `${st.det.runs.length} runs · ${esc(st.det.format)}`)}
    ${row(true, "PAMLIMS sample list", esc(st.lims.export.split("/").pop()), `order ${esc(st.lims.order.order_id)} · ${esc(st.lims.order.customer)} · PI ${esc(st.lims.order.pi)}`)}
    ${row(true, "Sample sheet", esc(sh.saved.split("/").pop()), gs.map(g => `<span class="badge">${esc(g)} ×${sh.rows.filter(r => r.Group === g).length}</span>`).join(" ") + (nspqc ? ` + <span class="badge">SPQC ×${nspqc}</span>` : ""))}
    <div class="card" style="max-width:900px;margin:12px 0"><h4>The QuantView file</h4><div style="padding:8px 10px;line-height:2.1">
      Experiment name <input id="bname" value="${esc(b.name)}" size="20"><br>
      Folder <input id="bdir" value="${esc(b.dir)}" size="80" spellcheck="false"><br>
      <span class="ev">File: <b id="bfile"></b> (with setup.json, which records the report and sheet it was built from)</span></div></div>
    <div id="bres"></div></div></div>`;
  const upd = () => { b.name = $("#bname").value.trim(); b.dir = $("#bdir").value.trim().replace(/\/+$/, ""); save();
    $("#bfile").textContent = `${b.dir}/${b.name}.quantview.html`; };
  $("#bname").oninput = $("#bdir").oninput = upd; upd();
  drawBuild();
}
function drawBuild() {
  const b = st.build, el = $("#bres"), r = b.res;
  let h = "";
  if (r && r.error) h += `<div class="errbox">${esc(r.error)}</div>`;
  if (r && r.ok && b.stale) h += row(null, "Sample sheet changed", "the sample sheet was changed after this file was built", "Build again to put the new groups and labels into the file");
  if (r && r.ok) {
    const bad = r.samples.filter(x => !x.id_ok);
    h += `<div class="okbox">✔ Built <b>${esc(r.html.split("/").pop())}</b> in ${esc(r.dir)} · ${(r.size / 1e6).toFixed(1)} MB · ${r.seconds} s${r.replaced ? " (replaced the earlier file)" : ""}</div>
      ${row(true, "Contents", `${r.proteins.toLocaleString()} protein groups · ${r.peptides.toLocaleString()} peptides · ${r.precursors.toLocaleString()} precursors`, esc(r.format) + " · " + esc(r.level) + " level")}
      ${row(bad.length ? false : true, "Samples in the file", `${r.samples.length} samples, in the sheet's order`, bad.length ? "ID not in its run name: " + bad.map(x => esc(x.label)).join(", ") : "every sample's ID is in its run's name, so each sample has its own run's data")}
      <table class="grid" style="margin:8px 0;max-width:1100px"><tr><th>#</th><th>Label</th><th>Group</th><th>ID</th><th>Report column</th><th>Run</th><th>QC spike</th><th>ID ✔</th></tr>
      ${r.samples.map((x, i) => `<tr><td>${i + 1}</td><td>${esc(x.label)}</td><td>${esc(x.group)}</td><td>${esc(x.id)}</td><td>${x.col + 1}</td><td class="ev">${esc(x.run)}</td><td>${x.spike ?? ""}</td><td>${x.id_ok ? "✔" : "✖"}</td></tr>`).join("")}</table>`;
  }
  h += `<div class="acts">${r && r.ok ? `<button class="btn primary" id="bopen">Open in QuantView ▶</button><button class="btn" id="bbuild">Build again</button>`
    : `<button class="btn primary" id="bbuild">Build the QuantView file</button>`}</div>`;
  el.innerHTML = h;
  $("#bbuild").onclick = () => build(false);
  $("#bopen") && ($("#bopen").onclick = async () => {
    const o = await api("open", { html: r.html });
    if (o.error) { el.insertAdjacentHTML("afterbegin", `<div class="errbox">${esc(o.error)}</div>`); return; }
    location.replace("/?opened=" + Date.now() + "#view=load");   // a new URL, so the browser loads the file the engine now serves
  });
}
async function build(force) {
  const b = st.build;
  if (!b.name || /[\/\\]/.test(b.name) || !b.dir) { alert("Give the experiment a name (no slashes) and a folder."); return; }
  $("#bres").innerHTML = `<div class="busy">Building: reading ${esc(st.report.split("/").pop())} and packing the file (about 5 s per 200 MB of report)...</div>`;
  let r = await api("make", { report: st.report, samples: st.sheet.saved, dir: b.dir, name: b.name, force });
  if (r.exists) {
    if (!confirm(`${r.exists} is already there. Replace it? (Results saved in it are removed: the sheet may have changed.)`)) { drawBuild(); return; }
    return build(true);
  }
  b.res = r; b.sheetMtime = st.sheet.savedMtime; b.stale = false; save(); nav(); drawBuild();
}

/* ---------- chrome ---------- */
document.querySelectorAll(".menu").forEach(m => m.onclick = e => { document.querySelectorAll(".menu").forEach(x => x !== m && x.classList.remove("open")); m.classList.toggle("open"); e.stopPropagation(); });
document.addEventListener("click", () => document.querySelectorAll(".menu").forEach(x => x.classList.remove("open")));
document.querySelectorAll("[data-act]").forEach(b => b.addEventListener("click", () => {
  if (b.dataset.act === "restart") { localStorage.removeItem("qnStart"); location.reload(); }
  if (b.dataset.act === "help") { $("#modal-title").textContent = "New Experiment"; $("#modal-body").innerHTML = `<dl>
    <dt>1. Search report</dt><dd>Choose the Spectronaut precursor report. QuantView checks its format and reads the project number from the run names.</dd>
    <dt>2. Sample list (PAMLIMS)</dt><dd>QuantView logs in to PAMLIMS with your saved login, finds the order of this project and shows its samples. Save puts the
    sample list (order_&lt;n&gt;_sample_details.xlsx) next to the report. The order number is not the project number.</dd>
    <dt>3. Samples &amp; groups</dt><dd>A sample sheet drafted from the PAMLIMS names and the run names (DPDP Step 0 rules): one row per
    run, groups from the LIMS names, the SPQC injections last, replicates, labels and the casein spike levels. Rename groups, set a group for a range
    of LIMS #, change the group order; the checks run as you type. Save writes &lt;project&gt;_SampleList_&lt;date&gt;.xlsx next to the report.</dd><dt>4. Build &amp; open</dt><dd>Reads the report with the sheet's samples (in the sheet's row order) and writes one &lt;name&gt;.quantview.html
    (default: a QuantView folder next to the report). Open in QuantView then shows it here, with the R engine; File &gt; New Experiment comes back to this page.</dd></dl>`; $("#modal").classList.remove("hidden"); }
}));
$("#modal-close").onclick = () => $("#modal").classList.add("hidden");
api("ping").then(p => { $("#statusbar").textContent = `QuantView · New Experiment · R engine ${p.r || "?"} on this computer (127.0.0.1) · start folder ${p.start || ""}`;
  if (!st.dir) st.dir = p.start || ""; render(); }).catch(() => { $("#statusbar").textContent = "the QuantView engine is not running: start it with python3 -m quantview start"; });
