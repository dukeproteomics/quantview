/* QuantView SVG / canvas charts. Every mark that has a tooltip carries data-tip="html"; the viewer shows it on hover. */
const QC_ = (() => {
  const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const f = (x, d = 2) => x == null || x !== x ? "" : Number(x).toLocaleString(undefined, { minimumFractionDigits: d, maximumFractionDigits: d });
  function niceTicks(lo, hi, n = 6) {
    const span = hi - lo || 1, step0 = span / n, mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const step = [1, 2, 2.5, 5, 10].map(s => s * mag).find(s => span / s <= n) || 10 * mag;
    const out = []; for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + 1e-9; v += step) out.push(+v.toFixed(10)); return out;
  }
  function pad(lo, hi, p = .04) { if (!(hi > lo)) { lo -= 1; hi += 1; } const d = (hi - lo) * p; return [lo - d, hi + d]; }
  /* frame: numeric x and y axes with grid; returns X(), Y() and the svg text */
  function frame(W, H, m, x0, x1, y0, y1, xl, yl, o = {}) {
    const X = v => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
    const yt = niceTicks(y0, y1, Math.max(3, Math.floor((H - m.t - m.b) / 45)));
    let g = `<g class="grid">` + yt.map(t => `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(t)}" y2="${Y(t)}"/>`).join("") + `</g><g class="axis">`;
    g += `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}"/><line x1="${m.l}" x2="${m.l}" y1="${m.t}" y2="${H - m.b}"/>`;
    const xt = niceTicks(x0, x1, Math.max(3, Math.floor((W - m.l - m.r) / 70))), xf = o.xfmt || tickFmt(xt), yf = o.yfmt || tickFmt(yt);
    if (!o.noX) xt.forEach(t => g += `<line x1="${X(t)}" x2="${X(t)}" y1="${H - m.b}" y2="${H - m.b + 4}"/><text x="${X(t)}" y="${H - m.b + 15}" text-anchor="middle">${xf(t)}</text>`);
    yt.forEach(t => g += `<text x="${m.l - 5}" y="${Y(t) + 4}" text-anchor="end">${yf(t)}</text>`);
    g += `<text x="${(m.l + W - m.r) / 2}" y="${H - 3}" text-anchor="middle" class="axt">${xl}</text>`;
    g += `<text transform="translate(12 ${(m.t + H - m.b) / 2}) rotate(-90)" text-anchor="middle" class="axt">${yl}</text></g>`;
    return { X, Y, g };
  }
  const tickFmt = ticks => { const st = ticks.length > 1 ? Math.abs(ticks[1] - ticks[0]) : 1; let d = 0; while (d < 4 && Math.abs(st * 10 ** d - Math.round(st * 10 ** d)) > 1e-6) d++;
    return t => f(t, d); };
  const svg = (W, H, body, cls = "plot") => `<svg class="${cls}" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">${body}</svg>`;
  /* category x axis (one slot per sample) under a numeric y */
  function catFrame(W, H, m, labels, y0, y1, yl, o = {}) {
    const n = labels.length, bw = (W - m.l - m.r) / n, Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
    const yt = niceTicks(y0, y1, Math.max(3, Math.floor((H - m.t - m.b) / 45)));
    let g = `<g class="grid">` + yt.map(t => `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(t)}" y2="${Y(t)}"/>`).join("") + `</g><g class="axis">`;
    g += `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}"/><line x1="${m.l}" x2="${m.l}" y1="${m.t}" y2="${H - m.b}"/>`;
    const yf = o.yfmt || tickFmt(yt);
    yt.forEach(t => g += `<text x="${m.l - 5}" y="${Y(t) + 4}" text-anchor="end">${yf(t)}</text>`);
    labels.forEach((l, i) => { const x = m.l + (i + .5) * bw; g += `<text transform="translate(${x} ${H - m.b + 8}) rotate(-40)" text-anchor="end" style="fill:${o.colors?.[i] || "#191919"}" class="${o.bold ? "lab" : ""}">${esc(l)}</text>`; });
    g += `<text transform="translate(12 ${(m.t + H - m.b) / 2}) rotate(-90)" text-anchor="middle" class="axt">${yl}</text></g>`;
    return { Xc: i => m.l + (i + .5) * bw, bw, Y, g };
  }
  /* zoomable category axis (one bar or box per sample): the layout goes into data-* for the drag (viewer: xRangeZoom) */
  const zwrap = (html, o, W, m, n) => !o.zk ? html : `<div class="czoom" style="position:relative;cursor:crosshair" title="Drag across to zoom in; double-click to zoom out" data-zk="${o.zk}" data-total="${o.ztotal}" data-w="${W}" data-ml="${m.l}" data-mb="${m.b}" data-bw="${(W - m.l - m.r) / Math.max(1, n)}" data-off="${o.zr ? o.zr[0] : 0}" data-n="${n}">${html}</div>` +
    (o.zr ? `<div class="plotnote"><b>Zoomed</b>: samples ${o.zr[0] + 1}–${o.zr[1] + 1} of ${o.ztotal} (all per-sample plots) <button class="btn" data-szreset style="padding:0 6px">Reset zoom</button></div>` : "");
  /* zoomable numeric x axis (lines, histograms): o.zk = key, o.xz = [x0, x1] when zoomed */
  const nwrap = (html, o, W, m, x0, x1) => !o.zk ? html : `<div class="nzoom" style="position:relative;cursor:crosshair" title="Drag across to zoom in; double-click to zoom out" data-zk="${o.zk}" data-w="${W}" data-ml="${m.l}" data-mr="${m.r}" data-mb="${m.b}" data-x0="${x0}" data-x1="${x1}">${html}</div>` +
    (o.xz ? `<div class="plotnote"><b>Zoomed</b>: ${f(x0, 2)} to ${f(x1, 2)} <button class="btn" data-xzreset="${o.zk}" style="padding:0 6px">Reset zoom</button></div>` : "");
  const clip = (W, H, m) => { const id = "lclip" + (++clip.n); return [`<defs><clipPath id="${id}"><rect x="${m.l}" y="${m.t}" width="${W - m.l - m.r}" height="${H - m.t - m.b}"/></clipPath></defs><g clip-path="url(#${id})">`, `</g>`]; };
  clip.n = 0;
  /* box plots, one per series: {label, color, stats (QS.boxStats), tip} */
  function boxes(W, H, series, yl, o = {}) {
    if (o.zr) series = series.slice(o.zr[0], o.zr[1] + 1);
    const st = series.map(s => s.stats).filter(Boolean);
    const [y0, y1] = o.range || pad(Math.min(...st.map(s => s.lo)), Math.max(...st.map(s => s.hi)));
    const m = { l: 52, r: 10, t: 10, b: o.mb || 70 };
    const { Xc, bw, Y, g } = catFrame(W, H, m, series.map(s => s.label), y0, y1, yl, { colors: series.map(s => s.color), bold: true });
    let b = g; const w = Math.min(36, bw * .6);
    series.forEach((s, i) => {
      const t = s.stats; if (!t) return; const x = Xc(i);
      b += `<g data-tip="${esc(s.tip || "")}"><rect x="${x - bw / 2}" y="${m.t}" width="${bw}" height="${H - m.t - m.b}" fill="transparent"/>`;
      b += `<line x1="${x}" x2="${x}" y1="${Y(t.hi)}" y2="${Y(t.q3)}" stroke="#555"/><line x1="${x}" x2="${x}" y1="${Y(t.q1)}" y2="${Y(t.lo)}" stroke="#555"/>`;
      b += `<line x1="${x - w / 4}" x2="${x + w / 4}" y1="${Y(t.hi)}" y2="${Y(t.hi)}" stroke="#555"/><line x1="${x - w / 4}" x2="${x + w / 4}" y1="${Y(t.lo)}" y2="${Y(t.lo)}" stroke="#555"/>`;
      b += `<rect x="${x - w / 2}" y="${Y(t.q3)}" width="${w}" height="${Math.max(1, Y(t.q1) - Y(t.q3))}" fill="${s.color}" fill-opacity=".55" stroke="${s.color}"/>`;
      b += `<line x1="${x - w / 2}" x2="${x + w / 2}" y1="${Y(t.q2)}" y2="${Y(t.q2)}" stroke="#222" stroke-width="2"/></g>`;
    });
    if (o.hline != null) b += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(o.hline)}" y2="${Y(o.hline)}" stroke="#c00" stroke-dasharray="4 3"/>`;
    return zwrap(svg(W, H, b), o, W, m, series.length);
  }
  /* bars: series of {label, color, segs:[{v, color, name}], tip}; stacked */
  function bars(W, H, series, yl, o = {}) {
    if (o.zr) series = series.slice(o.zr[0], o.zr[1] + 1);
    const tot = series.map(s => s.segs.reduce((a, x) => a + x.v, 0));
    const y1 = o.max || Math.max(...tot) * 1.08 || 1, m = { l: o.ml || 60, r: 10, t: 10, b: o.mb || 70 };
    const { Xc, bw, Y, g } = catFrame(W, H, m, series.map(s => s.label), 0, y1, yl, { colors: series.map(s => s.color), bold: true, yfmt: o.yfmt });
    let b = g; const w = Math.min(44, bw * .7);
    series.forEach((s, i) => {
      let acc = 0; const x = Xc(i);
      b += `<g data-tip="${esc(s.tip || "")}"><rect x="${x - bw / 2}" y="${m.t}" width="${bw}" height="${H - m.t - m.b}" fill="transparent"/>`;
      s.segs.forEach(sg => { b += `<rect x="${x - w / 2}" y="${Y(acc + sg.v)}" width="${w}" height="${Math.max(0, Y(acc) - Y(acc + sg.v))}" fill="${sg.color || s.color}"/>`; acc += sg.v; });
      if (o.label) b += `<text x="${x}" y="${Y(acc) - 3}" text-anchor="middle" class="small">${o.label(s, acc)}</text>`;
      b += `</g>`;
    });
    if (o.hline != null) b += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(o.hline)}" y2="${Y(o.hline)}" stroke="#c00" stroke-dasharray="4 3"/>`;
    return zwrap(svg(W, H, b), o, W, m, series.length);
  }
  /* lines: [{name, color, pts:[[x,y]], dash, width, band:[[x,lo,hi]]}] */
  function lines(W, H, ls, xl, yl, o = {}) {
    const inX = x => !o.xz || (x >= o.xz[0] && x <= o.xz[1]);
    const xs = ls.flatMap(l => l.pts.map(p => p[0])), ys = ls.flatMap(l => l.pts.filter(p => inX(p[0])).map(p => p[1]).concat((l.band || []).filter(p => inX(p[0])).flatMap(b => [b[1], b[2]])));
    const [x0, x1] = o.xz || o.xr || pad(Math.min(...xs), Math.max(...xs), .01), [y0, y1] = o.yr || (ys.length ? pad(Math.min(...ys), Math.max(...ys)) : [0, 1]);
    const m = { l: 56, r: 12, t: 10, b: 38 }, { X, Y, g } = frame(W, H, m, x0, x1, y0, y1, xl, yl, o), [c0, c1] = clip(W, H, m);
    let b = g + c0;
    ls.forEach(l => {
      if (l.band?.length) b += `<path d="M${l.band.map(p => `${X(p[0])},${Y(p[2])}`).join("L")}L${l.band.slice().reverse().map(p => `${X(p[0])},${Y(p[1])}`).join("L")}Z" fill="${l.color}" fill-opacity=".14"/>`;
      if (l.pts.length) b += `<path d="M${l.pts.map(p => `${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join("L")}" fill="none" stroke="${l.color}" stroke-width="${l.width || 1.8}" ${l.dash ? `stroke-dasharray="${l.dash}"` : ""} data-tip="${esc(l.tip || l.name)}"/>`;
      if (l.dots) l.pts.forEach(p => b += `<circle cx="${X(p[0])}" cy="${Y(p[1])}" r="3" fill="${l.color}" data-tip="${esc(l.name + ": " + f(p[0], 0) + " → " + f(p[1], 0))}"/>`);
    });
    if (o.vline != null) b += `<line x1="${X(o.vline)}" x2="${X(o.vline)}" y1="${m.t}" y2="${H - m.b}" stroke="#c00" stroke-dasharray="4 3"/>`;
    return nwrap(svg(W, H, b + c1), o, W, m, x0, x1);
  }
  /* matrix heatmap (n x n) with values; cells carry data-act for clicks */
  function heat(W, labels, colors, val, colour, o = {}) {
    const n = labels.length, m = { l: 90, t: 90 }, c = Math.min(o.maxCell || 46, (W - m.l - 10) / n), H = m.t + n * c + 10;
    let b = "";
    labels.forEach((l, i) => {
      b += `<text x="${m.l - 5}" y="${m.t + (i + .6) * c}" text-anchor="end" class="lab" style="fill:${colors[i]}">${esc(l)}</text>`;
      b += `<text transform="translate(${m.l + (i + .6) * c} ${m.t - 5}) rotate(-50)" class="lab" style="fill:${colors[i]}">${esc(l)}</text>`;
      for (let j = 0; j < n; j++) {
        const v = val(i, j);
        b += `<g data-tip="${esc(o.tip ? o.tip(i, j, v) : "")}" ${o.act ? `data-act="${o.act(i, j)}"` : ""} style="cursor:pointer"><rect x="${m.l + j * c}" y="${m.t + i * c}" width="${c - 1}" height="${c - 1}" fill="${colour(v)}"/>`;
        if (c > 28) b += `<text x="${m.l + (j + .5) * c}" y="${m.t + (i + .5) * c + 4}" text-anchor="middle" class="small" style="fill:${o.textColor ? o.textColor(v) : "#000"}">${o.fmt ? o.fmt(v) : f(v, 2)}</text>`;
        b += `</g>`;
      }
    });
    return svg(m.l + n * c + 10, H, b);
  }
  /* sequential colour (white -> blue) for 0..1 */
  function seq(t) {
    t = Math.max(0, Math.min(1, t));
    const a = [247, 251, 255], z = [8, 69, 148], r = a.map((v, i) => Math.round(v + (z[i] - v) * t));
    return `rgb(${r})`;
  }
  /* scatter on canvas (big point clouds) with SVG axes; pts: Float32Array x, y; colors per point index fn */
  function scatter(box, W, H, xs, ys, o = {}) {
    let x0, x1, y0, y1;
    if (o.xr) [x0, x1] = o.xr; else { const v = QS.finite(xs); [x0, x1] = pad(QS.quantile(QS.sortNum(v), .001), QS.quantile(QS.sortNum(v), .999)); }
    if (o.yr) [y0, y1] = o.yr; else { const v = QS.finite(ys); [y0, y1] = pad(QS.quantile(QS.sortNum(v), .001), QS.quantile(QS.sortNum(v), .999)); }
    const m = { l: 56, r: 12, t: 10, b: 38 }, fr = frame(W, H, m, x0, x1, y0, y1, o.xl || "", o.yl || "", o);
    const cid = "sclip" + (++scatter.n);   // lines stay inside the plot area (box zoom)
    let over = fr.g + `<defs><clipPath id="${cid}"><rect x="${m.l}" y="${m.t}" width="${W - m.l - m.r}" height="${H - m.t - m.b}"/></clipPath></defs><g clip-path="url(#${cid})">`;
    (o.lines || []).forEach(l => { if (l.pts.length) over += `<path d="M${l.pts.map(p => `${fr.X(p[0]).toFixed(1)},${fr.Y(p[1]).toFixed(1)}`).join("L")}" fill="none" stroke="${l.color}" stroke-width="${l.width || 2}" ${l.dash ? `stroke-dasharray="${l.dash}"` : ""}/>`; });
    if (o.diag) over += `<line x1="${fr.X(Math.max(x0, y0))}" y1="${fr.Y(Math.max(x0, y0))}" x2="${fr.X(Math.min(x1, y1))}" y2="${fr.Y(Math.min(x1, y1))}" stroke="#c00" stroke-dasharray="4 3"/>`;
    over += `</g>`;
    (o.marks || []).forEach(p => over += `<circle cx="${fr.X(p.x)}" cy="${fr.Y(p.y)}" r="${p.r || 5}" fill="${p.color}" stroke="#000" data-tip="${esc(p.tip || "")}" ${p.act ? `data-act="${p.act}"` : ""} style="cursor:pointer"/>` + (p.label ? `<text x="${fr.X(p.x) + 7}" y="${fr.Y(p.y) + 4}" class="lab">${esc(p.label)}</text>` : ""));
    box.innerHTML = `<div class="scat" style="width:${W}px;height:${H}px"><canvas width="${W * 2}" height="${H * 2}" style="width:${W}px;height:${H}px"></canvas>${svg(W, H, over)}</div>`;
    const cv = box.querySelector("canvas"), ctx = cv.getContext("2d"); ctx.scale(2, 2);
    ctx.save(); ctx.beginPath(); ctx.rect(m.l, m.t, W - m.l - m.r, H - m.t - m.b); ctx.clip();
    const r = o.r || 1.4, n = xs.length;
    ctx.globalAlpha = o.alpha ?? Math.max(.08, Math.min(.8, 3000 / n));
    for (let i = 0; i < n; i++) {
      const x = xs[i], y = ys[i]; if (x !== x || y !== y) continue;
      ctx.fillStyle = o.color ? o.color(i) : "#257de0";
      ctx.fillRect(fr.X(x) - r, fr.Y(y) - r, 2 * r, 2 * r);
    }
    ctx.restore();
    return fr;
  }
  scatter.n = 0;
  /* histogram from pre-binned counts: series [{name, color, h:[counts]}] stacked; bins start at lo, width bw */
  function hist(W, H, lo, bw, series, xl, yl, o = {}) {
    const nb = series[0].h.length, tot = Array.from({ length: nb }, (_, b) => series.reduce((a, s) => a + s.h[b], 0));
    const [x0, x1] = o.xz || [lo, lo + nb * bw], inB = b => lo + (b + 1) * bw >= x0 && lo + b * bw <= x1;
    const m = { l: 60, r: 12, t: 10, b: 38 }, fr = frame(W, H, m, x0, x1, 0, Math.max(...tot.filter((_, b) => inB(b))) * 1.05 || 1, xl, yl, { yfmt: t => t >= 1e3 ? t / 1e3 + "k" : t }), [c0, c1] = clip(W, H, m);
    let g = fr.g + c0;
    for (let b = 0; b < nb; b++) { let acc = 0; const x0 = fr.X(lo + b * bw), x1 = fr.X(lo + (b + 1) * bw);
      g += `<g data-tip="${esc(`${f(lo + b * bw, 1)}–${f(lo + (b + 1) * bw, 1)}: ` + series.map(s => `${s.name} ${s.h[b].toLocaleString()}`).join(", "))}">`;
      series.forEach(s => { if (s.h[b]) g += `<rect x="${x0}" y="${fr.Y(acc + s.h[b])}" width="${Math.max(.5, x1 - x0 - .5)}" height="${fr.Y(acc) - fr.Y(acc + s.h[b])}" fill="${s.color}"/>`; acc += s.h[b]; });
      g += `</g>`; }
    return nwrap(svg(W, H, g + c1), o, W, m, x0, x1);
  }
  return { hist, esc, f, niceTicks, pad, frame, svg, catFrame, boxes, bars, lines, heat, seq, scatter };
})();
