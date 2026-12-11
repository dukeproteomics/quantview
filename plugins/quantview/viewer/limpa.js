/* limpa's dpcDE test in the browser (user, 2026-12-11: customers must run limpa on their own comparisons, without the R engine).
   dpcDE(y, design) = limma voomaLmFitWithImputation(y, imputed = n.observations == 0, design, predictor = log(standard.error + 1e-6)), then
   eBayes. Ported line by line from limpa 1.4.2 / limma (R sources printed in R): vooma variance trend on the combined predictor, limma's
   weightedLowess or R's lowess, the df correction for proteins with a whole group imputed, eBayes with fitFDist / fitFDistUnequalDF1
   (R's optimize). The DPC-Quant values, standard errors and measured flags come from the saved R results (the quantification stays R's).
   Checked on 11504 (6 comparisons, 2 v 3 samples, merged groups, shuffled labels, no / single imputed values, 300 proteins): p within
   1e-9 relative of R, identical prior df and calls. Two-group designs (~ group; coefficient 2 = num - den), as the engine's comparisons.
   moderated(): limma lmFit + eBayes the same way (zero variances floored as limma, unequal df -> fitFDistUnequalDF1). */
const LIMPA = (() => {
  /* ---------- special functions ---------- */
  const LN_SQRT_2PI = 0.9189385332046727418;
  function lgamma(x) {   // x > 0; Stirling series for x >= 15, recursion below
    if (x < 15) { let s = 0; while (x < 15) { s += Math.log(x); x += 1; } return lgamma(x) - s; }
    const r = 1 / x, r2 = r * r;
    return (x - 0.5) * Math.log(x) - x + LN_SQRT_2PI + r * (1 / 12 - r2 * (1 / 360 - r2 * (1 / 1260 - r2 * (1 / 1680 - r2 / 1188))));
  }
  function trigamma(x) {
    let s = 0; while (x < 30) { s += 1 / (x * x); x += 1; }
    const r = 1 / x, r2 = r * r;
    return s + r + r2 / 2 + r * r2 * (1 / 6 - r2 * (1 / 30 - r2 * (1 / 42 - r2 / 30)));
  }
  function tetragamma(x) {   // psigamma(x, 2)
    let s = 0; while (x < 30) { s -= 2 / (x * x * x); x += 1; }
    const r = 1 / x, r2 = r * r;
    return s - r2 - r2 * r - r2 * r2 * (1 / 2 - r2 * (1 / 6 - r2 * (1 / 6 - r2 * 3 / 10)));
  }
  function logmdigamma(z) {   // log(z) - digamma(z), limma's version
    if (!(z > 0)) return NaN;
    if (z < 5) return Math.log(z / (z + 5)) + logmdigamma(z + 5) + 1 / z + 1 / (z + 1) + 1 / (z + 2) + 1 / (z + 3) + 1 / (z + 4);
    const x = 1 / (z * z);
    const tail = x * (-1 / 12 + x * (1 / 120 + x * (-1 / 252 + x * (1 / 240 + x * (-1 / 132 + x * (691 / 32760 + x * (-1 / 12 + 3617 * x / 8160)))))));
    return 1 / (2 * z) - tail;
  }
  function trigammaInverse(x) {
    if (x > 1e7) return 1 / Math.sqrt(x); if (x < 1e-6) return 1 / x;
    let y = 0.5 + 1 / x;
    for (let it = 1; it <= 51; it++) { const tri = trigamma(y), dif = tri * (1 - tri / x) / tetragamma(y); y += dif; if (-dif / y < 1e-8) break; }
    return y;
  }
  function betacf(a, b, x) {
    const FPMIN = 1e-300; const qab = a + b, qap = a + 1, qam = a - 1; let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= 1000; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-16) break;
    }
    return h;
  }
  function ibeta(x, a, b) {   // regularized incomplete beta
    if (x <= 0) return 0; if (x >= 1) return 1;
    const lbt = lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log1p(-x);
    return x < (a + 1) / (a + b + 2) ? Math.exp(lbt) * betacf(a, b, x) / a : 1 - Math.exp(lbt) * betacf(b, a, 1 - x) / b;
  }
  const pt2 = (t, df) => ibeta(df / (df + t * t), df / 2, 0.5);   // 2 * pt(-|t|, df)
  const median = a => { const s = Float64Array.from(a).sort(), n = s.length, h = n >> 1; return n % 2 ? s[h] : (s[h - 1] + s[h]) / 2; };
  function bh(p) {
    const idx = []; for (let i = 0; i < p.length; i++) if (p[i] === p[i]) idx.push(i);
    idx.sort((a, b) => p[b] - p[a]); const n = idx.length, out = new Float64Array(p.length).fill(NaN); let mn = 1;
    idx.forEach((i, r) => { mn = Math.min(mn, p[i] * n / (n - r)); out[i] = mn; });
    return out;
  }

  /* ---------- R's optimize (Brent_fmin, tol = .Machine$double.eps^0.25) ---------- */
  function optimize(f, ax, bx, tol = Math.pow(2.220446049250313e-16, 0.25)) {
    const c = (3 - Math.sqrt(5)) * 0.5, eps = Math.sqrt(2.220446049250313e-16);
    let a = ax, b = bx, v = a + c * (b - a), w = v, x = v, d = 0, e = 0, fx = f(x), fv = fx, fw = fx; const tol3 = tol / 3;
    for (;;) {
      const xm = (a + b) * 0.5, tol1 = eps * Math.abs(x) + tol3, t2 = tol1 * 2;
      if (Math.abs(x - xm) <= t2 - (b - a) * 0.5) break;
      let p = 0, q = 0, r = 0;
      if (Math.abs(e) > tol1) { r = (x - w) * (fx - fv); q = (x - v) * (fx - fw); p = (x - v) * q - (x - w) * r; q = (q - r) * 2; if (q > 0) p = -p; else q = -q; r = e; e = d; }
      let u;
      if (Math.abs(p) >= Math.abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)) { e = x < xm ? b - x : a - x; d = c * e; }
      else { d = p / q; u = x + d; if (u - a < t2 || b - u < t2) { d = tol1; if (x >= xm) d = -d; } }
      u = Math.abs(d) >= tol1 ? x + d : d > 0 ? x + tol1 : x - tol1;
      const fu = f(u);
      if (fu <= fx) { if (u < x) b = x; else a = x; v = w; w = x; x = u; fv = fw; fw = fx; fx = fu; }
      else { if (u < x) a = u; else b = u;
        if (fu <= fw || w === x) { v = w; fv = fw; w = u; fw = fu; } else if (fu <= fv || v === x || v === w) { v = u; fv = fu; } }
    }
    return x;
  }

  /* ---------- lowess: R's clowess (stats::lowess) ---------- */
  function lowest(x, y, n, xs, nleft, nright, w, userw, rw) {
    const range = x[n - 1] - x[0], h = Math.max(xs - x[nleft], x[nright] - xs), h9 = 0.999 * h, h1 = 0.001 * h;
    let a = 0, j = nleft;
    while (j < n) { w[j] = 0; const r = Math.abs(x[j] - xs);
      if (r <= h9) { if (r <= h1) w[j] = 1; else w[j] = (1 - (r / h) ** 3) ** 3; if (userw) w[j] *= rw[j]; a += w[j]; }
      else if (x[j] > xs) break;
      j++; }
    const nrt = j - 1;
    if (a <= 0) return NaN;
    for (j = nleft; j <= nrt; j++) w[j] /= a;
    if (h > 0) { a = 0; for (j = nleft; j <= nrt; j++) a += w[j] * x[j];
      let b = xs - a, c = 0; for (j = nleft; j <= nrt; j++) c += w[j] * (x[j] - a) * (x[j] - a);
      if (Math.sqrt(c) > 0.001 * range) { b /= c; for (j = nleft; j <= nrt; j++) w[j] *= b * (x[j] - a) + 1; } }
    let ys = 0; for (j = nleft; j <= nrt; j++) ys += w[j] * y[j];
    return ys;
  }
  function clowess(x, y, f = 2 / 3, nsteps = 3, delta) {   // x sorted
    const n = x.length, ys = new Float64Array(n), rw = new Float64Array(n), res = new Float64Array(n), w = new Float64Array(n);
    if (n < 2) { ys[0] = y[0]; return ys; }
    if (delta == null) delta = 0.01 * (x[n - 1] - x[0]);
    const ns = Math.max(2, Math.min(n, Math.floor(f * n + 1e-7)));
    for (let iter = 1; iter <= nsteps + 1; iter++) {
      let nleft = 0, nright = ns - 1, last = -1, i = 0;
      for (;;) {
        if (nright < n - 1) { const d1 = x[i] - x[nleft], d2 = x[nright + 1] - x[i]; if (d1 > d2) { nleft++; nright++; continue; } }
        const v = lowest(x, y, n, x[i], nleft, nright, w, iter > 1, rw);
        ys[i] = v === v ? v : y[i];
        if (last < i - 1) { const denom = x[i] - x[last]; for (let j = last + 1; j < i; j++) { const al = (x[j] - x[last]) / denom; ys[j] = al * ys[i] + (1 - al) * ys[last]; } }
        last = i; const cut = x[last] + delta;
        for (i = last + 1; i < n; i++) { if (x[i] > cut) break; if (x[i] === x[last]) { ys[i] = ys[last]; last = i; } }
        i = Math.max(last + 1, i - 1);
        if (last >= n - 1) break;
      }
      for (let k = 0; k < n; k++) res[k] = y[k] - ys[k];
      let sc = 0; for (let k = 0; k < n; k++) sc += Math.abs(res[k]); sc /= n;
      if (iter > nsteps) break;
      for (let k = 0; k < n; k++) rw[k] = Math.abs(res[k]);
      const srt = Float64Array.from(rw).sort(), m1 = n >> 1;
      const cmad = n % 2 === 0 ? 3 * (srt[m1] + srt[m1 - 1]) : 6 * srt[m1];
      if (cmad < 1e-7 * sc) break;
      const c9 = 0.999 * cmad, c1 = 0.001 * cmad;
      for (let k = 0; k < n; k++) { const r = Math.abs(res[k]); rw[k] = r <= c1 ? 1 : r <= c9 ? (1 - (r / cmad) ** 2) ** 2 : 0; }
    }
    return ys;
  }

  /* ---------- limma weightedLowess (C weighted_lowess), x sorted ---------- */
  function weightedLowessSorted(x, y, wt, span, iterations, delta) {
    const n = x.length, fitted = new Float64Array(n), rw = new Float64Array(n).fill(1), work = new Float64Array(n);
    let total = 0; for (let i = 0; i < n; i++) total += wt[i];
    const spanweight = total * span, LOW = 1e-7;
    const seeds = [0]; { let last = 0; for (let p = 1; p < n - 1; p++) if (x[p] - x[last] > delta) { seeds.push(p); last = p; } seeds.push(n - 1); }
    const ns = seeds.length, start = new Int32Array(ns), end = new Int32Array(ns), dist = new Float64Array(ns);
    for (let s = 0; s < ns; s++) {
      const cur = seeds[s]; let left = cur, right = cur, curw = wt[cur], ende = cur === n - 1, ends = cur === 0, mdist = 0;
      while (curw < spanweight && (!ende || !ends)) {
        if (ende) { left--; curw += wt[left]; if (left === 0) ends = true; const ld = x[cur] - x[left]; if (mdist < ld) mdist = ld; }
        else if (ends) { right++; curw += wt[right]; if (right === n - 1) ende = true; const rd = x[right] - x[cur]; if (mdist < rd) mdist = rd; }
        else { const ld = x[cur] - x[left - 1], rd = x[right + 1] - x[cur];
          if (ld < rd) { left--; curw += wt[left]; if (left === 0) ends = true; if (mdist < ld) mdist = ld; }
          else if (ld > rd) { right++; curw += wt[right]; if (right === n - 1) ende = true; if (mdist < rd) mdist = rd; }
          else { left--; right++; curw += wt[left] + wt[right]; if (left === 0) ends = true; if (right === n - 1) ende = true; if (mdist < ld) mdist = ld; } }
      }
      while (left > 0 && x[left] === x[left - 1]) left--;
      while (right < n - 1 && x[right] === x[right + 1]) right++;
      start[s] = left; end[s] = right; dist[s] = mdist;
    }
    const fitAt = (cur, left, right, d) => {
      let ym = 0, aw = 0;
      if (d < 1e-7) { for (let p = left; p <= right; p++) { work[p] = wt[p] * rw[p]; ym += y[p] * work[p]; aw += work[p]; } return ym / aw; }
      let xm = 0;
      for (let p = left; p <= right; p++) { work[p] = (1 - (Math.abs(x[cur] - x[p]) / d) ** 3) ** 3 * wt[p] * rw[p]; xm += work[p] * x[p]; ym += work[p] * y[p]; aw += work[p]; }
      xm /= aw; ym /= aw;
      let xs = 0, cr = 0; for (let p = left; p <= right; p++) { const t = x[p] - xm; xs += work[p] * t * t; cr += work[p] * t * (y[p] - ym); }
      if (xs < 1e-7) return ym;
      const sl = cr / xs; return sl * x[cur] + ym - sl * xm;
    };
    for (let it = 0; it < iterations; it++) {
      fitted[0] = fitAt(0, start[0], end[0], dist[0]);
      for (let s = 1; s < ns; s++) {
        const pt = seeds[s], last = seeds[s - 1]; fitted[pt] = fitAt(pt, start[s], end[s], dist[s]);
        if (pt - last > 1) { const sl = (fitted[pt] - fitted[last]) / (x[pt] - x[last]), ic = fitted[pt] - sl * x[pt]; for (let p = last + 1; p < pt; p++) fitted[p] = sl * x[p] + ic; }
      }
      const ar = new Float64Array(n); for (let p = 0; p < n; p++) ar[p] = Math.abs(y[p] - fitted[p]);
      // weighted median of the absolute residuals
      const ord = Array.from({ length: n }, (_, i) => i).sort((a, b) => ar[a] - ar[b]); let cw = 0, cmad = 0;
      for (const i of ord) { cw += wt[i]; if (cw >= total / 2) { cmad = 6 * ar[i]; break; } }
      if (cmad < LOW) break;
      for (let p = 0; p < n; p++) rw[p] = ar[p] < cmad ? (1 - (ar[p] / cmad) ** 2) ** 2 : 0;
    }
    return { fitted, rw };
  }
  function weightedLowess(x, y, w, span, iterations = 4, npts = 200) {
    const n = x.length, o = Array.from({ length: n }, (_, i) => i).sort((a, b) => x[a] - x[b] || a - b);
    const xs = Float64Array.from(o, i => x[i]), ys = Float64Array.from(o, i => y[i]), ws = Float64Array.from(o, i => w[i]);
    let delta = 0;
    if (npts < n) { const dx = new Float64Array(n - 1); for (let i = 0; i < n - 1; i++) dx[i] = xs[i + 1] - xs[i]; dx.sort();
      const cr = new Float64Array(n - 1); let s = 0; for (let i = 0; i < n - 1; i++) { s += dx[i]; cr[i] = s; }
      delta = Infinity; for (let k = 0; k < npts; k++) delta = Math.min(delta, cr[n - 1 - 1 - k] / (npts - k)); }
    const r = weightedLowessSorted(xs, ys, ws, span, iterations, delta), fitted = new Float64Array(n);
    o.forEach((i, k) => { fitted[i] = r.fitted[k]; });
    return { fitted, delta };
  }

  /* ---------- one-way weighted least squares per row (design ~ group): coef 2 = mean(num) - mean(den) ---------- */
  function fitRow(y, g, w, mask) {   // mask[j] true = NA
    let sw0 = 0, sw1 = 0, s0 = 0, s1 = 0, n = 0;
    for (let j = 0; j < y.length; j++) { if (mask && mask[j]) continue; const wj = w ? w[j] : 1; n++; if (g[j]) { sw1 += wj; s1 += wj * y[j]; } else { sw0 += wj; s0 += wj * y[j]; } }
    const m0 = sw0 > 0 ? s0 / sw0 : NaN, m1 = sw1 > 0 ? s1 / sw1 : NaN, rank = (sw0 > 0) + (sw1 > 0), df = n - rank;
    let rss = 0; for (let j = 0; j < y.length; j++) { if (mask && mask[j]) continue; const r = y[j] - (g[j] ? m1 : m0); rss += (w ? w[j] : 1) * r * r; }
    return { m0, m1, coef: m1 - m0, su: Math.sqrt(1 / sw0 + 1 / sw1), df, sigma: df > 0 ? Math.sqrt(rss / df) : NaN, amean: n ? (s0 + s1) / (sw0 + sw1) : NaN };
  }

  /* ---------- squeezeVar / eBayes ---------- */
  function fitFDist(x, df1) {   // no covariate, equal df
    const ok = []; for (let i = 0; i < x.length; i++) if (isFinite(df1[i]) && df1[i] > 1e-15 && isFinite(x[i]) && x[i] > -1e-15) ok.push(i);
    const nok = ok.length; let xs = ok.map(i => Math.max(x[i], 0)); const d = ok.map(i => df1[i]);
    let m = median(xs); if (m === 0) m = 1; xs = xs.map(v => Math.max(v, 1e-5 * m));
    const e = xs.map((v, k) => Math.log(v) + logmdigamma(d[k] / 2)), em = e.reduce((a, b) => a + b, 0) / nok;
    let ev = e.reduce((a, b) => a + (b - em) ** 2, 0) / (nok - 1); ev -= d.reduce((a, b) => a + trigamma(b / 2), 0) / nok;
    if (ev > 0) { const df2 = 2 * trigammaInverse(ev); return { scale: Math.exp(em - logmdigamma(df2 / 2)), df2 }; }
    return { scale: xs.reduce((a, b) => a + b, 0) / nok, df2: Infinity };
  }
  function fitFDistUnequalDF1(x, df1) {   // no covariate, not robust
    const n = x.length; x = Float64Array.from(x); df1 = Float64Array.from(df1); let pw = null;
    for (let i = 0; i < n; i++) if (x[i] !== x[i]) { pw = pw || new Float64Array(n).fill(1); pw[i] = 0; x[i] = 0; }
    for (let i = 0; i < n; i++) if (df1[i] < 0.01) { pw = pw || new Float64Array(n).fill(1); pw[i] = 0; df1[i] = 1; }
    const inf = []; for (let i = 0; i < n; i++) if (x[i] > 0 && (!pw || pw[i] > 0)) inf.push(x[i]);
    if (inf.length < 2) return { scale: NaN, df2: NaN };
    if (inf.length === 2) pw = null;
    const m = median(inf), xpos = new Float64Array(n), d1 = new Float64Array(n), e = new Float64Array(n), w = new Float64Array(n);
    let sw = 0, swe = 0;
    for (let i = 0; i < n; i++) { xpos[i] = Math.max(x[i], 1e-12 * m); d1[i] = df1[i] / 2; e[i] = Math.log(xpos[i]) + logmdigamma(d1[i]); w[i] = 1 / trigamma(d1[i]) * (pw ? pw[i] : 1); sw += w[i]; swe += w[i] * e[i]; }
    const emean = swe / sw;
    const f = par => { const d2 = par / (1 - par), d2s20 = d2 * Math.exp(emean - logmdigamma(d2)), lg2 = lgamma(d2); let s = 0;
      for (let i = 0; i < n; i++) { const t = -(d1[i] + d2) * Math.log1p(d1[i] * xpos[i] / d2s20) - d1[i] * Math.log(d2s20) + lgamma(d1[i] + d2) - lg2; s += (pw ? pw[i] : 1) * t; }
      return -2 * s; };
    const par = optimize(f, 0.5, 0.9998), d2 = par / (1 - par);
    return { scale: Math.exp(emean - logmdigamma(d2)), df2: 2 * d2 };
  }
  function eBayes(coef, su, sigma, df) {
    const n = coef.length, v = Float64Array.from(sigma, s => s * s);
    for (let i = 0; i < n; i++) if (df[i] === 0) v[i] = 0;
    let dmn = Infinity, dmx = -Infinity; for (const d of df) if (d > 0) { if (d < dmn) dmn = d; if (d > dmx) dmx = d; } const legacy = dmn === dmx;
    const fit = legacy ? fitFDist(v, df) : fitFDistUnequalDF1(v, df), d0 = fit.df2, s20 = fit.scale;
    let pooled = 0; for (let i = 0; i < n; i++) pooled += df[i];
    const t = new Float64Array(n), p = new Float64Array(n), s2post = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      s2post[i] = isFinite(d0) ? (df[i] * v[i] + d0 * s20) / (df[i] + d0) : s20;
      t[i] = coef[i] / su[i] / Math.sqrt(s2post[i]);
      const dt = Math.min(df[i] + d0, pooled); p[i] = t[i] === t[i] ? pt2(t[i], dt) : NaN;
    }
    return { t, p, s2post, df_prior: d0, s2_prior: s20 };
  }

  /* ---------- approxfun(l, rule = 2, ties = list("ordered", mean)) ---------- */
  function approxFun(lx, ly) {
    const ux = [], uy = []; for (let k = 0; k < lx.length;) { let e = k, s = 0; while (e < lx.length && lx[e] === lx[k]) { s += ly[e]; e++; } ux.push(lx[k]); uy.push(s / (e - k)); k = e; }
    const N = ux.length;
    return x => { if (x <= ux[0]) return uy[0]; if (x >= ux[N - 1]) return uy[N - 1];
      let lo = 0, hi = N - 1; while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (ux[mid] <= x) lo = mid; else hi = mid; }
      return x === ux[lo] ? uy[lo] : uy[lo] + (uy[hi] - uy[lo]) * ((x - ux[lo]) / (ux[hi] - ux[lo])); };
  }

  /* ---------- dpcDE ---------- */
  function dpcDE(E, se, nobs, g, opt = {}) {
    const G = E.length, m = g.length, eps = 1e-6;
    const ng = [0, 0]; g.forEach(k => ng[k]++);
    const P = E.map((_, i) => Float64Array.from(se[i], s => Math.log(s + eps)));
    let imputed = nobs.map(r => r.map(v => !v)); const nImp = imputed.map(r => r.reduce((a, b) => a + b, 0));
    let mxI = 0; for (const v of nImp) if (v > mxI) mxI = v; if (mxI <= 1) imputed = null;
    let A = E.map(r => r.reduce((a, b) => a + b, 0) / m);
    const fit = E.map(r => fitRow(r, g, null, null));
    const mu = E.map((r, i) => r.map((_, j) => g[j] ? fit[i].m1 : fit[i].m0));
    // proteins with a whole group imputed lose residual df
    let hasImp = [], aif = null, DFLoss = false;
    if (imputed) {
      for (let i = 0; i < G; i++) { let dfi = 0; for (let j = 0; j < m; j++) if (imputed[i][j]) dfi += 1 - 1 / ng[g[j]]; if (dfi > 0.9999) hasImp.push(i); }
      aif = new Map();
      for (const i of hasImp) { const all = [0, 1].map(k => g.every((gj, j) => gj !== k || imputed[i][j]));
        const row = imputed[i].map((v, j) => v && all[g[j]]); if (row.some(Boolean)) aif.set(i, row); }
      hasImp = [...aif.keys()]; DFLoss = hasImp.length > 0;
    }
    const sigma = fit.map(f => f.sigma), df = fit.map(f => f.df);
    if (DFLoss) {
      const medS = median(sigma.filter(s => s === s)), medA = median(A);
      for (const i of hasImp) { const f = fitRow(E[i], g, null, aif.get(i));
        if (f.df < 0.5) { sigma[i] = medS; A[i] = medA; } else { sigma[i] = f.sigma; A[i] = f.amean; }
        df[i] = f.df; }
    }
    // variance trend on the combined predictor
    const sy = sigma.map(Math.sqrt), sxc = P.map(r => r.reduce((a, b) => a + b, 0) / m);
    if (DFLoss) { for (const i of hasImp) { const r = aif.get(i); let s = 0, k = 0; P[i].forEach((v, j) => { if (!r[j]) { s += v; k++; } }); sxc[i] = k ? s / k : NaN; }
      const med = median(sxc.filter(v => v === v)); for (let i = 0; i < G; i++) if (sxc[i] !== sxc[i]) sxc[i] = med; }
    // lm.fit(cbind(1, A, sxc), sy) via normal equations (3 x 3)
    const X = [new Float64Array(G).fill(1), Float64Array.from(A), Float64Array.from(sxc)], XtX = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], Xty = [0, 0, 0];
    for (let a = 0; a < 3; a++) { for (let b = 0; b < 3; b++) { let s = 0; for (let i = 0; i < G; i++) s += X[a][i] * X[b][i]; XtX[a][b] = s; } let s = 0; for (let i = 0; i < G; i++) s += X[a][i] * sy[i]; Xty[a] = s; }
    const beta = solve3(XtX, Xty), sx = new Float64Array(G); for (let i = 0; i < G; i++) sx[i] = beta[0] + beta[1] * A[i] + beta[2] * sxc[i];
    const span = Math.min(0.3 + 0.7 * Math.pow(50 / G, 1 / 3), 1);
    let lx, ly;
    if (DFLoss) {
      const wobs = df.map(d => Math.min(Math.max(d, 1e-5), 1e5)); let wmx = -Infinity, wmn = Infinity; for (const v of wobs) { if (v > wmx) wmx = v; if (v < wmn) wmn = v; } const wr = wmx - wmn;
      let fitted;
      if (wr < 1e-15) { const o = Array.from({ length: G }, (_, i) => i).sort((a, b) => sx[a] - sx[b] || a - b); const f = clowess(Float64Array.from(o, i => sx[i]), Float64Array.from(o, i => sy[i]), span, 3); fitted = new Float64Array(G); o.forEach((i, k) => { fitted[i] = f[k]; }); }
      else fitted = weightedLowess(sx, sy, wobs, span, 4, 200).fitted;
      const o = Array.from({ length: G }, (_, i) => i).sort((a, b) => sx[a] - sx[b] || a - b); lx = o.map(i => sx[i]); ly = o.map(i => fitted[i]);
    } else {
      const o = Array.from({ length: G }, (_, i) => i).sort((a, b) => sx[a] - sx[b] || a - b); lx = o.map(i => sx[i]); ly = Array.from(clowess(Float64Array.from(lx), Float64Array.from(o, i => sy[i]), span, 3));
    }
    const fn = approxFun(lx, ly);
    const W = E.map((r, i) => r.map((_, j) => 1 / Math.pow(fn(beta[0] + beta[1] * mu[i][j] + beta[2] * P[i][j]), 4)));
    // final weighted fit
    const fit2 = E.map((r, i) => fitRow(r, g, W[i], null));
    const coef = fit2.map(f => f.coef), su = fit2.map(f => f.su), sig2 = fit2.map(f => f.sigma), df2 = fit2.map(f => f.df);
    if (DFLoss) { const medS = median(sig2.filter(s => s === s));
      for (const i of hasImp) { const f = fitRow(E[i], g, W[i], aif.get(i)); sig2[i] = f.df < 0.5 ? medS : f.sigma; df2[i] = f.df; } }
    const eb = eBayes(coef, su, sig2, df2);
    return { coef, t: eb.t, p: eb.p, padj: bh(eb.p), sigma: sig2, df: df2, df_prior: eb.df_prior, s2_prior: eb.s2_prior, span, DFLoss, W: opt.keepWeights ? W : undefined };
  }
  /* limma's moderated t: lmFit(y, ~ group) + eBayes, NA allowed (rows fitted on their observed values, as lm.series) */
  function moderated(E, g) {
    const n = E.length, coef = new Float64Array(n), su = new Float64Array(n), sigma = new Float64Array(n), df = new Float64Array(n);
    for (let i = 0; i < n; i++) { const y = E[i], mask = Array.from(y, v => v !== v), f = fitRow(y, g, null, mask), ok = f.m0 === f.m0 && f.m1 === f.m1;
      coef[i] = ok ? f.coef : NaN; su[i] = ok ? f.su : NaN; sigma[i] = f.sigma; df[i] = Math.max(f.df, 0); }
    const eb = eBayes(coef, su, sigma, df);
    return { coef, t: eb.t, p: eb.p, df_prior: eb.df_prior, s2_prior: eb.s2_prior };
  }
  function solve3(M, v) {
    const a = M.map((r, i) => [...r, v[i]]);
    for (let c = 0; c < 3; c++) { let p = c; for (let r = c + 1; r < 3; r++) if (Math.abs(a[r][c]) > Math.abs(a[p][c])) p = r; [a[c], a[p]] = [a[p], a[c]];
      for (let r = 0; r < 3; r++) if (r !== c) { const f = a[r][c] / a[c][c]; for (let k = c; k < 4; k++) a[r][k] -= f * a[c][k]; } }
    return [a[0][3] / a[0][0], a[1][3] / a[1][1], a[2][3] / a[2][2]];
  }
  return { dpcDE, moderated, weightedLowess, clowess, eBayes, optimize, lgamma, trigamma, logmdigamma, pt2, bh };
})();
if (typeof module !== "undefined") module.exports = LIMPA;   // node tests
