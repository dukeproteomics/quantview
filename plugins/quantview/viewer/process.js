/* QuantView processing chain (runs in a Web Worker; pure functions, no DOM). Ported from the DPDP app / pipeline:
   noise -> filter -> normalize -> impute -> rollup -> stats. Matrices: Float32Array row-major [row][sample], NaN = missing. */
const QP = (() => {
  /* ---------- R's RNG: Mersenne-Twister with set.seed() scrambling; rnorm by inversion (R default) ---------- */
  function RRng(seed = 123) {
    const N = 624, mt = new Uint32Array(N); let mti = N;
    let s = seed >>> 0;
    for (let j = 0; j < 50; j++) s = (Math.imul(69069, s) + 1) >>> 0;
    const iseed = new Uint32Array(625);
    for (let j = 0; j < 625; j++) { s = (Math.imul(69069, s) + 1) >>> 0; iseed[j] = s; }
    for (let j = 0; j < N; j++) mt[j] = iseed[j + 1];
    mti = N;
    function genrand() {
      let y;
      if (mti >= N) {
        let kk;
        for (kk = 0; kk < N - 397; kk++) { y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7fffffff); mt[kk] = mt[kk + 397] ^ (y >>> 1) ^ (y & 1 ? 0x9908b0df : 0); }
        for (; kk < N - 1; kk++) { y = (mt[kk] & 0x80000000) | (mt[kk + 1] & 0x7fffffff); mt[kk] = mt[kk + (397 - N)] ^ (y >>> 1) ^ (y & 1 ? 0x9908b0df : 0); }
        y = (mt[N - 1] & 0x80000000) | (mt[0] & 0x7fffffff); mt[N - 1] = mt[396] ^ (y >>> 1) ^ (y & 1 ? 0x9908b0df : 0);
        mti = 0;
      }
      y = mt[mti++]; y ^= y >>> 11; y = (y ^ ((y << 7) & 0x9d2c5680)) >>> 0; y = (y ^ ((y << 15) & 0xefc60000)) >>> 0; y ^= y >>> 18;
      return (y >>> 0) * 2.3283064365386963e-10;
    }
    const unif = () => { const v = genrand(); return v <= 0 ? 0.5 * 2.328306437080797e-10 : 1 - v <= 0 ? 1 - 0.5 * 2.328306437080797e-10 : v; };
    const BIG = 134217728;
    return { unif, runif: (a, b) => a + (b - a) * unif(), rnorm: (mu, sd) => { let u = unif(); u = Math.floor(BIG * u) + unif(); return mu + sd * qnorm(u / BIG); } };
  }
  function qnorm(p) {   // AS241 (R's qnorm5 with mu 0, sd 1)
    const q = p - 0.5; let r, val;
    if (Math.abs(q) <= .425) {
      r = .180625 - q * q;
      return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r + 133.14166789178437745) * r + 3.387132872796366608)
        / (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r + 42.313330701600911252) * r + 1);
    }
    r = q < 0 ? p : 1 - p; if (r <= 0) return q < 0 ? -Infinity : Infinity;
    r = Math.sqrt(-Math.log(r));
    if (r <= 5) { r -= 1.6;
      val = (((((((r * 7.7454501427834140764e-4 + .0227238449892691845833) * r + .24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r + 4.6303378461565452959) * r + 1.42343711074968357734)
        / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + .0151986665636164571966) * r + .14810397642748007459) * r + .68976733498510000455) * r + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1);
    } else { r -= 5;
      val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + .0012426609473880784386) * r + .026532189526576123093) * r + .29656057182850489123) * r + 1.7848265399172913358) * r + 5.4637849111641143699) * r + 6.6579046435011037772)
        / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + .0148753612908506148525) * r + .13692988092273580531) * r + .59983220655588793769) * r + 1);
    }
    return q < 0 ? -val : val;
  }
  function pnorm(x) { const t = 1 / (1 + 0.2316419 * Math.abs(x)), d = 0.3989422804014327 * Math.exp(-x * x / 2);
    let p = d * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)))); return x > 0 ? 1 - p : p; }

  /* ---------- small helpers ---------- */
  const isn = v => v !== v;
  function q7(sorted, p) { const n = sorted.length; if (!n) return NaN; const h = (n - 1) * p, lo = Math.floor(h); return sorted[lo] + (h - lo) * ((sorted[Math.min(n - 1, lo + 1)]) - sorted[lo]); }
  function med(a) { const s = Float64Array.from(a.filter(v => v === v)).sort(); return q7(s, .5); }
  function ntile(vals, nb) {   // dplyr::ntile on non-NA values (ties: first); returns bin (1..nb) per index, 0 for NA
    const idx = []; vals.forEach((v, i) => { if (v === v) idx.push(i); }); idx.sort((a, b) => vals[a] - vals[b] || a - b);
    const len = idx.length, out = new Int32Array(vals.length), nl = len % nb, ls = Math.ceil(len / nb), ss = Math.floor(len / nb), lt = ls * nl;
    idx.forEach((i, r) => { const x = r + 1; out[i] = x <= lt ? Math.floor((x + ls - 1) / ls) : Math.floor((x - lt + ss - 1) / ss) + nl; });
    return out;
  }
  const center = v => { const m = v.reduce((a, b) => a + b, 0) / v.length; return v.map(x => x - m); };
  function colMedians(M, n, m) { const out = []; for (let j = 0; j < m; j++) { const c = []; for (let i = 0; i < n; i++) { const v = M[i * m + j]; if (v === v) c.push(v); } out.push(med(c)); } return out; }
  function refProfile(M, n, m) { const need = Math.max(2, Math.ceil(m / 2)), r = new Float64Array(n);
    for (let i = 0; i < n; i++) { let s = 0, k = 0; for (let j = 0; j < m; j++) { const v = M[i * m + j]; if (v === v) { s += v; k++; } } r[i] = k >= need ? s / k : NaN; } return r; }
  function rowMeansNA(M, n, m) { const r = new Float64Array(n); for (let i = 0; i < n; i++) { let s = 0, k = 0; for (let j = 0; j < m; j++) { const v = M[i * m + j]; if (v === v) { s += v; k++; } } r[i] = k ? s / k : NaN; } return r; }

  /* ---------- lowess: port of R's clowess ---------- */
  function lowest(x, y, n, xs, nleft, nright, w, userw, rw) {
    const range = x[n - 1] - x[0], h = Math.max(xs - x[nleft], x[nright] - xs), h9 = .999 * h, h1 = .001 * h;
    let a = 0, j = nleft;
    while (j < n) { w[j] = 0; const r = Math.abs(x[j] - xs);
      if (r <= h9) { if (r <= h1) w[j] = 1; else { const q = r / h, t = 1 - q * q * q; w[j] = t * t * t; } if (userw) w[j] *= rw[j]; a += w[j]; } else if (x[j] > xs) break; j++; }
    const nrt = j - 1;
    if (a <= 0) return NaN;
    for (j = nleft; j <= nrt; j++) w[j] /= a;
    if (h > 0) { a = 0; for (j = nleft; j <= nrt; j++) a += w[j] * x[j];
      let b = xs - a, c = 0; for (j = nleft; j <= nrt; j++) c += w[j] * (x[j] - a) * (x[j] - a);
      if (Math.sqrt(c) > .001 * range) { b /= c; for (j = nleft; j <= nrt; j++) w[j] *= b * (x[j] - a) + 1; } }
    let ys = 0; for (j = nleft; j <= nrt; j++) ys += w[j] * y[j];
    return ys;
  }
  function clowess(x, y, f = 2 / 3, nsteps = 3, delta) {   // x sorted ascending
    const n = x.length, ys = new Float64Array(n), rw = new Float64Array(n), res = new Float64Array(n);
    if (n < 2) { ys[0] = y[0]; return ys; }
    if (delta == null) delta = .01 * (x[n - 1] - x[0]);
    const ns = Math.max(2, Math.min(n, Math.floor(f * n + 1e-7)));
    for (let iter = 1; iter <= nsteps + 1; iter++) {
      let nleft = 0, nright = ns - 1, last = -1, i = 0;
      for (;;) {
        if (nright < n - 1) { const d1 = x[i] - x[nleft], d2 = x[nright + 1] - x[i]; if (d1 > d2) { nleft++; nright++; continue; } }
        const v = lowest(x, y, n, x[i], nleft, nright, res, iter > 1, rw);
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
      const srt = Float64Array.from(rw).sort(), m1 = Math.floor(n / 2);
      const cmad = n % 2 === 0 ? 3 * (srt[m1] + srt[n - m1 - 1]) : 6 * srt[m1];
      if (cmad < 1e-7 * sc) break;
      const c9 = .999 * cmad, c1 = .001 * cmad;
      for (let k = 0; k < n; k++) { const r = Math.abs(res[k]); rw[k] = r <= c1 ? 1 : r <= c9 ? (1 - (r / cmad) ** 2) ** 2 : 0; }
    }
    return ys;
  }
  /* fit y ~ x by lowess on finite pairs; returns g(x) by linear interpolation over unique x (constant outside) */
  function lowessFn(xs, ys, f) {
    const idx = []; for (let i = 0; i < xs.length; i++) if (xs[i] === xs[i] && ys[i] === ys[i] && isFinite(xs[i]) && isFinite(ys[i])) idx.push(i);
    if (idx.length < 50) { const c = med(idx.map(i => ys[i])); return () => c; }
    idx.sort((a, b) => xs[a] - xs[b]);
    const X = Float64Array.from(idx, i => xs[i]), Y = Float64Array.from(idx, i => ys[i]), F = clowess(X, Y, f, 3);
    const ux = [], uy = []; for (let k = 0; k < X.length; k++) { if (k && X[k] === X[k - 1]) continue; ux.push(X[k]); uy.push(F[k]); }   // R approx(ties = mean)? first is fine for lowess output (equal x -> equal fit)
    return x => {
      if (!(x === x)) return 0;
      if (x <= ux[0]) return uy[0]; if (x >= ux[ux.length - 1]) return uy[uy.length - 1];
      let lo = 0, hi = ux.length - 1; while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (ux[mid] <= x) lo = mid; else hi = mid; }
      return uy[lo] + (x - ux[lo]) / (ux[hi] - ux[lo]) * (uy[hi] - uy[lo]);
    };
  }

  /* ---------- normalization (pipeline versions; factors from the subset R, applied to all rows L; log2) ---------- */
  function tmmFactors(Y, n, m) {   // edgeR calcNormFactors TMM (logratioTrim .3, sumTrim .1, Acutoff -1e10, weighting); Y linear, 0 = missing
    const lib = new Float64Array(m); for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) lib[j] += Y[i * m + j];
    const rows = []; for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < m; j++) s += Y[i * m + j]; if (s > 0) rows.push(i); }
    const f75 = []; for (let j = 0; j < m; j++) { const c = Float64Array.from(rows, i => Y[i * m + j]).sort(); f75.push(q7(c, .75) / lib[j]); }
    let ref;
    if (med(f75) < 1e-20) { let best = -1; for (let j = 0; j < m; j++) { let s = 0; for (const i of rows) s += Math.sqrt(Y[i * m + j]); if (s > best) { best = s; ref = j; } } }
    else { const mu = f75.reduce((a, b) => a + b, 0) / m; let best = Infinity; f75.forEach((v, j) => { if (Math.abs(v - mu) < best) { best = Math.abs(v - mu); ref = j; } }); }
    const rank = a => { const idx = a.map((v, i) => i).sort((p, q) => a[p] - a[q]), r = new Float64Array(a.length);
      for (let k = 0; k < idx.length;) { let e = k; while (e + 1 < idx.length && a[idx[e + 1]] === a[idx[k]]) e++; const avg = (k + e) / 2 + 1; for (let t = k; t <= e; t++) r[idx[t]] = avg; k = e + 1; } return r; };
    const f = new Float64Array(m);
    for (let j = 0; j < m; j++) {
      const nO = lib[j], nR = lib[ref], lr = [], A = [], v = [];
      for (const i of rows) { const o = Y[i * m + j], r = Y[i * m + ref];
        const l = Math.log2((o / nO) / (r / nR)), a = (Math.log2(o / nO) + Math.log2(r / nR)) / 2;
        if (isFinite(l) && isFinite(a)) { lr.push(l); A.push(a); v.push((nO - o) / nO / o + (nR - r) / nR / r); } }
      let mx = 0; for (const x of lr) mx = Math.max(mx, Math.abs(x)); if (!lr.length || mx < 1e-6) { f[j] = 1; continue; }
      const nn = lr.length, loL = Math.floor(nn * .3) + 1, hiL = nn + 1 - loL, loS = Math.floor(nn * .1) + 1, hiS = nn + 1 - loS;
      const rl = rank(lr), ra = rank(A); let s1 = 0, s2 = 0;
      for (let k = 0; k < nn; k++) if (rl[k] >= loL && rl[k] <= hiL && ra[k] >= loS && ra[k] <= hiS) { s1 += lr[k] / v[k]; s2 += 1 / v[k]; }
      f[j] = 2 ** (s1 / s2);
    }
    const gm = Math.exp(Array.from(f).reduce((a, b) => a + Math.log(b), 0) / m);
    return { f: Array.from(f, x => x / gm), lib: Array.from(lib) };
  }
  function linFromLog(Rl, n, m) { const Y = new Float64Array(n * m); for (let x = 0; x < n * m; x++) { const v = Rl[x]; Y[x] = v === v ? 2 ** v : 0; } return Y; }
  function medianratio(R, n, m) {
    let s = new Array(m).fill(0); const Rs = new Float64Array(n * m);
    for (let it = 0; it < 3; it++) {
      for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) Rs[i * m + j] = R[i * m + j] - s[j];
      const r = refProfile(Rs, n, m), D = new Float64Array(n * m);
      for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) D[i * m + j] = Rs[i * m + j] - r[i];
      const c = center(colMedians(D, n, m)); s = s.map((x, j) => x + c[j]);
    }
    return center(s);
  }
  function rlmHuber(x, y, k = 1.345, maxit = 50) {   // MASS::rlm psi.huber, MAD scale, LS start, IRLS
    const n = x.length; let w = new Float64Array(n).fill(1), a = 0, b = 1, old = null;
    const wls = () => { let sw = 0, sx = 0, sy = 0; for (let i = 0; i < n; i++) { sw += w[i]; sx += w[i] * x[i]; sy += w[i] * y[i]; } const mx = sx / sw, my = sy / sw;
      let sxx = 0, sxy = 0; for (let i = 0; i < n; i++) { sxx += w[i] * (x[i] - mx) ** 2; sxy += w[i] * (x[i] - mx) * (y[i] - my); } b = sxy / sxx; a = my - b * mx; };
    wls();
    for (let it = 0; it < maxit; it++) {
      const res = new Float64Array(n); for (let i = 0; i < n; i++) res[i] = y[i] - a - b * x[i];
      if (old) { let num = 0, den = 0; for (let i = 0; i < n; i++) { num += (old[i] - res[i]) ** 2; den += old[i] ** 2; } if (Math.sqrt(num / Math.max(1e-20, den)) < 1e-4) break; }
      old = res; const sc = med(Array.from(res, Math.abs)) / 0.6745;
      for (let i = 0; i < n; i++) { const u = Math.abs(res[i] / sc); w[i] = u <= k ? 1 : k / u; }
      wls();
    }
    return { a, b };
  }
  function normCurve(R, L, nR, nL, m, f, xfit, xapp) {   // pipeline norm_curve: medianratio shift, then 3 lowess passes
    const off = medianratio(R, nR, m);
    for (let i = 0; i < nR; i++) for (let j = 0; j < m; j++) R[i * m + j] -= off[j];
    for (let i = 0; i < nL; i++) for (let j = 0; j < m; j++) L[i * m + j] -= off[j];
    for (let pass = 0; pass < 3; pass++) {
      const r = refProfile(R, nR, m), xf = xfit || r, ra = xapp || rowMeansNA(L, nL, m);   // y = deviation from the reference; x = reference (loess) or RT (rt)
      for (let j = 0; j < m; j++) {
        const yv = new Float64Array(nR); for (let i = 0; i < nR; i++) yv[i] = R[i * m + j] - r[i];
        const g = lowessFn(xf, yv, f);
        for (let i = 0; i < nR; i++) R[i * m + j] -= g(xf[i]);
        for (let i = 0; i < nL; i++) if (ra[i] === ra[i]) L[i * m + j] -= g(ra[i]);
      }
    }
  }
  function quantileNorm(R, L, nR, nL, m) {
    const cols = [], maxn = []; for (let j = 0; j < m; j++) { const c = []; for (let i = 0; i < nR; i++) { const v = R[i * m + j]; if (v === v) c.push(v); } c.sort((a, b) => a - b); cols.push(c); maxn.push(c.length); }
    const K = Math.max(...maxn), target = new Float64Array(K);
    cols.forEach(c => { for (let k = 0; k < K; k++) target[k] += q7(c, K > 1 ? k / (K - 1) : 0) / m; });
    for (let j = 0; j < m; j++) {
      const c = cols[j], nj = c.length; if (nj < 2) continue;
      const y = c.map((_, r) => q7(target, r / (nj - 1)));
      const ux = [], uy = []; c.forEach((v, r) => { if (r && v === c[r - 1]) return; ux.push(v); uy.push(y[r]); });
      for (let i = 0; i < nL; i++) { const z = L[i * m + j]; if (!(z === z)) continue;
        let out; if (z <= ux[0]) out = z + (uy[0] - ux[0]); else if (z >= ux[ux.length - 1]) out = z + (uy[uy.length - 1] - ux[ux.length - 1]);
        else { let lo = 0, hi = ux.length - 1; while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (ux[mid] <= z) lo = mid; else hi = mid; } out = uy[lo] + (z - ux[lo]) / (ux[hi] - ux[lo]) * (uy[hi] - uy[lo]); }
        L[i * m + j] = out; }
    }
  }
  /* returns L normalized (log2), offsets per sample (log2, for display) */
  function normalize(method, Lin, n, m, subset, rt) {
    const L = Float64Array.from(Lin), nR = subset.length, R = new Float64Array(nR * m);
    subset.forEach((i, k) => { for (let j = 0; j < m; j++) R[k * m + j] = L[i * m + j]; });
    let off = new Array(m).fill(0);
    const shift = o => { for (let x = 0; x < n * m; x++) L[x] -= o[x % m]; off = o; };
    if (method === "none" || method === "impute") return { L, off };
    if (method === "sl" || method === "sltmm") {   // app sl: factor = mean(colSums) / colSum (linear)
      const T = new Array(m).fill(0); for (let x = 0; x < nR * m; x++) { const v = R[x]; if (v === v) T[x % m] += 2 ** v; }
      const mu = T.reduce((a, b) => a + b, 0) / m, o1 = T.map(t => Math.log2(t / mu));
      if (method === "sl") shift(o1);
      else {   // SL + TMM, both here (user, 2026-12-09): TMM factors from the SL-scaled measured values of the subset
        const R1 = Float64Array.from(R, (v, x) => v - o1[x % m]), t = tmmFactors(linFromLog(R1, nR, m), nR, m);
        shift(o1.map((o, j) => o + Math.log2(t.f[j]))); return { L, off, tmm: t.f };
      }
    } else if (method === "median") shift(center(colMedians(R, nR, m)));
    else if (method === "medianratio") shift(medianratio(R, nR, m));
    else if (method === "tmm") { const t = tmmFactors(linFromLog(R, nR, m), nR, m); shift(center(t.f.map((f, j) => Math.log2(t.lib[j] * f)))); }
    else if (method === "loess") { const L0 = Float64Array.from(L); normCurve(R, L, nR, n, m, 0.4); off = colOff(L0, L, n, m); }
    else if (method === "rt" || method === "rt_loess") {
      const L0 = Float64Array.from(L), xr = Float64Array.from(subset, i => rt[i]), xa = Float64Array.from(rt);
      const has = Array.from(xa, v => v === v && v > 0);
      const Lr = Float64Array.from(L);
      normCurve(R, Lr, nR, n, m, 0.1, xr, xa);
      const mr = medianratio(Float64Array.from(subset.flatMap(i => Array.from({ length: m }, (_, j) => Lin[i * m + j]))), nR, m);
      for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) L[i * m + j] = has[i] ? Lr[i * m + j] : Lin[i * m + j] - mr[j];
      if (method === "rt_loess") {
        const R2 = new Float64Array(nR * m); subset.forEach((i, k) => { for (let j = 0; j < m; j++) R2[k * m + j] = L[i * m + j]; });
        normCurve(R2, L, nR, n, m, 0.4);
      }
      off = colOff(L0, L, n, m);
    } else if (method === "rlr") {
      const L0 = Float64Array.from(L), o = medianratio(R, nR, m);
      for (let x = 0; x < nR * m; x++) R[x] -= o[x % m]; for (let x = 0; x < n * m; x++) L[x] -= o[x % m];
      const r = refProfile(R, nR, m);
      for (let j = 0; j < m; j++) { const xs = [], ys = []; for (let i = 0; i < nR; i++) { const v = R[i * m + j]; if (v === v && r[i] === r[i]) { xs.push(r[i]); ys.push(v); } }
        const { a, b } = rlmHuber(xs, ys); for (let i = 0; i < n; i++) L[i * m + j] = (L[i * m + j] - a) / b; }
      off = colOff(L0, L, n, m);
    } else if (method === "quantile") { const L0 = Float64Array.from(L); quantileNorm(R, L, nR, n, m); off = colOff(L0, L, n, m); }
    return { L, off };
  }
  function colOff(L0, L, n, m) { const o = []; for (let j = 0; j < m; j++) { const d = []; for (let i = 0; i < n; i++) { const a = L0[i * m + j], b = L[i * m + j]; if (a === a && b === b) d.push(a - b); } o.push(med(d)); } return o; }

  /* ---------- imputation ---------- */
  function dukeBins(F, n, m, cols) {   // from the filtered (unnormalized) log2 table, per group: 20 intensity bins with mean sd
    const avg = new Float64Array(n), sd = new Float64Array(n);
    for (let i = 0; i < n; i++) { let s = 0, k = 0; for (const j of cols) { const v = F[i * m + j]; if (v === v) { s += v; k++; } } avg[i] = k ? s / k : NaN;
      // app quirk kept on purpose: its sd() runs after the row average was added as a column, so the sd is over the k values plus
      // their mean = sqrt(SS / k), and a row with one value has sd 0 (Shiny_Data.R impute_meta_data_bg)
      if (k >= 1) { const mu = s / k; let ss = 0; for (const j of cols) { const v = F[i * m + j]; if (v === v) ss += (v - mu) ** 2; } sd[i] = Math.sqrt(ss / k); } else sd[i] = NaN; }
    const bin = ntile(Array.from(avg), 20), bins = Array.from({ length: 20 }, () => ({ min: Infinity, max: -Infinity, s: 0, k: 0 }));
    for (let i = 0; i < n; i++) if (bin[i] && sd[i] === sd[i]) { const b = bins[bin[i] - 1]; b.min = Math.min(b.min, avg[i]); b.max = Math.max(b.max, avg[i]); b.s += sd[i]; b.k++; }
    const B = bins.filter(b => b.k).map(b => ({ min: b.min, max: b.max, sd: b.s / b.k }));
    for (let k = 0; k < B.length; k++) { B[k].max = k + 1 < B.length ? B[k + 1].min : 100; B[k].min2 = k === 0 ? 0 : B[k].min; }
    return B;
  }
  function impute(p, L, F, n, m, groups) {
    const out = Float64Array.from(L), imp = new Uint8Array(n * m);
    const method = p.method;
    if (method === "none") return { L: out, imp };
    let rand = null;
    const needTable = method === "duke" || method === "bottomx";
    if (needTable) { const g = RRng(123); rand = new Float64Array(n * m); for (let j = 0; j < m; j++) for (let i = 0; i < n; i++) rand[i * m + j] = g.runif(-1, 1); }   // column-major fill
    const fill = (x, v) => { out[x] = v; imp[x] = 1; };
    if (method === "duke") {
      for (const g of groups) {
        if (g.cols.length < 2) continue;
        const B = dukeBins(F, n, m, g.cols), maxMiss = g.cols.length * (100 - p.missCut) / 100;
        for (let i = 0; i < n; i++) {
          let s = 0, k = 0, na = 0; for (const j of g.cols) { const v = out[i * m + j]; if (v === v) { s += v; k++; } else na++; }
          if (!na || na > maxMiss || !k) continue;
          const av = s / k, b = B.find(b => b.min2 <= av && av <= b.max) || B[B.length - 1];
          for (const j of g.cols) if (!(out[i * m + j] === out[i * m + j])) fill(i * m + j, av + rand[i * m + j] * b.sd);
        }
      }
    }
    if (method === "duke" || method === "bottomx") {
      const D = []; for (let x = 0; x < n * m; x++) { const v = out[x]; if (v === v && v > 0 && !imp[x]) D.push(v); }
      // ntile(D, 100) over all values > 0 (the duke values included, as in the app)
      const all = []; for (let x = 0; x < n * m; x++) { const v = out[x]; if (v === v && v > 0) all.push(v); }
      const bin = ntile(all, 100); let lo = Infinity, hi = -Infinity;
      all.forEach((v, k) => { if (bin[k] === 1) lo = Math.min(lo, v); if (bin[k] === p.bottomX) hi = Math.max(hi, v); });
      for (let x = 0; x < n * m; x++) if (!(out[x] === out[x])) fill(x, lo + Math.abs(rand[x]) * (hi - lo));
    } else if (method === "perseus") {
      const g = RRng(123);
      for (let j = 0; j < m; j++) { const o = []; for (let i = 0; i < n; i++) { const v = out[i * m + j]; if (v === v) o.push(v); }
        const mu = o.reduce((a, b) => a + b, 0) / o.length, sd = Math.sqrt(o.reduce((a, b) => a + (b - mu) ** 2, 0) / (o.length - 1));
        for (let i = 0; i < n; i++) if (!(out[i * m + j] === out[i * m + j])) fill(i * m + j, g.rnorm(mu - p.shift * sd, p.width * sd)); }
    } else if (method === "minprob") {
      const g = RRng(123), sds = [];
      for (let i = 0; i < n; i++) { const v = []; for (let j = 0; j < m; j++) { const x = out[i * m + j]; if (x === x) v.push(x); }
        if (v.length > m / 2 && v.length > 1) { const mu = v.reduce((a, b) => a + b, 0) / v.length; sds.push(Math.sqrt(v.reduce((a, b) => a + (b - mu) ** 2, 0) / (v.length - 1))); } }
      const sd = med(sds);
      for (let j = 0; j < m; j++) { const c = []; for (let i = 0; i < n; i++) { const v = out[i * m + j]; if (v === v) c.push(v); } c.sort((a, b) => a - b); const mn = q7(c, 0.01);
        for (let i = 0; i < n; i++) { const d = g.rnorm(mn, sd); if (!(out[i * m + j] === out[i * m + j])) fill(i * m + j, d); } }
    } else if (method === "qrilc") {   // QRILC: quantile regression fit of the left-censored normal; draws by inversion (R uses a Gibbs sampler)
      const g = RRng(123);
      for (let j = 0; j < m; j++) {
        const c = []; for (let i = 0; i < n; i++) { const v = out[i * m + j]; if (v === v) c.push(v); } c.sort((a, b) => a - b);
        const pm = 1 - c.length / n; if (pm <= 0) continue;
        const qs = [], zs = [], step = (0.99 - pm) / 99;
        for (let k = 0; k < 100; k++) { qs.push(q7(c, 0.001 + 0.01 * k)); zs.push(qnorm(pm + 0.001 + step * k)); }
        const mz = zs.reduce((a, b) => a + b, 0) / 100, mq = qs.reduce((a, b) => a + b, 0) / 100;
        let sxy = 0, sxx = 0; for (let k = 0; k < 100; k++) { sxy += (zs[k] - mz) * (qs[k] - mq); sxx += (zs[k] - mz) ** 2; }
        const sig = sxy / sxx, mu = mq - sig * mz, up = mu + sig * qnorm(pm + 0.001), sdE = Math.sqrt(Math.abs(sig)), pu = pnorm((up - mu) / sdE);
        for (let i = 0; i < n; i++) if (!(out[i * m + j] === out[i * m + j])) fill(i * m + j, mu + sdE * qnorm(Math.max(1e-12, g.unif() * pu)));
      }
    }
    return { L: out, imp };
  }

  /* ---------- rollup ---------- */
  function medpolish(X, r, c, maxiter = 10, eps = 0.01) {   // Tukey median polish (R stats::medpolish, na.rm)
    const z = Float64Array.from(X), re = new Float64Array(r), ce = new Float64Array(c); let t = 0, old = 0;
    for (let it = 0; it < maxiter; it++) {
      for (let i = 0; i < r; i++) { const row = []; for (let j = 0; j < c; j++) if (z[i * c + j] === z[i * c + j]) row.push(z[i * c + j]); const d = row.length ? med(row) : 0; for (let j = 0; j < c; j++) z[i * c + j] -= d; re[i] += d; }
      const dr = med(Array.from(ce)); for (let j = 0; j < c; j++) ce[j] -= dr; t += dr;
      for (let j = 0; j < c; j++) { const col = []; for (let i = 0; i < r; i++) if (z[i * c + j] === z[i * c + j]) col.push(z[i * c + j]); const d = col.length ? med(col) : 0; for (let i = 0; i < r; i++) z[i * c + j] -= d; ce[j] += d; }
      const dc = med(Array.from(re)); for (let i = 0; i < r; i++) re[i] -= dc; t += dc;
      let s = 0; for (const v of z) if (v === v) s += Math.abs(v);
      if (it && Math.abs(s - old) < eps * s) break; old = s;
    }
    return { overall: t, col: ce, res: z };
  }
  function maxlfq(X, r, c) {   // iq::maxLFQ reference: pairwise median log ratios, least squares per connected component
    const out = new Float64Array(c).fill(NaN);
    if (r === 1) { for (let j = 0; j < c; j++) out[j] = X[j]; return out; }
    const has = j => { for (let i = 0; i < r; i++) if (X[i * c + j] === X[i * c + j]) return true; return false; };
    const comp = new Int32Array(c).fill(-1); let nc = 0;
    for (let j = 0; j < c; j++) { if (comp[j] >= 0 || !has(j)) continue; const stack = [j]; comp[j] = nc;
      while (stack.length) { const a = stack.pop(); for (let i = 0; i < r; i++) if (X[i * c + a] === X[i * c + a]) for (let b = 0; b < c; b++) if (comp[b] < 0 && X[i * c + b] === X[i * c + b]) { comp[b] = nc; stack.push(b); } }
      nc++; }
    for (let k = 0; k < nc; k++) {
      const S = []; for (let j = 0; j < c; j++) if (comp[j] === k) S.push(j);
      if (S.length === 1) { const v = []; for (let i = 0; i < r; i++) if (X[i * c + S[0]] === X[i * c + S[0]]) v.push(X[i * c + S[0]]); out[S[0]] = med(v); continue; }
      const N = S.length, A = Array.from({ length: N + 1 }, () => new Float64Array(N + 2));
      for (let a = 0; a < N; a++) for (let b = a + 1; b < N; b++) {
        const d = []; for (let i = 0; i < r; i++) { const x = X[i * c + S[a]], y = X[i * c + S[b]]; if (x === x && y === y) d.push(y - x); }
        if (!d.length) continue; const rij = med(d);
        A[a][a] += 2; A[b][b] += 2; A[a][b] -= 2; A[b][a] -= 2; A[a][N + 1] -= 2 * rij; A[b][N + 1] += 2 * rij;
      }
      let tot = 0, cnt = 0; for (const j of S) for (let i = 0; i < r; i++) { const v = X[i * c + j]; if (v === v) { tot += v; cnt++; } }
      for (let a = 0; a < N; a++) { A[a][N] = 1; A[N][a] = 1; } A[N][N + 1] = N * tot / cnt;
      const w = solve(A, N + 1); S.forEach((j, a) => out[j] = w[a]);
    }
    return out;
  }
  function solve(A, n) {   // Gaussian elimination with partial pivoting on augmented [n][n+1]
    for (let k = 0; k < n; k++) {
      let p = k; for (let i = k + 1; i < n; i++) if (Math.abs(A[i][k]) > Math.abs(A[p][k])) p = i;
      [A[k], A[p]] = [A[p], A[k]]; const d = A[k][k]; if (Math.abs(d) < 1e-14) continue;
      for (let i = 0; i < n; i++) if (i !== k) { const f = A[i][k] / d; if (f) for (let j = k; j <= n; j++) A[i][j] -= f * A[k][j]; }
    }
    return Array.from({ length: n }, (_, i) => Math.abs(A[i][i]) < 1e-14 ? NaN : A[i][n] / A[i][i]);
  }
  function rollup(p, L, n, m, prot, nProt) {
    const by = Array.from({ length: nProt }, () => []); for (let i = 0; i < n; i++) by[prot[i]].push(i);
    const rows = [], M = [], np = [];
    for (let k = 0; k < nProt; k++) {
      const ids = by[k]; if (!ids.length) continue;
      const r = ids.length, X = new Float64Array(r * m); ids.forEach((i, a) => { for (let j = 0; j < m; j++) X[a * m + j] = L[i * m + j]; });
      let v = new Float64Array(m).fill(NaN);
      if (p.method === "sum" || p.maxlfqScale) { for (let j = 0; j < m; j++) { let s = 0, any = false; for (let a = 0; a < r; a++) { const x = X[a * m + j]; if (x === x) { s += 2 ** x; any = true; } } v[j] = any ? Math.log2(s) : NaN; } }
      if (p.method === "maxlfq") {
        const ml = maxlfq(X, r, m);
        if (p.maxlfqScale) { const mean = a => { let s = 0, k2 = 0; for (const x of a) if (x === x) { s += 2 ** x; k2++; } return k2 ? s / k2 : NaN; }; const f = Math.log2(mean(v) / mean(ml)); v = ml.map(x => x + f); } else v = ml;
      } else if (p.method === "topn") {
        const mean = a => { let s = 0, k2 = 0; for (let j = 0; j < m; j++) { const x = X[a * m + j]; if (x === x) { s += x; k2++; } } return k2 ? s / k2 : -Infinity; };
        const top = Array.from({ length: r }, (_, a) => a).sort((a, b) => mean(b) - mean(a)).slice(0, p.topn);
        for (let j = 0; j < m; j++) { let s = 0, k2 = 0; for (const a of top) { const x = X[a * m + j]; if (x === x) { s += x; k2++; } } v[j] = k2 ? s / k2 : NaN; }
      } else if (p.method === "medpolish") {
        if (r === 1) v = X.slice(0, m); else { const mp = medpolish(X, r, m); for (let j = 0; j < m; j++) { let any = false; for (let a = 0; a < r; a++) if (X[a * m + j] === X[a * m + j]) any = true; v[j] = any ? mp.overall + mp.col[j] : NaN; } }
      }
      rows.push(k); np.push(r); for (let j = 0; j < m; j++) M.push(v[j]);
    }
    return { rows: Int32Array.from(rows), M: Float32Array.from(M), np: Int32Array.from(np) };
  }

  /* ---------- noise + filters ---------- */
  function noiseInflection(Q, n, m) {
    const vec = []; for (let x = 0; x < n * m; x++) { const v = Q[x]; if (v === v && v > 1) vec.push(v); }
    vec.sort((a, b) => b - a); const v2 = []; for (let k = 0; k < vec.length; k += 100) v2.push(Math.log2(vec[k]));
    let r = v2.length, mStart = 0, noise = NaN, broke = false;
    for (let i = 1; i <= 100; i++) {
      if (r - 20 < 1) break;
      const mm = (v2[r - 1] - v2[r - 21]) / 20 * 1000, ch = i > 1 ? mStart / mm : 0;
      r -= 10; noise = v2[r - 1];
      if (ch > 10) { broke = true; break; }
      if (i === 1) mStart = mm;
    }
    if (!broke && v2.length > 1000) noise = v2[v2.length - 1001];
    return Math.round(2 ** noise * 100) / 100;
  }
  function filter(p, Q, n, m, groups, flags, prot) {
    const steps = [];
    let X = Float64Array.from(Q); for (let x = 0; x < n * m; x++) if (!(X[x] > 0)) X[x] = NaN;
    let noiseCut = 0, noiseAuto = null;
    if (p.noise !== "none") { noiseAuto = noiseInflection(X, n, m); noiseCut = p.noise === "dynamic" ? noiseAuto : p.noiseValue;
      let k = 0; for (let x = 0; x < n * m; x++) if (X[x] < noiseCut) { X[x] = NaN; k++; } steps.push({ name: `Noise below ${noiseCut.toFixed(0)}`, cells: k }); }
    let keep = []; for (let i = 0; i < n; i++) keep.push(i);
    const cnt = i => { let c = 0; for (let j = 0; j < m; j++) if (X[i * m + j] === X[i * m + j]) c++; return c; };
    const step = (name, test) => { const before = keep.length; keep = keep.filter(test); steps.push({ name, removed: before - keep.length, left: keep.length }); };
    steps.push({ name: "Precursors in the report (after the q-value cutoff)", left: keep.filter(i => cnt(i) > 0).length });
    if (p.dropContam) step("Contaminants removed", i => !flags[i]);
    const minOn = p.minOn !== false, groupOn = p.groupOn !== false;   // switchable (2026-12-09); settings saved before have them on
    if (minOn) step(`Measured in at least ${p.minAll} samples`, i => cnt(i) >= p.minAll);
    if (groupOn) step(`Measured in at least ${p.groupPct}% of one group`, i => groups.some(g => g.cols.filter(j => X[i * m + j] === X[i * m + j]).length / g.cols.length >= p.groupPct / 100));
    let misCut = null, misFlag = 0;
    if (p.misaligned) {
      let s = 0, s2 = 0, k = 0; for (let x = 0; x < n * m; x++) { const v = X[x]; if (v === v) { const l = Math.log2(v); s += l; s2 += l * l; k++; } }
      const mu = s / k, sd = Math.sqrt((s2 - k * mu * mu) / (k - 1)); misCut = Math.trunc(2 ** (mu + p.misSD * sd));
      const flagged = i => groups.some(g => { let na = 0, sum = 0, c = 0; for (const j of g.cols) { const v = X[i * m + j]; if (v === v) { sum += v; c++; } else na++; }
        const pct = 100 * na / g.cols.length; return pct > p.misCut && pct < 100 && sum / c >= misCut; });
      step(`Misaligned (a group > ${p.misCut}% missing but intense)`, i => !flagged(i));
      if (minOn) step(`Measured in at least ${p.minAll} samples (again)`, i => cnt(i) >= p.minAll);
    }
    if (p.cv) { const g = groups.find(g => g.name === p.cvGroup); if (g) step(`${g.name} CV below ${p.cvMax}%`, i => { const v = g.cols.map(j => X[i * m + j]).filter(x => x === x); if (v.length < 2) return true;
      const mu = v.reduce((a, b) => a + b, 0) / v.length, sd = Math.sqrt(v.reduce((a, b) => a + (b - mu) ** 2, 0) / (v.length - 1)); return 100 * sd / mu < p.cvMax; }); }
    if (p.quality) {   // app precursor quality (Shiny_Filter.R precursor_quality): per protein, a precursor whose share of the protein varies too much
      const bad = new Set(), byP = new Map();
      for (const i of keep) { const k = prot[i]; if (!byP.has(k)) byP.set(k, []); byP.get(k).push(i); }
      for (const ids of byP.values()) {
        if (ids.length < 3) continue;
        let rows = ids.map(i => { const v = new Float64Array(m); let s = 0, c = 0; for (let j = 0; j < m; j++) { const x = X[i * m + j]; v[j] = x === x && x >= p.qualMin ? x : NaN; if (v[j] === v[j]) { s += v[j]; c++; } } return { i, v, avg: c ? s / c : NaN }; })
          .filter(r => r.avg === r.avg).sort((a, b) => b.avg - a.avg);   // R order() is stable: ties keep input order
        if (rows.length < 3) continue;
        const total = rows.length;
        for (let t = 0; t < total && rows.length; t++) {
          if (rows[0].avg < p.qualIntensity) break;
          const first = rows[0].v; let nn = 0; for (let j = 0; j < m; j++) if (first[j] === first[j]) nn++;
          if (nn >= 3) {
            const sums = new Float64Array(m); for (const r of rows) for (let j = 0; j < m; j++) if (r.v[j] === r.v[j]) sums[j] += r.v[j];
            const ratio = []; for (let j = 0; j < m; j++) if (first[j] === first[j]) ratio.push(first[j] / sums[j]);
            const mu = ratio.reduce((a, b) => a + b, 0) / ratio.length, sd = Math.sqrt(ratio.reduce((a, b) => a + (b - mu) ** 2, 0) / (ratio.length - 1));
            if (sd / mu * 100 > p.qualSD) bad.add(rows[0].i);
          }
          rows = rows.slice(1);
        }
      }
      step(`Precursor quality (share of its protein varies > ${p.qualSD}%)`, i => !bad.has(i));
    }
    if (p.spqcRatio) {   // app SPQC ratio: SPQC mean far from the mean of the other samples
      const sq = groups.filter(g => g.spqc).flatMap(g => g.cols), ot = groups.filter(g => !g.spqc).flatMap(g => g.cols);
      const mean = (i, cols) => { let s = 0, c = 0; for (const j of cols) { const v = X[i * m + j]; if (v === v) { s += v; c++; } } return c ? s / c : NaN; };
      if (sq.length) step(`SPQC within ${p.spqcAcc}% of the sample mean`, i => { const a = mean(i, sq), b = mean(i, ot), acc = a / b * 100;
        return !(a > p.spqcIntensity && (acc > 100 + p.spqcAcc || acc < 100 - p.spqcAcc)); });
    }
    return { X, keep: Int32Array.from(keep), steps, noiseCut, noiseAuto, misCut };
  }

  /* ---------- stats on the protein table ---------- */
  // test: per row of the protein table's index (P), 1 = tested; phospho files test only the phosphopeptides (DPDP's PTM rule)
  function stats(p, prot, meas, m, groups, cp = { num: [p.num], den: [p.den] }, test = null) {   // cp: one comparison; several groups on a side are pooled
    const nn = [].concat(cp.num), dn = [].concat(cp.den), GN = groups.filter(g => nn.includes(g.name)), GD = groups.filter(g => dn.includes(g.name));
    if (!GN.length || !GD.length || nn.some(x => dn.includes(x))) return null;
    const gN = { name: GN.map(g => g.name).join("+"), cols: GN.flatMap(g => g.cols) }, gD = { name: GD.map(g => g.name).join("+"), cols: GD.flatMap(g => g.cols) };
    const nr = prot.rows.length, A = [], B = [], mf = new Float64Array(nr), fc = new Float64Array(nr), cvN = new Float64Array(nr), cvD = new Float64Array(nr);
    const lin = (cols, i) => cols.map(j => prot.M[i * m + j]).filter(v => v === v).map(v => 2 ** v);
    const cv = a => { if (a.length < 2) return NaN; const mu = a.reduce((x, y) => x + y, 0) / a.length; return 100 * Math.sqrt(a.reduce((x, y) => x + (y - mu) ** 2, 0) / (a.length - 1)) / mu; };
    for (let i = 0; i < nr; i++) {
      A.push(gD.cols.map(j => prot.M[i * m + j])); B.push(gN.cols.map(j => prot.M[i * m + j]));
      const a = lin(gD.cols, i), b = lin(gN.cols, i), ratio = (b.reduce((x, y) => x + y, 0) / b.length) / (a.reduce((x, y) => x + y, 0) / a.length);
      fc[i] = ratio >= 1 ? ratio : -1 / ratio; cvN[i] = cv(b); cvD[i] = cv(a);
      const fr = cols => cols.reduce((s, j) => s + (meas[i * m + j] ? 1 : 0), 0) / cols.length; mf[i] = Math.max(fr(gN.cols), fr(gD.cols));
    }
    // dpcDE (limpa) on saved DPC-Quant results: values, standard errors, measured flags (= limpa's n.observations > 0); limpa.js is on the page only
    const dpc = p.test === "dpcde" && prot.se && typeof LIMPA !== "undefined", test_ = dpc ? "dpcde" : p.test === "welch" ? "welch" : "moderated";
    let pv;
    if (dpc) {
      const cols = [...gD.cols, ...gN.cols], g = cols.map((_, k) => k < gD.cols.length ? 0 : 1), E = [], SE = [], NO = [];
      for (let i = 0; i < nr; i++) { E.push(cols.map(j => prot.M[i * m + j])); SE.push(cols.map(j => prot.se[i * m + j])); NO.push(cols.map(j => meas[i * m + j])); }
      pv = Array.from(LIMPA.dpcDE(E, SE, NO, g).p);
    } else if (test_ === "moderated" && typeof LIMPA !== "undefined") {   // limma lmFit + eBayes as R (limpa.js)
      const g = [...gD.cols.map(() => 0), ...gN.cols.map(() => 1)];
      pv = Array.from(LIMPA.moderated(A.map((a, i) => a.concat(B[i])), g).p);
    } else pv = QT.tests(A, B, test_).map(x => x.p);   // dpcDE without standard errors: moderated t, as the engine
    if (test) for (let i = 0; i < nr; i++) if (!test[prot.rows[i]]) pv[i] = NaN;   // adj p over the tested rows only
    const padj = QT.bh(pv);
    let up = 0, down = 0, upA = 0, downA = 0; const call = new Int8Array(nr), keepMF = new Uint8Array(nr);
    for (let i = 0; i < nr; i++) {
      keepMF[i] = mf[i] >= p.mf && (!test || test[prot.rows[i]]) ? 1 : 0; if (!keepMF[i]) continue;
      const pp = p.adj ? padj[i] : pv[i];
      if (pp <= p.p && fc[i] >= p.fc) { call[i] = 1; up++; } else if (pp <= p.p && fc[i] <= -p.fc) { call[i] = -1; down++; }
      if (padj[i] <= p.p && Math.abs(fc[i]) >= p.fc) { if (fc[i] > 0) upA++; else downA++; }
    }
    return { num: gN.name, den: gD.name, test: test_, fc, p: Float64Array.from(pv), padj: Float64Array.from(padj), mf, keepMF, call, up, down, upA, downA, cvN, cvD, tested: keepMF.reduce((a, b) => a + b, 0) };
  }

  /* ---------- the whole chain ---------- */
  const cache = {};   // a few entries per stage: re-run a stage only when its own or an earlier stage's settings change (A/B flips stay instant)
  function cached(stage, key, fn) {
    const c = cache[stage] || (cache[stage] = []), hit = c.find(e => e.key === key);
    if (hit) { c.splice(c.indexOf(hit), 1); c.unshift(hit); return hit.val; }
    const val = fn(); c.unshift({ key, val }); if (c.length > 3) c.pop(); return val;
  }
  function run(inp, P) {
    const t = { }, T = () => performance.now(); let t0 = T();
    const { n, m, groups } = inp;
    const kF = JSON.stringify([inp.version, P.filter]), kN = kF + JSON.stringify(P.norm) + (P.impute.method === "none" ? "" : "");
    const FF = cached("filter", kF, () => {
      const F = filter(P.filter, inp.Q, n, m, groups, inp.contam, inp.prot), keep = F.keep, nk = keep.length;
      const Lf = new Float64Array(nk * m); keep.forEach((i, k) => { for (let j = 0; j < m; j++) { const v = F.X[i * m + j]; Lf[k * m + j] = v === v ? Math.log2(v) : NaN; } });
      return { F, keep, nk, Lf };
    });
    const { F, keep, nk, Lf } = FF;
    t.filter = T() - t0; t0 = T();
    const ns = inp.normSubsets[P.norm.subset];   // undefined = all rows
    const subset = []; keep.forEach((i, k) => { if (!ns || ns[i]) subset.push(k); });
    const N = cached("norm", kN, () => normalize(P.norm.method, Lf, nk, m, subset.length >= 20 ? subset : Array.from({ length: nk }, (_, k) => k), Float64Array.from(keep, i => inp.rt[i])));
    t.norm = T() - t0; t0 = T();
    const kI = kN + JSON.stringify(P.impute), kR = kI + JSON.stringify(P.rollup);
    const IT = cached("impute", kI, () => {
      return { I: impute(P.impute, N.L, Lf, nk, m, groups) };
    });
    const { I } = IT;
    t.impute = T() - t0; t0 = T();
    const RR = cached("rollup", kR, () => {
      const protK = Int32Array.from(keep, i => inp.prot[i]);
      const R = rollup(P.rollup, I.L, nk, m, protK, inp.nProt);
      // measured (not imputed) per protein and sample: any measured precursor
      const meas = new Uint8Array(R.rows.length * m), pos = new Int32Array(inp.nProt).fill(-1); R.rows.forEach((k, r) => pos[k] = r);
      for (let k = 0; k < nk; k++) { const r = pos[protK[k]]; for (let j = 0; j < m; j++) if (Lf[k * m + j] === Lf[k * m + j]) meas[r * m + j] = 1; }
      return { R, meas };
    });
    const { R, meas } = RR;
    t.rollup = T() - t0; t0 = T();
    const ng = groups.filter(g => !g.spqc), S = stats(P.stats, R, meas, m, ng, undefined, inp.test || null);
    const CS = (P.stats.comps || []).map(cp => stats(P.stats, R, meas, m, ng, cp, inp.test || null));
    t.stats = T() - t0;
    // copies only: the worker transfers these buffers, the cache keeps its own
    return { keep: Int32Array.from(keep), steps: F.steps, noiseCut: F.noiseCut, noiseAuto: F.noiseAuto, misCut: F.misCut, Lf: Float32Array.from(Lf), Ln: Float32Array.from(N.L),
      Li: Float32Array.from(I.L), imp: Uint8Array.from(I.imp), off: N.off, tmm: N.tmm || null, tmmIn: true, nSubset: subset.length,
      prot: { rows: Int32Array.from(R.rows), M: Float32Array.from(R.M), np: Int32Array.from(R.np) }, meas: Uint8Array.from(meas), stats: S, comps: CS, t };
  }
  return { run, stats, dukeBins, RRng, qnorm, clowess, lowessFn, tmmFactors, medpolish, maxlfq, ntile, noiseInflection, normalize, impute, rollup, filter };
})();
