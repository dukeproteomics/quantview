/* QuantView numeric helpers (all in the browser). Matrices are Float32Array, row-major [feature][sample], NaN = missing. */
const QS = (() => {
  const finite = a => { const o = []; for (const v of a) if (v === v) o.push(v); return o; };
  const sortNum = a => Float64Array.from(a).sort();
  function quantile(sorted, p) {
    const n = sorted.length; if (!n) return NaN;
    const h = (n - 1) * p, lo = Math.floor(h), hi = Math.ceil(h);
    return sorted[lo] + (h - lo) * (sorted[hi] - sorted[lo]);
  }
  const median = a => quantile(sortNum(finite(a)), 0.5);
  function mean(a) { let s = 0, n = 0; for (const v of a) if (v === v) { s += v; n++; } return n ? s / n : NaN; }
  function sd(a) {
    const m = mean(a); let s = 0, n = 0; for (const v of a) if (v === v) { s += (v - m) ** 2; n++; }
    return n > 1 ? Math.sqrt(s / (n - 1)) : NaN;
  }
  function boxStats(a) {
    const s = sortNum(finite(a)); if (!s.length) return null;
    const q1 = quantile(s, .25), q2 = quantile(s, .5), q3 = quantile(s, .75), iqr = q3 - q1;
    let lo = s[0], hi = s[s.length - 1];
    for (const v of s) if (v >= q1 - 1.5 * iqr) { lo = v; break; }
    for (let i = s.length - 1; i >= 0; i--) if (s[i] <= q3 + 1.5 * iqr) { hi = s[i]; break; }
    return { q1, q2, q3, lo, hi, min: s[0], max: s[s.length - 1], n: s.length };
  }
  function col(M, m, j) { const n = M.length / m, o = new Float32Array(n); for (let i = 0; i < n; i++) o[i] = M[i * m + j]; return o; }
  function pearson(x, y) {
    let n = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
    for (let i = 0; i < x.length; i++) {
      const a = x[i], b = y[i]; if (a !== a || b !== b) continue;
      n++; sx += a; sy += b; sxx += a * a; syy += b * b; sxy += a * b;
    }
    if (n < 3) return { r: NaN, n };
    const cov = sxy - sx * sy / n, vx = sxx - sx * sx / n, vy = syy - sy * sy / n;
    return { r: cov / Math.sqrt(vx * vy), n };
  }
  /* symmetric eigen-decomposition (Jacobi): returns {values (desc), vectors[k] (column k)} */
  function eigSym(A) {
    const n = A.length, a = A.map(r => r.slice()), v = A.map((r, i) => r.map((_, j) => +(i === j)));
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i][j] ** 2;
      if (off < 1e-22) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
        if (Math.abs(a[p][q]) < 1e-30) continue;
        const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
        const c = 1 / Math.sqrt(t * t + 1), s = t * c;
        for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
        for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
        for (let k = 0; k < n; k++) { const x = v[k][p], y = v[k][q]; v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
      }
    }
    const idx = a.map((_, i) => i).sort((i, j) => a[j][j] - a[i][i]);
    return { values: idx.map(i => a[i][i]), vectors: idx.map(i => v.map(r => r[i])) };
  }
  /* PCA of samples on features measured in every sample (cols = chosen sample indexes). Dual form: m x m Gram matrix. */
  function pca(M, m, cols) {
    const n = M.length / m, k = cols.length, rows = [];
    for (let i = 0; i < n; i++) { let ok = true; for (const j of cols) if (M[i * m + j] !== M[i * m + j]) { ok = false; break; } if (ok) rows.push(i); }
    if (rows.length < 3 || k < 3) return null;
    const G = Array.from({ length: k }, () => new Array(k).fill(0)), x = new Float64Array(k);
    for (const i of rows) {
      let mu = 0; for (let a = 0; a < k; a++) { x[a] = M[i * m + cols[a]]; mu += x[a]; } mu /= k;
      for (let a = 0; a < k; a++) x[a] -= mu;
      for (let a = 0; a < k; a++) for (let b = a; b < k; b++) G[a][b] += x[a] * x[b];
    }
    for (let a = 0; a < k; a++) for (let b = 0; b < a; b++) G[a][b] = G[b][a];
    const e = eigSym(G), tot = e.values.reduce((s, v) => s + Math.max(v, 0), 0);
    const scores = cols.map((_, a) => e.vectors.slice(0, Math.min(k, 6)).map((vec, c) => vec[a] * Math.sqrt(Math.max(e.values[c], 0))));
    const loadings = (c, top) => {   // feature loadings for PC c: x . v / sqrt(lambda)
      const vec = e.vectors[c], lam = Math.sqrt(Math.max(e.values[c], 1e-12)), out = [];
      for (const i of rows) {
        let mu = 0; for (let a = 0; a < k; a++) mu += M[i * m + cols[a]]; mu /= k;
        let s = 0; for (let a = 0; a < k; a++) s += (M[i * m + cols[a]] - mu) * vec[a];
        out.push([i, s / lam]);
      }
      return out.sort((p, q) => Math.abs(q[1]) - Math.abs(p[1])).slice(0, top);
    };
    return { scores, var: e.values.map(v => Math.max(v, 0) / tot), nfeat: rows.length, loadings };
  }
  /* running median of y over x (sorted by x), window = fraction of points */
  function runningMedian(xs, ys, nOut = 40) {
    const idx = xs.map((_, i) => i).filter(i => xs[i] === xs[i] && ys[i] === ys[i]).sort((a, b) => xs[a] - xs[b]);
    if (idx.length < 20) return [];
    const out = [], w = Math.max(10, Math.floor(idx.length / nOut));
    for (let s = 0; s + w <= idx.length; s += Math.max(1, Math.floor(w / 2))) {
      const chunk = idx.slice(s, s + w), yy = sortNum(chunk.map(i => ys[i]));
      out.push([median(chunk.map(i => xs[i])), quantile(yy, .5), quantile(yy, .25), quantile(yy, .75)]);
    }
    return out;
  }
  function density(vals, lo, hi, nb = 80) {   // Gaussian KDE on a grid (Silverman bandwidth)
    const v = finite(vals); if (v.length < 2) return [];
    const s = sd(v), bw = 1.06 * s * Math.pow(v.length, -0.2) || 0.2, h = new Float64Array(nb), step = (hi - lo) / (nb - 1);
    const hist = new Float64Array(nb * 4), hs = (hi - lo) / (nb * 4 - 1);   // bin first, then smooth: fast for 100k points
    for (const x of v) { const b = Math.round((x - lo) / hs); if (b >= 0 && b < hist.length) hist[b]++; }
    for (let g = 0; g < nb; g++) {
      const gx = lo + g * step; let s2 = 0;
      for (let b = 0; b < hist.length; b++) if (hist[b]) { const d = (lo + b * hs - gx) / bw; if (d > -4 && d < 4) s2 += hist[b] * Math.exp(-.5 * d * d); }
      h[g] = s2 / (v.length * bw * Math.sqrt(2 * Math.PI));
    }
    return Array.from(h, (y, g) => [lo + g * step, y]);
  }
  return { finite, sortNum, quantile, median, mean, sd, boxStats, col, pearson, eigSym, pca, runningMedian, density };
})();

/* ---- tests: Student / Welch t, limma-style moderated t (empirical Bayes, fitFDist), Benjamini-Hochberg ---- */
const QT = (() => {
  function lgamma(x) {   // Lanczos
    const g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
      12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1; let a = c[0]; const t = x + g + 0.5; for (let i = 1; i < 9; i++) a += c[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }
  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300; let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function ibeta(x, a, b) {   // regularized incomplete beta I_x(a, b)
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function erfc(x) {   // for df = Inf
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? r : 2 - r;
  }
  const pt2 = (t, df) => !isFinite(df) ? erfc(Math.abs(t) / Math.SQRT2) : ibeta(df / (df + t * t), df / 2, 0.5);   // two-sided p
  function digamma(x) { let r = 0; while (x < 6) { r -= 1 / x; x++; } const f = 1 / (x * x);
    return r + Math.log(x) - 0.5 / x - f * (1 / 12 - f * (1 / 120 - f * (1 / 252 - f * (1 / 240 - f / 132)))); }
  function trigamma(x) { let r = 0; while (x < 6) { r += 1 / (x * x); x++; } const f = 1 / (x * x);
    return r + 1 / x + f / 2 + f / x * (1 / 6 - f * (1 / 30 - f * (1 / 42 - f / 30))); }
  function tetragamma(x) { let r = 0; while (x < 6) { r -= 2 / (x * x * x); x++; } const f = 1 / (x * x);
    return r - f - f / x - f * f * (0.5 - f * (1 / 6 - f * (1 / 6 - f * 0.3))); }
  function trigammaInverse(y) {   // as limma
    if (y > 1e7) return 1 / Math.sqrt(y); if (y < 1e-6) return 1 / y;
    let x = 0.5 + 1 / y;
    for (let i = 0; i < 50; i++) { const tri = trigamma(x), dif = tri * (1 - tri / y) / tetragamma(x); x += dif; if (-dif / x < 1e-8) break; }
    return x;
  }
  /* limma fitFDist without covariate: prior df d0 and prior variance s0^2 from sample variances s2 with df d */
  function fitFDist(s2, d) {
    const ok = s2.map((v, i) => [v, d[i]]).filter(([v, k]) => v > 1e-12 * 1 && isFinite(v) && k > 0);
    if (ok.length < 3) return { d0: 0, s20: NaN };
    const e = ok.map(([v, k]) => Math.log(v) - digamma(k / 2) + Math.log(k / 2));
    const n = e.length, em = e.reduce((a, b) => a + b, 0) / n;
    const ev = e.reduce((a, b) => a + (b - em) ** 2, 0) / (n - 1) - ok.reduce((a, [, k]) => a + trigamma(k / 2), 0) / n;
    if (ev > 0) { const d0 = 2 * trigammaInverse(ev); return { d0, s20: Math.exp(em + digamma(d0 / 2) - Math.log(d0 / 2)) }; }
    return { d0: Infinity, s20: Math.exp(em) };
  }
  function bh(p) {   // Benjamini-Hochberg adjusted p (NaN kept)
    const idx = p.map((v, i) => [v, i]).filter(x => x[0] === x[0]).sort((a, b) => b[0] - a[0]), n = idx.length, out = new Array(p.length).fill(NaN);
    let mn = 1; idx.forEach(([v, i], r) => { mn = Math.min(mn, v * n / (n - r)); out[i] = mn; });
    return out;
  }
  /* two-group tests on log2 rows. a, b: arrays of values (NaN dropped). Returns per feature {fc, p} */
  function groupStats(v) { let s = 0, n = 0; for (const x of v) if (x === x) { s += x; n++; } const m = n ? s / n : NaN; let ss = 0; for (const x of v) if (x === x) ss += (x - m) ** 2; return { m, n, ss }; }
  function tests(rowsA, rowsB, method = "moderated") {
    const res = rowsA.map((a, i) => { const A = groupStats(a), B = groupStats(rowsB[i]); return { A, B, fc: B.m - A.m }; });
    if (method === "welch") return res.map(r => { const { A, B } = r; if (A.n < 2 || B.n < 2) return { fc: r.fc, p: NaN };
      const va = A.ss / (A.n - 1) / A.n, vb = B.ss / (B.n - 1) / B.n, t = r.fc / Math.sqrt(va + vb), df = (va + vb) ** 2 / (va * va / (A.n - 1) + vb * vb / (B.n - 1));
      return { fc: r.fc, p: va + vb > 0 ? pt2(t, df) : NaN, t }; });
    const s2 = res.map(r => (r.A.ss + r.B.ss) / (r.A.n + r.B.n - 2)), d = res.map(r => r.A.n + r.B.n - 2);
    const pri = method === "moderated" ? fitFDist(s2.filter((_, i) => d[i] > 0), d.filter(k => k > 0)) : { d0: 0, s20: 0 };
    return res.map((r, i) => {
      const { A, B } = r; if (A.n < 1 || B.n < 1 || A.n + B.n < 3) return { fc: r.fc, p: NaN };
      let v = s2[i], df = d[i];
      if (pri.d0 > 0 && pri.s20 === pri.s20) { v = isFinite(pri.d0) ? (pri.d0 * pri.s20 + df * (v || 0)) / (pri.d0 + df) : pri.s20; df = pri.d0 + df; }
      if (!(df > 0) || !(v > 0)) return { fc: r.fc, p: NaN };
      const t = r.fc / Math.sqrt(v * (1 / A.n + 1 / B.n));
      return { fc: r.fc, p: pt2(t, df), t };
    });
  }
  return { lgamma, ibeta, pt2, digamma, trigamma, trigammaInverse, fitFDist, bh, tests };
})();
