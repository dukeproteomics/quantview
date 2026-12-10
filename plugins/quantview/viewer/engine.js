/* Talking to the R engine (engine/server.R). The page is served by the engine; processing runs there, and the page only draws.
   QW.pack / QW.unpack: the binary message layout of engine/wire.R. QW.serverWorker: an object with the Worker interface
   (postMessage / onmessage), so the rest of the viewer does not care whether R or the in-page fallback computes. */
const QW = (() => {
  const T = { f32: Float32Array, f64: Float64Array, i32: Int32Array, u8: Uint8Array, i8: Int8Array };
  const typeOf = a => a instanceof Float32Array ? "f32" : a instanceof Float64Array ? "f64" : a instanceof Int32Array ? "i32" : a instanceof Int8Array ? "i8" : "u8";
  function pack(header, blocks) {
    const meta = {}, parts = []; let off = 0;
    for (const [k, a] of Object.entries(blocks)) { meta[k] = { type: typeOf(a), offset: off, length: a.length }; parts.push([off, a]); off += Math.ceil(a.byteLength / 8) * 8; }
    const js = new TextEncoder().encode(JSON.stringify({ ...header, blocks: meta })), hl = Math.ceil(js.length / 8) * 8, base = 8 + hl;
    const buf = new ArrayBuffer(base + off), u8 = new Uint8Array(buf);
    new DataView(buf).setUint32(0, hl, true); u8.fill(32, 8, 8 + hl); u8.set(js, 8);
    for (const [o, a] of parts) u8.set(new Uint8Array(a.buffer, a.byteOffset, a.byteLength), base + o);
    return buf;
  }
  function unpack(buf) {
    const hl = new DataView(buf).getUint32(0, true), h = JSON.parse(new TextDecoder().decode(new Uint8Array(buf, 8, hl))), base = 8 + hl, b = {};
    for (const [k, x] of Object.entries(h.blocks || {})) {
      if (x.type === "q16") {   // saved files: log2 as uint16, (code - 1) / 1000 - 10, 0 = missing
        const u = new Uint16Array(buf, base + x.offset, x.length), f = new Float32Array(x.length);
        for (let i = 0; i < x.length; i++) f[i] = u[i] ? (u[i] - 1) / 1000 - 10 : NaN; b[k] = f;
      } else b[k] = new T[x.type](buf, base + x.offset, x.length);
    }
    delete h.blocks; return { h, b };
  }
  /* the chain input (procInput) -> one binary message */
  function packInput(inp) {
    const blocks = { Q: inp.Q, prot: inp.prot, rt: Float32Array.from(inp.rt), contam: inp.contam };
    for (const [k, v] of Object.entries(inp.normSubsets)) blocks["ns." + k] = v;
    if (inp.test) blocks.test = inp.test;   // phospho files: which rows are tested
    return pack({ n: inp.n, m: inp.m, groups: inp.groups, nProt: inp.nProt, version: inp.version, id: inp.id }, blocks);
  }
  /* an R result -> the same object the JS chain returns */
  function toResult(h, b) {
    const r = { ...h, keep: b.keep, Lf: b.Lf, Ln: b.Ln, Li: b.Li, imp: b.imp, meas: b.meas,
      prot: { rows: b["prot.rows"], M: b["prot.M"], np: b["prot.np"], se: b["prot.se"] || null }, stats: null };
    if (h.stats) r.stats = { ...h.stats, fc: b["stats.fc"], p: b["stats.p"], padj: b["stats.padj"], mf: b["stats.mf"], cvN: b["stats.cvN"], cvD: b["stats.cvD"], keepMF: b["stats.keepMF"], call: b["stats.call"] };
    r.comps = (h.comps || []).map((c, k) => !c || c.valid === false ? null : { ...c, fc: b[`c${k}.fc`], p: b[`c${k}.p`], padj: b[`c${k}.padj`], mf: b[`c${k}.mf`],
      cvN: b[`c${k}.cvN`], cvD: b[`c${k}.cvD`], keepMF: b[`c${k}.keepMF`], call: b[`c${k}.call`] });
    for (const k of ["off", "tmm", "dpc"]) if (r[k] != null && !Array.isArray(r[k])) r[k] = [r[k]];
    r.steps = r.steps || [];
    return r;
  }
  async function post(path, body, type) {
    const res = await fetch(path, { method: "POST", headers: { "Content-Type": type }, body });
    if (!res.ok) { let msg = res.status + " " + res.statusText; try { msg = (await res.json()).error || msg; } catch (e) {} const err = new Error(msg); err.status = res.status; throw err; }
    return res;
  }
  /* Worker-like transport. One request at a time; a newer "cur" run replaces a waiting one (sliders stay responsive). */
  function serverWorker(onmsg) {
    const w = { onmessage: onmsg, input: null, sent: null, queue: [], busy: false };
    const deliver = data => w.onmessage && w.onmessage({ data });
    async function ensureInput() {
      if (w.sent === w.input.id) return;
      await post("api/init", packInput(w.input), "application/octet-stream"); w.sent = w.input.id;
    }
    async function pump() {
      if (w.busy || !w.queue.length) return; w.busy = true;
      const msg = w.queue.shift();
      try {
        await ensureInput();
        let res;
        try { res = await post("api/run", JSON.stringify({ id: w.input.id, params: msg.params }), "application/json"); }
        catch (e) { if (e.status !== 409) throw e; w.sent = null; await ensureInput(); res = await post("api/run", JSON.stringify({ id: w.input.id, params: msg.params }), "application/json"); }   // engine restarted: send the data again
        const { h, b } = unpack(await res.arrayBuffer());
        deliver({ type: "result", id: msg.id, tag: msg.tag, res: toResult(h, b) });
      } catch (e) { deliver({ type: "error", id: msg.id, tag: msg.tag, message: String(e.message || e) }); }
      w.busy = false; pump();
    }
    w.postMessage = msg => {
      if (msg.type === "init") { w.input = msg.input; w.input.id = w.input.id || `${Date.now().toString(36)}-${msg.input.version}`; return; }
      if (msg.type === "run") { if (msg.tag === "cur") w.queue = w.queue.filter(q => q.tag !== "cur"); w.queue.push(msg); pump(); }
    };
    return w;
  }
  /* is the R engine there? (only when the page came from it) */
  async function ping() {
    if (!/^https?:/.test(location.protocol)) return null;
    try { const r = await fetch("api/ping", { cache: "no-store" }); return r.ok ? await r.json() : null; } catch (e) { return null; }
  }
  return { pack, unpack, packInput, toResult, serverWorker, ping };
})();
