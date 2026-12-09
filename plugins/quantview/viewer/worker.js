/* Worker side: receives the input once, then runs the chain for each settings message. */
let INPUT = null;
self.onmessage = e => {
  const d = e.data;
  if (d.type === "init") { INPUT = d.input; return; }
  if (d.type === "run") {
    try {
      const r = QP.run(INPUT, d.params);
      const tr = [r.Lf.buffer, r.Ln.buffer, r.Li.buffer, r.imp.buffer, r.prot.M.buffer, r.meas.buffer];
      self.postMessage({ type: "result", id: d.id, tag: d.tag, res: r }, tr);
    } catch (err) { self.postMessage({ type: "error", id: d.id, tag: d.tag, message: err.message + "\n" + err.stack }); }
  }
};
