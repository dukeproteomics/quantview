"""Pack an experiment into one self-contained QuantView .html (data + viewer); the browser does all the computing."""
import base64, datetime, gzip, io, json, os, re
from collections import Counter
import numpy as np

from . import load, __version__

VIEWER = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "viewer")


def _sig(x, n=3):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return None if np.isnan(x) else float(f"{x:.{n}g}")


def qcode(q):
    """q-value -> uint8: round(-log10(q) * 20), 255 = missing (resolution 0.05 log units, enough for 1% / 5% cutoffs)."""
    c = np.full(q.shape, 255, np.uint8)
    ok = ~np.isnan(q)
    c[ok] = np.clip(np.round(-np.log10(np.maximum(q[ok], 1e-300)) * 20), 0, 254).astype(np.uint8)
    return c


def assemble(rep, setup):
    samples = [s for s in setup["samples"] if s.get("include", True)]
    cols = [s["col"] for s in samples]
    a = rep["ann"]
    n = rep["n"]

    # proteins, in report order
    pg = a["PG.ProteinGroups"].to_numpy()
    uniq, first, pidx = np.unique(pg, return_index=True, return_inverse=True)
    order = np.argsort(first)
    remap = np.empty_like(order); remap[order] = np.arange(len(order))
    pidx = remap[pidx]
    orgs = Counter(str(o).split(";")[0] for o in a["PG.Organisms"])
    sample_org = orgs.most_common(1)[0][0] if orgs else ""
    proteins = []
    for k in order:
        i = first[k]
        acc = str(a["PG.ProteinGroups"].iat[i]); desc = str(a["PG.ProteinDescriptions"].iat[i]); org = str(a["PG.Organisms"].iat[i])
        proteins.append({"g": acc, "acc": acc.split(";")[0], "n": str(a["PG.ProteinNames"].iat[i]).split(";")[0],
                         "gene": str(a["PG.Genes"].iat[i]).split(";")[0], "desc": desc.split(";")[0], "org": org.split(";")[0],
                         "q": _sig(a["PG.Qvalue"].iat[i]), "flag": load.flag_protein(acc, desc, org, sample_org)})

    # peptides (stripped sequences) and precursors
    seqs = a["PEP.StrippedSequence"].to_numpy()
    useq, sidx = np.unique(seqs, return_inverse=True)
    # start of each peptide in its protein (PEP.PeptidePosition, first number; 0 = unknown), for the peptide plot
    upos = [0] * len(useq)
    for k, pp in zip(sidx, a["PEP.PeptidePosition"]):
        if not upos[k]:
            mm = re.match(r"\s*(\d+)", str(pp)); upos[k] = int(mm.group(1)) if mm else 0
    mods, z = [], []
    for ms, pid in zip(a["EG.ModifiedSequence"], a["EG.PrecursorId"]):
        ms = str(ms).strip("_")
        mods.append(ms if "[" in ms else "")
        m = re.search(r"\.(\d+)$", str(pid)); z.append(int(m.group(1)) if m else 0)
    spec = (a["PEP.IsProteinGroupSpecific"].astype(str).str.lower() == "true").astype(int).tolist()

    Q = rep["quant"][:, cols].astype(np.float32)
    RT = rep["rt"][:, cols]
    rt16 = np.where(np.isnan(RT), 0, np.clip(np.round(RT * 100), 1, 65535)).astype(np.uint16)
    gq = load._num(a["EG.GlobalPrecursorQvalue"]).reshape(-1, 1)
    u8 = np.concatenate([qcode(rep["q"][:, cols]).ravel(), rep["imputed"][:, cols].astype(np.uint8).ravel(),
                         qcode(gq).ravel()])

    det = rep["detect"]
    data = {
        "meta": {**setup["meta"], "built": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "version": __version__,
                 "report": os.path.basename(setup["report"]), "sample_sheet": os.path.basename(setup.get("sample_sheet", "")),
                 "format": det["format"], "level": det["level"], "evidence": det["evidence"], "n_columns": det["n_columns"],
                 "sample_org": sample_org, "problems": setup.get("problems", [])},
        "samples": [{k: s.get(k) for k in ("label", "group", "id", "run", "replicate", "spike", "spqc", "id_ok", "col")}
                    for s in samples],
        "proteins": proteins,
        "prec": {"n": n, "p": pidx.astype(int).tolist(), "s": sidx.astype(int).tolist(), "seqs": useq.tolist(), "pos": upos,
                 "mod": mods, "z": z, "u": spec},
    }
    if rep.get("phospho"):   # phospho sites and localization per precursor (the Phospho view)
        data["prec"]["site"] = rep["phospho"]["site"]; data["prec"]["lp"] = rep["phospho"]["lp"]
    return data, Q.ravel(), rt16.ravel(), u8


def _b64gz(b):
    bio = io.BytesIO()
    with gzip.GzipFile(fileobj=bio, mode="wb", compresslevel=6, mtime=0) as g:
        g.write(b)
    return base64.b64encode(bio.getvalue()).decode()


DESIGN_RX = re.compile(r'<script type="application/json" id="qn-design">.*?</script>\n?', re.S)
RESULTS_RX = re.compile(r'<script type="application/octet-stream" id="qn-results">[^<]*</script>\n?')
PATHWAY_RX = re.compile(r'<script type="application/octet-stream" id="qn-pathway">[^<]*</script>\n?')   # Pathway results (engine/server.R)
PHOSPHO_RX = re.compile(r'<script type="application/octet-stream" id="qn-phospho">[^<]*</script>\n?')   # Phospho results (engine/server.R)


def saved_results(path):
    """The blocks the engine wrote into an existing file ('' if none): the saved results and the analyst's design (groups,
    names, labels, colours, contaminant list), so a rebuild keeps both."""
    if not os.path.exists(path):
        return ""
    html = open(path, encoding="utf-8").read()
    return "".join(m.group(0) for rx in (DESIGN_RX, RESULTS_RX, PATHWAY_RX, PHOSPHO_RX) for m in [rx.search(html)] if m)


def write_html(data, f32, u16, u8, out_path, keep_results=True):
    html = open(os.path.join(VIEWER, "viewer.html"), encoding="utf-8").read()
    css = open(os.path.join(VIEWER, "viewer.css"), encoding="utf-8").read()
    rd = lambda f: open(os.path.join(VIEWER, f), encoding="utf-8").read()
    viewer = rd("viewer.js").replace("/*COMPARE*/", rd("compare.js")).replace("/*PATHWAY*/", rd("pathway.js")).replace("/*PHOSPHO*/", rd("phospho.js")).replace("/*PUBLISH*/", rd("publish.js"))   # Compare shares the viewer's scope
    js = "\n".join([*(rd(f) for f in ("charts.js", "stats.js", "limpa.js", "process.js", "engine.js")), viewer])
    worker = "\n".join(rd(f) for f in ("stats.js", "limpa.js", "process.js", "worker.js"))   # the processing chain, run off the UI thread
    blob = json.dumps(data, separators=(",", ":")).encode()
    for k, v in {"{{TITLE}}": data["meta"].get("name", ""), "{{DATA}}": _b64gz(blob), "{{F32}}": _b64gz(f32.tobytes()),
                 "{{U16}}": _b64gz(u16.tobytes()), "{{U8}}": _b64gz(u8.tobytes())}.items():
        html = html.replace(k, v)
    html = html.replace("/*CSS*/", css).replace("/*WORKER*/", worker.replace("</script", "<\\/script")).replace("/*JS*/", js)
    kept = saved_results(out_path) if keep_results else ""   # a rebuild keeps the results saved by the engine
    if kept:
        anchor = '<script type="application/octet-stream" id="qn-data">'
        html = html.replace(anchor, kept.rstrip("\n") + "\n" + anchor, 1)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html)
    return os.path.getsize(out_path), bool(kept)
