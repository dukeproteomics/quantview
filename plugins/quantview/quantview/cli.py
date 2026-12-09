"""QuantView builder command line.

  python3 -m quantview start  [--dir D] [--port 8790]  (the New Experiment page in the browser: report -> PAMLIMS -> ...)
  python3 -m quantview lims   --report R.tsv [--order N] [--project N]   (step 1: PAMLIMS sample list -> order_<n>_sample_details.xlsx
                               next to the report; never overwrites one that is there)
  python3 -m quantview lims-login                     (once per account, in your own terminal: saves the PAMLIMS login)
  python3 -m quantview make   --report R.tsv --samples SampleList.xlsx --dir D [--name N]   (new + build; drops saved results)
  python3 -m quantview new    --report R.tsv [--samples SampleList.xlsx] --dir <experiment dir> [--name N]
                               (no sheet: one sample per run, all in group "Unassigned"; set groups in Organize)
  python3 -m quantview detect --report R.tsv
  python3 -m quantview build  --dir D [--out file.quantview.html] [--drop-results]   (keeps results saved by the engine)
  python3 -m quantview serve  --dir D [--port 8790] [--no-open]   (the R engine: processing in R, the page as the interface)
"""
import argparse, json, os, time

from . import load, build, lims


def P(d, *a):
    return os.path.join(d, *a)


def cmd_detect(a):
    d = load.detect(a.report)
    if a.json:
        print(json.dumps({"format": d["format"], "level": d["level"], "evidence": d["evidence"], "n_columns": len(d["columns"]),
                          "runs": [load.run_name(c) for c in d["quant"]], "size": os.path.getsize(a.report)}))
        return
    print(f"format: {d['format']}\nlevel:  {d['level']}\n" + "\n".join("  - " + e for e in d["evidence"]))


def cmd_new(a):
    os.makedirs(a.dir, exist_ok=True)
    det = load.detect(a.report)
    runs = [load.run_name(c) for c in det["quant"]]
    sheet = load.read_sample_sheet(a.samples) if a.samples else load.sheet_from_runs(runs)
    samples, problems = load.match_samples(runs, sheet)
    if not a.samples:
        problems = ["no sample sheet: every run is in group \"Unassigned\"; set the groups in Organize"] + problems
    m = re_project(os.path.basename(a.report))
    setup = {"report": os.path.abspath(a.report), "sample_sheet": os.path.abspath(a.samples) if a.samples else "",
             "meta": {"name": a.name or os.path.basename(os.path.normpath(a.dir)), "project": m,
                      "runs": runs},
             "samples": samples, "problems": problems}
    json.dump(setup, open(P(a.dir, "setup.json"), "w"), indent=1)
    print(f"{det['format']}, {det['level']} level ({det['evidence'][0]}); {len(runs)} runs")
    for s in samples:
        print(f"  {s['label']:10} {s['group']:6} spike {s['spike']}  col {s['col'] + 1}  {s['run']}{'' if s['id_ok'] else '  ID MISMATCH'}")
    for p in problems:
        print("  PROBLEM:", p)
    print("setup:", P(a.dir, "setup.json"))


def lims_lookup(report, order=None, project=None, save=True, force=False, say=print):
    """Report -> project number -> PAMLIMS order -> (optionally) the export next to the report. Returns what was found."""
    p = lims.project_from_report(report)
    out = {"report": os.path.abspath(report), "runs": p["runs"], "from_runs": p["from_runs"], "from_name": p["from_name"]}
    say(f"report: {os.path.basename(report)} ({len(p['runs'])} runs)")
    runs = ", ".join(f"{k} ({n} of {len(p['runs'])} runs)" for k, n in p["from_runs"].items()) or "none"
    say(f"project number in the run names: {runs}; in the file name: {p['from_name'] or 'none'}")
    cands = sorted(set(p["from_runs"]) | ({p["from_name"]} if p["from_name"] else set()))
    project = project or (cands[0] if len(cands) == 1 else "")
    out["project"] = project
    if not project and not order:
        raise SystemExit(f"can't tell the project number ({cands or 'none found'}): give --project=<n> or --order=<n>")
    say(f"PAMLIMS: {'order ' + str(order) if order else 'searching for project ' + project} ...")
    r = lims.fetch(project=project, order=order)
    out["orders"], out["hits"] = r.get("orders") or [], r.get("hits") or []
    if not order:
        say(f"  search hits: {', '.join(map(str, out['hits'])) or 'none'}; orders of project {project}: {len(out['orders'])}")
        for o in out["orders"]:
            say(f"  order {o['order_id']}: {o.get('customer')} / PI {o.get('pi')}, {o.get('samples')} samples, "
                f"{o.get('status')}, submitted {o.get('submitted')}")
        if len(out["orders"]) != 1:
            out["problem"] = "no order for this project" if not out["orders"] else "several orders: choose one"
            return out
    o = out["order"] = r["order"]
    if o.get("project") and project and str(o["project"]) != str(project):
        out["warning"] = f"order {o['order_id']} is project {o['project']}, the report says {project}"
        say("  WARNING: " + out["warning"])
    d = o.get("details") or {}
    say(f"order {o['order_id']} = project {o.get('project')}: {o.get('customer')} (PI {o.get('pi')}), status {o.get('status')}")
    say("  " + "; ".join(f"{k}: {v}" for k, v in d.items() if v))
    say(f"  {len(o['samples'])} samples:")
    for s in o["samples"]:
        say(f"    {s.get('ID'):>8}  {s.get('Name') or '':24} {s.get('Notes') or ''}")
    path = out["export"] = lims.export_path(report, o["order_id"])
    out["export_existed"] = os.path.exists(path)
    if not save:
        pass
    elif out["export_existed"] and not force:
        say(f"already there, not overwritten: {path}  (--force replaces it)")
    else:
        lims.write_export(o, path)
        out["written"] = True
        say(f"wrote {path}")
    return out


def cmd_lims(a):
    if a.json:
        import contextlib, io
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                r = lims_lookup(a.report, a.order, a.project, save=not a.no_save, force=a.force)
        except SystemExit as e:
            r = {"error": str(e)}
        print(json.dumps(r))
        return
    r = lims_lookup(a.report, a.order, a.project, save=not a.no_save, force=a.force)
    if r.get("problem"):
        raise SystemExit(r["problem"] + ": give --order=<n>")


def cmd_lims_login(a):
    import subprocess
    subprocess.run(["Rscript", os.path.join(lims.ENGINE, "pamlims_credentials.R")])


def re_project(name):
    import re
    m = re.search(r"(?<!\d)(\d{5})(?!\d)", name)
    return m.group(1) if m else ""


def cmd_build(a):
    t = time.time()
    setup = json.load(open(P(a.dir, "setup.json")))
    rep = load.read_report(setup["report"])
    print(f"read {rep['n']:,} rows x {len(rep['runs'])} runs in {time.time() - t:.1f}s")
    data, f32, u16, u8 = build.assemble(rep, setup)
    out = a.out or P(a.dir, f"{setup['meta']['name']}.quantview.html")
    size, kept = build.write_html(data, f32, u16, u8, out, keep_results=not a.drop_results)
    if kept:
        print("kept the results saved in the file (use --drop-results to remove them)")
    print(f"{len(data['proteins']):,} protein groups, {len(data['prec']['seqs']):,} peptides, {rep['n']:,} precursors")
    print(f"wrote {out} ({size / 1e6:.1f} MB) in {time.time() - t:.1f}s")


def cmd_make(a):
    """new + build in one go (the New Experiment page, step 4). A new build: results saved in an older file are dropped,
    because the sample sheet may have changed. --json prints one JSON line (the page reads it)."""
    import contextlib, io
    buf = io.StringIO(); t = time.time()
    try:
        with contextlib.redirect_stdout(buf):
            cmd_new(argparse.Namespace(report=a.report, samples=a.samples, dir=a.dir, name=a.name))
            setup = json.load(open(P(a.dir, "setup.json")))
            if setup["problems"]:
                raise SystemExit("the sample sheet does not match the report: " + "; ".join(setup["problems"]))
            out = P(a.dir, f"{setup['meta']['name']}.quantview.html")
            existed = os.path.exists(out)
            rep = load.read_report(setup["report"])
            data, f32, u16, u8 = build.assemble(rep, setup)
            size, _ = build.write_html(data, f32, u16, u8, out, keep_results=False)
        r = {"ok": True, "html": os.path.abspath(out), "dir": os.path.abspath(a.dir), "size": size, "replaced": existed,
             "seconds": round(time.time() - t, 1), "precursors": rep["n"], "peptides": len(data["prec"]["seqs"]),
             "proteins": len(data["proteins"]), "format": rep["detect"]["format"], "level": rep["detect"]["level"],
             "samples": [{k: x.get(k) for k in ("label", "group", "id", "replicate", "spike", "spqc", "col", "run", "id_ok")} for x in setup["samples"]],
             "log": buf.getvalue().splitlines()}
    except SystemExit as e:
        r = {"error": str(e), "log": buf.getvalue().splitlines()}
    except Exception as e:
        r = {"error": f"{type(e).__name__}: {e}", "log": buf.getvalue().splitlines()}
    if a.json:
        print(json.dumps(r)); return
    print("\n".join(r["log"]))
    if r.get("error"):
        raise SystemExit(r["error"])
    print(f"wrote {r['html']} ({r['size'] / 1e6:.1f} MB) in {r['seconds']} s")


def cmd_start(a):
    import subprocess, webbrowser
    server = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "engine", "server.R")
    url = f"http://127.0.0.1:{a.port}/"
    print(f"QuantView New Experiment at {url}  (Ctrl+C stops it)", flush=True)
    proc = subprocess.Popen(["Rscript", server, f"--start={os.path.abspath(a.dir)}", f"--port={a.port}"])
    if not a.no_open:
        time.sleep(3)
        if proc.poll() is None:
            webbrowser.open(url)
    try:
        proc.wait()
    except KeyboardInterrupt:
        proc.terminate()


def cmd_serve(a):
    import glob, subprocess, webbrowser
    html = a.html or (sorted(glob.glob(P(a.dir, "*.quantview.html"))) or [None])[0]
    if not html:
        raise SystemExit(f"no .quantview.html in {a.dir}: run build first")
    server = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "engine", "server.R")
    url = f"http://127.0.0.1:{a.port}/"
    print(f"R engine for {os.path.basename(html)} at {url}  (Ctrl+C stops it)", flush=True)
    proc = subprocess.Popen(["Rscript", server, f"--html={os.path.abspath(html)}", f"--port={a.port}"])
    if not a.no_open:
        time.sleep(3)
        if proc.poll() is None:
            webbrowser.open(url)
    try:
        proc.wait()
    except KeyboardInterrupt:
        proc.terminate()


def main():
    ap = argparse.ArgumentParser(prog="quantview")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("detect"); p.add_argument("--report", required=True); p.add_argument("--json", action="store_true"); p.set_defaults(f=cmd_detect)
    p = sp.add_parser("lims"); p.add_argument("--report", required=True); p.add_argument("--order"); p.add_argument("--project")
    p.add_argument("--force", action="store_true", help="replace an export already in the folder")
    p.add_argument("--no-save", action="store_true", help="look up only"); p.add_argument("--json", action="store_true"); p.set_defaults(f=cmd_lims)
    p = sp.add_parser("lims-login"); p.set_defaults(f=cmd_lims_login)
    p = sp.add_parser("new"); p.add_argument("--report", required=True); p.add_argument("--samples")
    p.add_argument("--dir", required=True); p.add_argument("--name"); p.set_defaults(f=cmd_new)
    p = sp.add_parser("build"); p.add_argument("--dir", required=True); p.add_argument("--out")
    p.add_argument("--drop-results", action="store_true", help="remove the results saved by the engine"); p.set_defaults(f=cmd_build)
    p = sp.add_parser("make"); p.add_argument("--report", required=True); p.add_argument("--samples", required=True)
    p.add_argument("--dir", required=True); p.add_argument("--name"); p.add_argument("--json", action="store_true"); p.set_defaults(f=cmd_make)
    p = sp.add_parser("start"); p.add_argument("--dir", default=".", help="the folder the file chooser opens in")
    p.add_argument("--port", type=int, default=8790); p.add_argument("--no-open", action="store_true"); p.set_defaults(f=cmd_start)
    p = sp.add_parser("serve"); p.add_argument("--dir", default="."); p.add_argument("--html"); p.add_argument("--port", type=int, default=8790)
    p.add_argument("--no-open", action="store_true"); p.set_defaults(f=cmd_serve)
    a = ap.parse_args()
    a.f(a)
