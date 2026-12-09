"""QuantView builder command line.

  python3 -m quantview new    --report R.tsv --samples SampleList.xlsx --dir <experiment dir> [--name N]
  python3 -m quantview detect --report R.tsv
  python3 -m quantview build  --dir D [--out file.quantview.html] [--drop-results]   (keeps results saved by the engine)
  python3 -m quantview serve  --dir D [--port 8790] [--no-open]   (the R engine: processing in R, the page as the interface)
"""
import argparse, json, os, time

from . import load, build


def P(d, *a):
    return os.path.join(d, *a)


def cmd_detect(a):
    d = load.detect(a.report)
    print(f"format: {d['format']}\nlevel:  {d['level']}\n" + "\n".join("  - " + e for e in d["evidence"]))


def cmd_new(a):
    os.makedirs(a.dir, exist_ok=True)
    det = load.detect(a.report)
    runs = [load.run_name(c) for c in det["quant"]]
    sheet = load.read_sample_sheet(a.samples)
    samples, problems = load.match_samples(runs, sheet)
    m = re_project(os.path.basename(a.report))
    setup = {"report": os.path.abspath(a.report), "sample_sheet": os.path.abspath(a.samples),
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
    p = sp.add_parser("detect"); p.add_argument("--report", required=True); p.set_defaults(f=cmd_detect)
    p = sp.add_parser("new"); p.add_argument("--report", required=True); p.add_argument("--samples", required=True)
    p.add_argument("--dir", required=True); p.add_argument("--name"); p.set_defaults(f=cmd_new)
    p = sp.add_parser("build"); p.add_argument("--dir", required=True); p.add_argument("--out")
    p.add_argument("--drop-results", action="store_true", help="remove the results saved by the engine"); p.set_defaults(f=cmd_build)
    p = sp.add_parser("serve"); p.add_argument("--dir", default="."); p.add_argument("--html"); p.add_argument("--port", type=int, default=8790)
    p.add_argument("--no-open", action="store_true"); p.set_defaults(f=cmd_serve)
    a = ap.parse_args()
    a.f(a)
