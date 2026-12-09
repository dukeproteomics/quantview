"""Step 1 (`lims`): project number from the report -> PAMLIMS order -> order_<n>_sample_details.xlsx next to the report.

The LIMS is read by engine/lims.R (login + search + order page, read only; engine/pamlims.R, copied from the DPDP pipeline).
The sheet is written here in the layout of the LIMS "download sample list" export, so the rest of QuantView (and the DPDP
pipeline) reads it the same as a downloaded one. An export already in the folder is never overwritten.
"""
import json, os, re, subprocess, tempfile
from collections import Counter

from . import load

ENGINE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "engine")

# Field help rows of the export, by column (Solution orders; other sample formats reuse what applies)
HELP = {"ID": "Set by PAMLIMS. Do not change.", "Name": "The name you use to keep track of the sample.",
        "Solvent": ("Solvent/buffer", "The composition of the solvent/buffer."), "Volume": "Optional. μl.",
        "Quantity": "Optional. μg.", "pH": "Optional.", "Notes": "Optional. Describe any exceptional properties of the sample.",
        "Wet weight": "Optional. mg.", "Bead volume": "Optional. μl.", "Residual buffer": "Optional."}
COLS = {"Solution": ["ID", "Name", "Solvent", "Volume", "Quantity", "pH", "Notes"]}
ORDER = ["ID", "Name", "Solvent", "Volume", "Quantity", "pH", "Wet weight", "Bead volume", "Residual buffer", "Notes"]


def project_from_report(path):
    """The project number from the run names ('..._OA10034_11504_092226') and the file name; both are reported."""
    det = load.detect(path)
    runs = [load.run_name(c) for c in det["quant"]]
    from_runs = Counter(m.group(1) for r in runs for m in [re.search(r"_(\d{5})_\d{6}$", r)] if m)
    m = re.search(r"(?<!\d)(\d{5})(?!\d)", os.path.basename(path))
    return {"runs": runs, "from_runs": dict(from_runs), "from_name": m.group(1) if m else ""}


def fetch(project=None, order=None):
    with tempfile.TemporaryDirectory() as td:
        out = os.path.join(td, "lims.json")
        cmd = ["Rscript", os.path.join(ENGINE, "lims.R"), f"--out={out}"]
        cmd += [f"--order={order}"] if order else [f"--project={project}"]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if not os.path.exists(out):
            raise SystemExit("PAMLIMS lookup failed:\n" + (p.stderr or p.stdout).strip()[-2000:])
        r = json.load(open(out))
    if not r.get("ok"):
        raise SystemExit("PAMLIMS: " + r.get("error", "unknown error"))
    return r


def _num(v):
    if isinstance(v, (int, float)) or v is None:
        return v
    try:
        f = float(v)
        return int(f) if f.is_integer() and re.fullmatch(r"-?\d+", str(v).strip()) else f
    except ValueError:
        return v


def write_export(o, path):
    """The order as the LIMS export: header block (order, project, customer, PI), field help, samples up to [end samples]."""
    from openpyxl import Workbook
    from openpyxl.styles import Font
    fmt = (o.get("details") or {}).get("sampleFormat") or "Solution"
    samples = o["samples"]
    present = {k for s in samples for k, v in s.items() if v not in (None, "")}
    cols = COLS.get(fmt) or [c for c in ORDER if c in present or c in ("ID", "Name")]
    wb = Workbook(); ws = wb.active; ws.title = f"{fmt} sample properties"[:31]
    b = Font(bold=True)
    ws["A1"] = ws.title; ws["A1"].font = b
    for r, (k, v) in enumerate([("Order ID", _num(o["order_id"])), ("Project group number", _num(o.get("project"))),
                                ("Customer", o.get("customer")), ("Principal investigator", o.get("pi"))], start=3):
        ws.cell(r, 1, k); ws.cell(r, 2, v)
    ws["A8"] = ("For each of your samples, enter a name, solvent/buffer, volume (optional), quantity (optional), pH (optional), "
                "and notes (optional). Fields for reporting measurements are optional. However, providing this information is "
                "strongly recommended and will facilitate processing of your samples.")
    ws["A10"], ws["B10"] = "Field", "Explanation"
    r = 11
    for c in cols:
        h = HELP.get(c, "")
        label, text = h if isinstance(h, tuple) else (c, h)
        ws.cell(r, 1, label).font = Font(bold=c != "ID"); ws.cell(r, 2, text); r += 1
    r += 1
    ws.cell(r, 1, "Do not insert or delete rows above row 24 or insert, delete, or reorder columns to the left of column H, "
                  "or this worksheet may not upload into PAMLIMS correctly."); r += 2
    ws.cell(r, 1, 'Rows below the row beginning with "[end samples]" will be ignored.')
    r = 23                                                        # the export's sample table starts at row 23
    for j, c in enumerate(cols, 1):
        ws.cell(r, j, c).font = Font(bold=c != "ID")
    for s in samples:
        r += 1
        for j, c in enumerate(cols, 1):
            v = s.get(c)
            if v not in (None, ""):
                ws.cell(r, j, _num(v) if c in ("ID", "Volume", "Quantity", "pH", "Wet weight", "Bead volume") else v)
    ws.cell(r + 1, 1, "[end samples]")
    for k, w in {"A": 19.82, "B": 34.02, "C": 17.01, "D": 17.01, "G": 51.04}.items():
        ws.column_dimensions[k].width = w
    tmp = path + ".part"
    wb.save(tmp); os.replace(tmp, path)


def export_path(report, order_id):
    return os.path.join(os.path.dirname(os.path.abspath(report)), f"order_{order_id}_sample_details.xlsx")
