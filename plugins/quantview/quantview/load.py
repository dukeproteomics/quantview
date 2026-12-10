"""Read a search report and a sample sheet; detect the report's format and data level."""
import os, re
import numpy as np
import pandas as pd

MISSING = {"Filtered", "NaN", "", "nan", "#N/A"}
SPIKE_ACC = {"P02662": "casein", "P02663": "casein", "P02666": "casein"}     # alpha-S1, alpha-S2, beta casein (by level)
CONST_ACC = {"P00330": "ADH", "P00331": "ADH"}                               # yeast ADH (constant)


def detect(path):
    """Report format and data level from the column names alone (no data read)."""
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        cols = pq.read_schema(path).names
    else:
        with open(path, encoding="utf-8", errors="replace") as f:
            cols = f.readline().rstrip("\r\n").split("\t")
    pivot = [c for c in cols if re.match(r"^\[\d+\] ", c)]
    has = lambda p: any(c.startswith(p) or (". " in c and c.split(".htrms.")[-1].startswith(p)) for c in cols)
    ev = []
    if pivot:
        fmt = "Spectronaut (pivot / wide)"
        quant = [c for c in pivot if re.search(r"\.(EG|FG)\.TotalQuantity|\.EG\.Quantity|\.FG\.Quantity|\.PG\.Quantity", c)]
        prec = any(c in cols for c in ("EG.PrecursorId", "FG.Id", "EG.ModifiedSequence"))
        ptm = any("PTM" in c and ("SiteProbability" in c or "Localization" in c) for c in cols)
        if ptm:
            level, why = "ptm", "PTM site-probability columns"
        elif prec:
            level, why = "precursor", "precursor columns (EG.PrecursorId / EG.ModifiedSequence) with per-run EG quantities"
        else:
            level, why = "protein", "only PG.* columns with per-run PG.Quantity"
        ev = [why, f"{len(quant)} per-run quantity columns"]
    elif "Precursor.Id" in cols and "Run" in cols:
        fmt, level, ev = "DIA-NN (long)", "precursor", ["Precursor.Id + Run columns"]
        quant = ["Precursor.Normalised" if "Precursor.Normalised" in cols else "Precursor.Quantity"]
    elif "R.FileName" in cols:
        fmt, level, ev = "Spectronaut (long)", "precursor" if "EG.PrecursorId" in cols else "protein", ["R.FileName rows"]
        quant = [c for c in cols if c in ("EG.TotalQuantity (Settings)", "FG.Quantity", "PG.Quantity")]
    else:
        raise SystemExit(f"Can't tell the report format of {os.path.basename(path)}: no Spectronaut [n] run columns, "
                         "no DIA-NN Precursor.Id/Run, no R.FileName.")
    return {"format": fmt, "level": level, "evidence": ev, "columns": cols, "quant": quant}


def run_name(col):
    """'[3] ID152511_01_SPD60_..._103026.htrms.EG.TotalQuantity (Settings)' -> 'ID152511_01_SPD60_..._103026'."""
    s = re.sub(r"^\[\d+\] ", "", col)
    return re.split(r"\.(htrms|raw|d|wiff)\.|\.(EG|FG|PG|PEP)\.", s)[0]


def _num(s):
    return pd.to_numeric(s.where(~s.astype(str).isin(MISSING)), errors="coerce").to_numpy(np.float64)


def read_spectronaut_pivot(path, det):
    cols = det["columns"]
    qcols = det["quant"]
    runs = [run_name(c) for c in qcols]
    df = pd.read_csv(path, sep="\t", low_memory=False, dtype=str, keep_default_na=False)
    find = lambda run, key: next((c for c in cols if run_name(c) == run and c.endswith(key)), None)
    out = {"runs": runs, "n": len(df)}
    out["quant"] = np.column_stack([_num(df[c]) for c in qcols])
    out["quant"][out["quant"] <= 0] = np.nan
    for key, name in ((".EG.Qvalue", "q"), (".EG.ApexRT", "rt")):
        cs = [find(r, key) for r in runs]
        out[name] = np.column_stack([_num(df[c]) if c else np.full(len(df), np.nan) for c in cs])
    cs = [find(r, ".EG.IsImputed") for r in runs]
    out["imputed"] = np.column_stack([(df[c].str.lower() == "true").to_numpy() if c else np.zeros(len(df), bool) for c in cs])
    out["filtered"] = np.column_stack([df[c].isin(MISSING).to_numpy() for c in qcols])
    ann = {}
    for c in ("PG.ProteinGroups", "PG.ProteinAccessions", "PG.Genes", "PG.Organisms", "PG.ProteinDescriptions",
              "PG.ProteinNames", "PG.Qvalue", "PEP.StrippedSequence", "PEP.IsProteinGroupSpecific", "EG.PrecursorId",
              "EG.ModifiedSequence", "EG.GlobalPrecursorQvalue", "PEP.PeptidePosition", "EG.ProteinPTMLocations"):
        ann[c] = df[c] if c in df else pd.Series([""] * len(df))
    if "PG.ProteinGroups" not in df and "PG.ProteinAccessions" in df:   # some exports (11485) have only the accessions column
        ann["PG.ProteinGroups"] = df["PG.ProteinAccessions"]
    out["ann"] = ann
    pc = [find(r, ".EG.PTMProbabilities [Phospho (STY)]") for r in runs]
    if any(pc):
        out["phospho"] = phospho_sites(df["EG.ModifiedSequence"], ann["EG.ProteinPTMLocations"], [df[c] for c in pc if c])
    return out


PHOS = "[Phospho (STY)]"


def phospho_sites(mods, locs, probs):
    """Phospho sites and localization per precursor, as the DPDP app (Shiny_Data.R localize_summary):
    site = EG.ProteinPTMLocations of the first protein without the C / M entries (S48,T52; protein positions);
    lp = for each phospho residue the highest EG.PTMProbabilities value over the runs (the probabilities are listed for the
    peptide's S / T / Y residues in order). Non-phospho precursors: "" and []."""
    P = [p.to_numpy() for p in probs]
    site, lp = [], []
    for i, ms in enumerate(mods):
        ms = str(ms)
        if PHOS not in ms:
            site.append(""); lp.append([]); continue
        loc = str(locs.iat[i]).split(";")[0].strip("()")
        site.append(",".join(x for x in loc.split(",") if re.match(r"^[STY]\d+$", x)))
        idx, k, j = [], -1, 0     # index among the S/T/Y residues of each phospho residue
        s_ = ms.strip("_")
        while j < len(s_):
            ch = s_[j]
            if ch == "[":
                e = s_.index("]", j)
                if s_[j:e + 1] == PHOS:
                    idx.append(k)
                j = e + 1; continue
            if ch in "STY":
                k += 1
            j += 1
        best = None
        for col in P:
            v = str(col[i])
            if not v or v in MISSING:
                continue
            try:
                x = [float(t) for t in v.split(";")]
            except ValueError:
                continue
            best = x if best is None else [max(a, b) for a, b in zip(best, x)]
        lp.append([round(best[t], 3) if best is not None and 0 <= t < len(best) else 0.0 for t in idx])
    return {"site": site, "lp": lp}


def read_report(path):
    det = detect(path)
    if det["format"] != "Spectronaut (pivot / wide)":
        raise SystemExit(f"{det['format']} reports are planned (phase 4); phase 1 reads Spectronaut pivot reports.")
    d = read_spectronaut_pivot(path, det)
    d["detect"] = {k: v for k, v in det.items() if k != "columns"}
    d["detect"]["n_columns"] = len(det["columns"])
    return d


def read_sample_sheet(path):
    """DPDP SampleList (sheet 'SampleList': Set, Raw_Order, Replicate, QC Spike Level, ID, Label, Group)."""
    x = pd.read_excel(path, sheet_name=0, dtype=str).fillna("")
    x.columns = [c.strip() for c in x.columns]
    need = {"Raw_Order", "ID", "Label", "Group"}
    if not need <= set(x.columns):
        raise SystemExit(f"{os.path.basename(path)}: needs columns {sorted(need)}; has {list(x.columns)}")
    rows = []
    for _, r in x.iterrows():
        if not str(r["Raw_Order"]).strip():
            continue
        sp = str(r.get("QC Spike Level", "")).strip()
        rows.append({"raw_order": int(float(r["Raw_Order"])), "id": str(r["ID"]).strip(), "label": str(r["Label"]).strip(),
                     "group": str(r["Group"]).strip(), "replicate": str(r.get("Replicate", "")).strip(),
                     "spike": float(sp) if sp else None, "set": str(r.get("Set", "")).strip()})
    return rows


def sheet_from_runs(runs):
    """No sample sheet: one row per report column, ID from the run name (ID152022_01_SPD30_... -> ID152022_01),
    label S1..Sn, all in one group for the analyst to sort in Organize."""
    rows = []
    for k, run in enumerate(runs):
        m = re.match(r"([A-Za-z]*\d+)_(\d+)", run)
        sid = f"{m.group(1)}_{int(m.group(2))}" if m else run
        rows.append({"raw_order": k + 1, "id": sid, "label": f"S{k + 1}", "group": "Unassigned", "replicate": "",
                     "spike": None, "set": ""})
    return rows


def id_matches(sid, run):
    """Same rule as the DPDP Load check: the ID's part before '_' is in the run name; '<id>_<n>' matches '<id>_0*<n>'."""
    parts = sid.split("_")
    return parts[0] in run and (len(parts) < 2 or re.search(re.escape(parts[0]) + "_0*" + re.escape(parts[1]) + r"(\D|$)", run) is not None)


def match_samples(runs, sheet):
    """One sample per report column, in the sheet's row order (groups in blocks, SPQC last)."""
    samples, problems = [], []
    used = set()
    for r in sheet:
        k = r["raw_order"] - 1
        if not 0 <= k < len(runs):
            problems.append(f"{r['label']}: Raw_Order {r['raw_order']} is not a report column (1-{len(runs)})")
            continue
        if k in used:
            problems.append(f"{r['label']}: report column {k + 1} is used twice")
        used.add(k)
        ok = id_matches(r["id"], runs[k])
        if not ok:
            problems.append(f"{r['label']}: ID {r['id']} is not in its run name {runs[k]}")
        samples.append({**r, "col": k, "run": runs[k], "id_ok": ok, "include": True,
                        "spqc": bool(re.search(r"spqc|pool", r["group"], re.I))})
    for k, run in enumerate(runs):
        if k not in used:
            problems.append(f"report column {k + 1} ({run}) has no row in the sample sheet")
    return samples, problems


def flag_protein(acc, desc, org, sample_org):
    first = acc.split(";")[0]
    if first in SPIKE_ACC:
        return "spike"
    if first in CONST_ACC:
        return "constant"
    d = desc.lower()
    if "trypsin" in d and re.search(r"sus scrofa|bos taurus", org, re.I) and "inhibitor" not in d:
        return "contaminant"
    if "keratin" in d and "homo sapiens" in org.lower() and "homo sapiens" not in sample_org.lower():
        return "contaminant"
    return ""
