"""tools/conferma/CF_half.py - conferma, cancello G-HALF (REGOLA_CF:83; scelta 9 di CHIARIMENTI_CF): il x minimo (hold) o massimo (dev) di
ogni quadratino di H2 e di X1 letto, ricavato dai file del driver (bins.parquet: col; vis.parquet e tx.parquet: c + c0 di prep.json;
half_areas.json della scelta delle aree), scritto in <CF_RES>/G-HALF.json. In piu': ogni riga delle tabelle di riepilogo viene da una
cartella sotto CF_ROOT (liste in <CF_ROOT>/jobs) e, in hold, ha un'etichetta H2c_/H1c_. H1 e' esclusa dalla guardia (REGOLA_S3b, «Meta'»).
Uso: .venv/bin/python -B tools/conferma/CF_half.py"""
import os, sys, glob, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
import numpy as np, pandas as pd
import S3_common as C
C.SEC["X1"] = f"{C.M}/data_lung/X1/visium"
CF.check_layout(); mH2, mX1 = C.split_m("H2"), C.split_m("X1")
def ext(x): x = np.asarray(x, float); return (float(x.min()), float(x.max())) if len(x) else (np.nan, np.nan)
def ok_half(lo, hi, m): return bool(lo > m + CF.MARGIN) if CF.MODE == "hold" else bool(hi < m - CF.MARGIN)
rows = []
def add(kind, path, x, m):
    lo, hi = ext(x); rows.append(dict(kind=kind, path=path, x_min_um=lo, x_max_um=hi, m_um=m, ok=ok_half(lo, hi, m) if np.isfinite(lo) else True))
# H2: bracci con la griglia delle aree di V' (V, P, B, Ysub e le copie di U), solo cartelle sotto CF_ROOT
for d in sorted(set(glob.glob(f"{CF.ROOT}/runs/*/H2_*") + glob.glob(f"{CF.ROOT}/U/runs/*/H2_*"))):
    if os.path.exists(f"{d}/bins.parquet"): add("H2 bins", d, (pd.read_parquet(f"{d}/bins.parquet", columns=["col"]).col.to_numpy() + 0.5) * 2.0, mH2)
f = f"{CF.RES}/half_areas.json"
if os.path.exists(f):
    for L in json.load(open(f))["levels"]:
        if "read" in L: rows.append(dict(kind="H2 areas expression", path=f"level {L['relax_level']}", x_min_um=L["read"]["x_min_read_um"], x_max_um=L["read"]["x_max_read_um"],
                                         m_um=mH2, ok=ok_half(L["read"]["x_min_read_um"], L["read"]["x_max_read_um"], mH2)))
# X1: correzione locale (vis), trascritti, esportazione Xenium (raw), Visium HD di X1 con StarDist (XVfull)
for d in sorted(glob.glob(f"{CF.ROOT}/S5/xen/X1_*")):
    p = json.load(open(f"{d}/prep.json")); c0 = p["c0"]
    v = pd.read_parquet(f"{d}/vis.parquet", columns=["c"]); add("X1 vis (correzione)", d, (v.c.to_numpy() + c0 + 0.5) * 2.0, mX1)
    t = pd.read_parquet(f"{d}/tx.parquet", columns=["c"]); add("X1 transcripts", d, (np.floor(t.c.to_numpy() + c0 + 0.5) + 0.5) * 2.0, mX1)
    if os.path.exists(f"{d}/raw/bins.parquet"): add("X1 XB bins", d, (pd.read_parquet(f"{d}/raw/bins.parquet", columns=["col"]).col.to_numpy() + 0.5) * 2.0, mX1)
for d in sorted(glob.glob(f"{CF.ROOT}/S5/runs/XVfull/X1_*")):
    add("X1 XVfull bins", d, (pd.read_parquet(f"{d}/bins.parquet", columns=["col"]).col.to_numpy() + 0.5) * 2.0, mX1)
R = pd.DataFrame(rows)
# provenienza delle righe delle tabelle
prov = []
for j in sorted(glob.glob(f"{CF.ROOT}/jobs/*.tsv")):
    if j.endswith("_md5.tsv"): continue
    for r in open(j).read().splitlines():
        if not r: continue
        a = r.split("\t"); prov.append(dict(list=os.path.basename(j), arm=a[0], unit=a[1], run_dir=a[2], under_root=CF.under(a[2], CF.ROOT),
                                            label_ok=(a[1][:3] in ("H2c", "H1c") if CF.MODE == "hold" else True)))
P = pd.DataFrame(prov)
g = {"mode": CF.MODE, "m_H2": mH2, "m_X1": mX1, "n_files": int(len(R)), "n_bad": int((~R.ok).sum()) if len(R) else 0,
     "x_min_H2": float(R[R.kind.str.startswith("H2")].x_min_um.min()) if len(R) and R.kind.str.startswith("H2").any() else None,
     "x_min_X1": float(R[R.kind.str.startswith("X1")].x_min_um.min()) if len(R) and R.kind.str.startswith("X1").any() else None,
     "n_rows_lists": int(len(P)), "n_rows_outside_root": int((~P.under_root).sum()) if len(P) else 0, "n_bad_labels": int((~P.label_ok).sum()) if len(P) else 0}
g["pass"] = bool(g["n_bad"] == 0 and g["n_rows_outside_root"] == 0 and g["n_bad_labels"] == 0)
CF.dump(dict(g, files=R.to_dict("records")), f"{CF.RES}/G-HALF.json"); print(json.dumps(g))
