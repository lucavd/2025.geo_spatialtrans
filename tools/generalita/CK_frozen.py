"""tools/generalita/CK_frozen.py - prova sigillata su rene e fegato, cancello G-FROZEN (docs/costruzione/REGOLA_C11.md, «Cancelli»).
Parte 1: git diff vuoto dei file congelati (CK_common.frozen_files: CG_common.FROZEN, tools/costruzione/C8_*.py, C8_run.sh, C7_common.py, C7_D.py,
tools/generalita/CG_*; tools/sonda/C1_params.py e' in tools/sonda) fra il commit della regola (337ea99) e l'albero di lavoro, e nessun file
congelato modificato o nuovo (git status).
Parte 2 (CK_TISSUE=lung, CK_ROOT = $M/CK_run/frozen_check): il driver nuovo con le radici e il riferimento del polmone rigenera
  - l'unita' Ysub H2_tumour_1_k0 della conferma (CF_run) e le misure della sua catena (H2c_tumour_1);
  - l'unita' Yreg H2_tumour_1_k0 di C8 (C8_run/lung) e le misure della sua catena, partendo dal Ysub rigenerato;
  confronto come tools/generalita/CG_frozen.py: md5 identici, oppure JSON senza i campi di tempo entro 1e-12 (C5_full_common.maxdiff).
Controlli positivi sui passi nuovi del driver (sovrascritture e exec), contro i file di sviluppo e della conferma: esportazione di V e P di
H2_tumour_1 (S3_export con ARM esteso; ritaglio rigenerato; segmentazione di S3_sonda copiata, perche' StarDist su questo server gira su CPU e la
segmentazione originale e' della GPU), parametri del banale del solo tumour e B H2_tumour_1_k0 (S3_Bparams con exec), profilo intorno al nucleo,
h del tumour (S3b_h con exec) contro results/conferma/h_L.csv, metro (CK_D dpos) contro D_conferma.json, stimatore dello sfasamento contro la
revisione di C7 (entro 1e-9).
Uscita: results/generalita/CK/G-FROZEN.json e .csv. Uso: CK_TISSUE=lung .venv/bin/python -B tools/generalita/CK_frozen.py"""
import os, sys, json, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CK_common as CK
import numpy as np, pandas as pd
assert CK.LUNG, "G-FROZEN, parte 2: CK_TISSUE=lung"
import C5_full_common as F5
CF, S3, C8R, Rt = CK.CF, f"{CK.M}/S3_sonda", f"{CK.C8RUN}/lung", CK.ROOT; rows = []
def rec(group, name, kind, ok, value=""): rows.append(dict(group=group, item=name, kind=kind, ok=bool(ok), value=str(value)))
def md5eq(group, a, b, name=None):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, name or os.path.basename(a), "md5", False, f"mancante: {a if not os.path.exists(a) else b}"); return
    ma, mb = CK.md5(a), CK.md5(b); rec(group, name or os.path.basename(a), "md5", ma == mb, ma)
def jsoneq(group, a, b, skip=(), name=None):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, name or os.path.basename(a), "json", False, "mancante"); return
    md, bad = F5.maxdiff(json.load(open(a)), json.load(open(b)), skip=skip)
    rec(group, name or os.path.basename(a), f"json max|diff| (senza {','.join(skip)})", md <= 1e-12 and not bad, f"{md:.3g} {bad[:3]}")
def npzeq(group, a, b):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, os.path.basename(a), "npz", False, "mancante"); return
    za, zb = np.load(a), np.load(b); ok = set(za.files) == set(zb.files) and all(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind in "fc") for k in za.files)
    rec(group, os.path.basename(a), "npz arrays", ok)
def flag(group, name, path, key="pass"):
    ok = os.path.exists(path) and bool(json.load(open(path)).get(key)); rec(group, name, "json pass", ok, path)

# parte 1
ff = CK.frozen_files()
d = subprocess.run(["git", "-C", CK.REPO, "diff", "--stat", CK.RULE_COMMIT, "--"] + ff, capture_output=True, text=True)
rec("parte 1", f"git diff --stat {CK.RULE_COMMIT} (albero di lavoro), {len(ff)} file", "git", d.returncode == 0 and d.stdout.strip() == "", d.stdout.strip()[-300:])
d2 = subprocess.run(["git", "-C", CK.REPO, "diff", "--stat", CK.RULE_COMMIT, "HEAD", "--"] + ff, capture_output=True, text=True)
rec("parte 1", f"git diff --stat {CK.RULE_COMMIT} HEAD", "git", d2.returncode == 0 and d2.stdout.strip() == "", d2.stdout.strip()[-300:])
s = subprocess.run(["git", "-C", CK.REPO, "status", "--porcelain", "--"] + CK.FROZEN_SPECS, capture_output=True, text=True)
rec("parte 1", "git status dei congelati", "git", s.returncode == 0 and s.stdout.strip() == "", s.stdout.strip()[-300:])
# parte 2: Ysub e catena (conferma)
u = "H2_tumour_1_k0"; lab = "H2c_tumour_1"; a, b = f"{Rt}/runs/Ysub/{u}", f"{CF}/runs/Ysub/{u}"
for fn in ("X.parquet", "bins.parquet", "cells.parquet", "territory.npy", "cell_truth.npz", "genes.tsv", "cells_src.parquet", "C3_check.json"): md5eq(f"Ysub {u}", f"{a}/{fn}", f"{b}/{fn}")
jsoneq(f"Ysub {u}", f"{a}/S4_check.json", f"{b}/S4_check.json", skip=("sec",)); jsoneq(f"Ysub {u}", f"{a}/export.json", f"{b}/export.json", skip=("sec",))
CHAIN_MD5 = ("exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx", "rctd_blocks.csv", "labels_transferred.parquet", "cells_label.parquet")
jsoneq(f"catena Ysub {lab}", f"{Rt}/measures/Ysub/{lab}.json", f"{CF}/measures/Ysub/{lab}.json", skip=("b2c_sec", "rctd_sec", "measures_sec"))
for fn in CHAIN_MD5: md5eq(f"catena Ysub {lab}", f"{a}/{fn}", f"{b}/{fn}")
for fn in ("b2c_label.json", "rctd.json"): jsoneq(f"catena Ysub {lab}", f"{a}/{fn}", f"{b}/{fn}", skip=("sec",))
# parte 2: Yreg e catena (C8)
a, b = f"{Rt}/runs/Yreg/{u}", f"{C8R}/runs/Yreg/{u}"
for fn in ("bins.parquet", "X.parquet", "cells.parquet", "territory.npy", "cell_truth.npz", "genes.tsv", "cells_src.parquet", "C3_check.json"): md5eq(f"Yreg {u}", f"{a}/{fn}", f"{b}/{fn}")
for fn in ("S4_check.json", "export.json"): jsoneq(f"Yreg {u}", f"{a}/{fn}", f"{b}/{fn}", skip=("sec",))
ja, jb = json.load(open(f"{a}.apply.json")), json.load(open(f"{b}.apply.json"))
rec(f"Yreg {u}", "apply.json: dr, dc, kind, files", "json", all(ja[k] == jb[k] for k in ("dr", "dc", "kind", "files", "force")), f"dr={ja['dr']} dc={ja['dc']}")
jsoneq(f"catena Yreg {lab}", f"{Rt}/measures/Yreg/{lab}.json", f"{C8R}/measures/Yreg/{lab}.json", skip=("b2c_sec", "rctd_sec", "measures_sec"))
for fn in CHAIN_MD5: md5eq(f"catena Yreg {lab}", f"{a}/{fn}", f"{b}/{fn}")
for fn in ("b2c_label.json", "rctd.json"): jsoneq(f"catena Yreg {lab}", f"{a}/{fn}", f"{b}/{fn}", skip=("sec",))
# controlli positivi
x = f"{Rt}/xchk"
for fn in ("bins.parquet", "X.parquet", "genes.tsv", "cells.parquet"): md5eq("esportazione V H2_tumour_1", f"{x}/runs/V/H2_tumour_1/{fn}", f"{S3}/runs/V/H2_tumour_1/{fn}")
jsoneq("esportazione V H2_tumour_1", f"{x}/runs/V/H2_tumour_1/export.json", f"{S3}/runs/V/H2_tumour_1/export.json", skip=("sec_export",))
jsoneq("esportazione V H2_tumour_1", f"{x}/seg/H2_tumour_1/crop.json", f"{S3}/seg/H2_tumour_1/crop.json")
md5eq("esportazione V H2_tumour_1", f"{x}/seg/H2_tumour_1/roi.tif", f"{S3}/seg/H2_tumour_1/roi.tif")
md5eq("P H2_tumour_1", f"{x}/runs/P/H2_tumour_1/X.parquet", f"{S3}/runs/P/H2_tumour_1/X.parquet")
jsoneq("P H2_tumour_1", f"{x}/runs/P/H2_tumour_1/export.json", f"{S3}/runs/P/H2_tumour_1/export.json", skip=("sec_export",))
bb = f"{Rt}/bchk"
npzeq("parametri di B (tumour)", f"{bb}/B/params_tumour.npz", f"{CF}/B/params_tumour.npz"); md5eq("parametri di B (tumour)", f"{bb}/B/params_tumour.json", f"{CF}/B/params_tumour.json")
for fn in ("X.parquet", "bins.parquet", "cells.parquet"): md5eq("B H2_tumour_1_k0", f"{bb}/runs/B/H2_tumour_1_k0/{fn}", f"{CF}/runs/B/H2_tumour_1_k0/{fn}")
jsoneq("B H2_tumour_1_k0", f"{bb}/runs/B/H2_tumour_1_k0/B_check.json", f"{CF}/runs/B/H2_tumour_1_k0/B_check.json", skip=("sec", "src"))
md5eq("profilo intorno al nucleo", f"{Rt}/C1check/params/nuc_profile_tumour.json", f"{CF}/C1/params/nuc_profile_tumour.json")
hp = f"{Rt}/hchk/h_L.csv"
if os.path.exists(hp):
    A_, B_ = pd.read_csv(hp), pd.read_csv(f"{CK.REPO}/results/conferma/h_L.csv"); B_ = B_[B_.A == "tumour"].reset_index(drop=True)
    num = [c for c in A_.columns if A_[c].dtype.kind in "fi"]
    ok = list(A_.columns) == list(B_.columns) and A_.shape == B_.shape and float((A_[num] - B_[num]).abs().max().max()) <= 1e-12 and bool((A_.drop(columns=num) == B_.drop(columns=num)).all().all())
    rec("h (exec)", "h_L.csv tumour = results/conferma/h_L.csv", "csv", ok, hp)
else: rec("h (exec)", "h_L.csv", "csv", False, "mancante")
flag("metro (CK_D dpos)", "D, se, (ii) del gruppo tumour = D_conferma.json", f"{Rt}/dpos/dpos.json")
flag("stimatore dello sfasamento", "C8_shiftest su CF_run V H2_tumour_1 = grev_area_shifts.csv", f"{Rt}/shiftpos/shiftpos.json")
T = pd.DataFrame(rows); T.to_csv(CK.out(CK.gate_path("G-FROZEN.csv")), index=False)
by = T.groupby("group").ok.agg(["sum", "count"]).reset_index()
g = {"gate": "G-FROZEN", "rule": "docs/costruzione/REGOLA_C11.md", "pass": bool(T.ok.all()), "n": int(len(T)), "n_ok": int(T.ok.sum()), "rule_commit": CK.RULE_COMMIT,
     "frozen_files": len(ff), "root": Rt, "failing": T[~T.ok].to_dict("records"), "by_group": by.to_dict("records")}
CK.dump(g, CK.gate_path("G-FROZEN.json")); print(json.dumps({k: g[k] for k in ("pass", "n", "n_ok")}))
for r in g["failing"]: print("FAIL", r)
