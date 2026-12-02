"""tools/generalita/CG_frozen.py - prova sul colon, cancello G-FROZEN (docs/generalita/REGOLA_CG.md, «Cancelli»).
Parte 1: git diff vuoto dei file congelati (CG_common.FROZEN) fra il commit della regola (8f0a709) e HEAD, e nessun file congelato modificato o nuovo.
Parte 2 (CG_MODE=lung, CG_ROOT = cartella di prova): il driver del colon con le radici e il riferimento del polmone della conferma rigenera
l'unita' H2c_tumour_1 di CF_run: file di Ysub e misure della catena (md5 identici, oppure JSON senza i campi di tempo e di percorso entro 1e-12;
regole di confronto di tools/conferma/CF_frozen_check.py). Controlli positivi in piu' sui passi nuovi del driver, contro i file di sviluppo e della
conferma: regola delle aree con exec (areas_H2.csv), esportazione di V e P di H2_tumour_1 (S3_sonda), parametri e simulazione del banale
(CF_run/B, CF_run/runs/B/H2_tumour_1_k0), profilo intorno al nucleo (CF_run/C1/params).
Uscita: <CG_RES>/G-FROZEN.json e .csv. Uso: CG_MODE=lung CG_ROOT=<prova> CG_RES=<prova>/results .venv/bin/python -B tools/generalita/CG_frozen.py"""
import os, sys, json, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CG_common as CG
import numpy as np, pandas as pd
assert CG.MODE == "lung", "G-FROZEN, parte 2: CG_MODE=lung"
import C5_full_common as F5
CF = CG.CF; S3 = f"{CG.M}/S3_sonda"; Rt = CG.ROOT; rows = []
def rec(group, name, kind, ok, value=""): rows.append(dict(group=group, item=name, kind=kind, ok=bool(ok), value=str(value)))
def md5eq(group, a, b, name=None):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, name or os.path.basename(a), "md5", False, f"mancante: {a if not os.path.exists(a) else b}"); return
    ma, mb = CG.md5(a), CG.md5(b); rec(group, name or os.path.basename(a), "md5", ma == mb, ma)
def jsoneq(group, a, b, skip=(), name=None):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, name or os.path.basename(a), "json", False, "mancante"); return
    md, bad = F5.maxdiff(json.load(open(a)), json.load(open(b)), skip=skip); rec(group, name or os.path.basename(a), f"json max|diff| (senza {','.join(skip)})", md <= 1e-12 and not bad, f"{md:.3g} {bad[:3]}")
def npzeq(group, a, b):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, os.path.basename(a), "npz", False, "mancante"); return
    za, zb = np.load(a), np.load(b); ok = set(za.files) == set(zb.files) and all(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind in "fc") for k in za.files)
    rec(group, os.path.basename(a), "npz arrays", ok)
# parte 1
d = subprocess.run(["git", "-C", CG.REPO, "diff", "--stat", CG.RULE_COMMIT, "HEAD", "--"] + CG.FROZEN, capture_output=True, text=True)
rec("parte 1", f"git diff {CG.RULE_COMMIT} HEAD", "git", d.returncode == 0 and d.stdout.strip() == "", d.stdout.strip()[-300:])
s = subprocess.run(["git", "-C", CG.REPO, "status", "--porcelain", "--"] + CG.FROZEN, capture_output=True, text=True)
rec("parte 1", "git status dei congelati", "git", s.returncode == 0 and s.stdout.strip() == "", s.stdout.strip()[-300:])
# parte 2: Ysub e catena
u = "H2_tumour_1_k0"; lab = "H2c_tumour_1"; a, b = f"{Rt}/runs/Ysub/{u}", f"{CF}/runs/Ysub/{u}"
for fn in ("X.parquet", "bins.parquet", "cells.parquet", "territory.npy", "cell_truth.npz", "genes.tsv", "cells_src.parquet"): md5eq(f"Ysub {u}", f"{a}/{fn}", f"{b}/{fn}")
jsoneq(f"Ysub {u}", f"{a}/S4_check.json", f"{b}/S4_check.json", skip=("sec",)); jsoneq(f"Ysub {u}", f"{a}/export.json", f"{b}/export.json", skip=("sec",))
jsoneq(f"Ysub {u}", f"{a}/C3_check.json", f"{b}/C3_check.json", skip=("sub_params",))
jsoneq(f"catena {lab}", f"{Rt}/measures/Ysub/{lab}.json", f"{CF}/measures/Ysub/{lab}.json", skip=("b2c_sec", "rctd_sec", "measures_sec"))
for fn in ("exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx", "rctd_blocks.csv", "labels_transferred.parquet", "cells_label.parquet"): md5eq(f"catena {lab}", f"{a}/{fn}", f"{b}/{fn}")
for fn in ("b2c_label.json", "rctd.json"): jsoneq(f"catena {lab}", f"{a}/{fn}", f"{b}/{fn}", skip=("sec",))
# controlli positivi
ac = f"{Rt}/lungpos/areas_check.json"; rec("aree (exec)", "areas_H2.csv e .json = results/sonda/S3", "json", os.path.exists(ac) and json.load(open(ac))["pass"], ac)
x = f"{Rt}/xchk"
for fn in ("bins.parquet", "X.parquet", "genes.tsv", "cells.parquet"): md5eq("esportazione V H2_tumour_1", f"{x}/runs/V/H2_tumour_1/{fn}", f"{S3}/runs/V/H2_tumour_1/{fn}")
jsoneq("esportazione V H2_tumour_1", f"{x}/runs/V/H2_tumour_1/export.json", f"{S3}/runs/V/H2_tumour_1/export.json", skip=("sec_export",))
jsoneq("esportazione V H2_tumour_1", f"{x}/seg/H2_tumour_1/crop.json", f"{S3}/seg/H2_tumour_1/crop.json")
npzeq("esportazione V H2_tumour_1", f"{x}/seg/H2_tumour_1/stardist.npz", f"{S3}/seg/H2_tumour_1/stardist.npz")
md5eq("P H2_tumour_1", f"{x}/runs/P/H2_tumour_1/X.parquet", f"{S3}/runs/P/H2_tumour_1/X.parquet")
jsoneq("P H2_tumour_1", f"{x}/runs/P/H2_tumour_1/export.json", f"{S3}/runs/P/H2_tumour_1/export.json", skip=("sec_export",))
bb = f"{Rt}/bchk"
for t in ("tumour", "stroma"):
    npzeq("parametri di B", f"{bb}/B/params_{t}.npz", f"{CF}/B/params_{t}.npz"); md5eq("parametri di B", f"{bb}/B/params_{t}.json", f"{CF}/B/params_{t}.json")
for fn in ("X.parquet", "bins.parquet", "cells.parquet"): md5eq("B H2_tumour_1_k0", f"{bb}/runs/B/H2_tumour_1_k0/{fn}", f"{CF}/runs/B/H2_tumour_1_k0/{fn}")
jsoneq("B H2_tumour_1_k0", f"{bb}/runs/B/H2_tumour_1_k0/B_check.json", f"{CF}/runs/B/H2_tumour_1_k0/B_check.json", skip=("sec", "src"))
for t in ("tumour", "stroma"): md5eq("profilo intorno al nucleo", f"{Rt}/C1check/params/nuc_profile_{t}.json", f"{CF}/C1/params/nuc_profile_{t}.json")
T = pd.DataFrame(rows); T.to_csv(CG.out(f"{CG.RES}/G-FROZEN.csv"), index=False)
by = T.groupby("group").ok.agg(["sum", "count"]).reset_index()
g = {"pass": bool(T.ok.all()), "n": int(len(T)), "n_ok": int(T.ok.sum()), "rule_commit": CG.RULE_COMMIT, "failing": T[~T.ok].to_dict("records"), "by_group": by.to_dict("records")}
CG.dump(g, f"{CG.RES}/G-FROZEN.json"); print(json.dumps({k: g[k] for k in ("pass", "n", "n_ok")})); print(by.to_string(index=False))
for r in g["failing"]: print("FAIL", r)
