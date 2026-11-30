"""tools/sonda/C5_full_ct.py - costruzione 5, parte 2, F4 catena C: tools/sonda/S9_celltypist.py (invariato, cmd_unit) sulle aree del Ysub rigenerato,
con le uscite di bin2cell e RCTD della catena HLCA di F2 lette in sola lettura da $C5F_ROOT/runs/Ysub/<unita'>_k0 (come S9 leggeva quelle di oggi).
Cambiano solo: OUT ($C5F_ROOT/C), la cartella dell'unita' (load_unit) e la riga di metadati (row_of: arm Ysub, genes all, A, unit = run = H2_<t>_<k>,
set Ysub, k 0, come tools/sonda/S3_table.py sulla catena di F2). rerun: S9_celltypist.cmd_unit su un'unita' di S9 in $C5F_ROOT/C_rerun (cancello
G-FULL F4, CellTypist rieseguito identico). table: tabella delle righe Ysub nel formato di cmd_table (colonne COLS).
Uso: .venv-enact/bin/python -B tools/sonda/C5_full_ct.py unit <H2_t_k> | rerun <arm> <run> | table <out_csv>"""
import os, sys, glob, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C5_full_common as F, S9_celltypist as CT
_load, _row = CT.load_unit, CT.row_of
def load_unit(arm, run):
    if arm != "Ysub": return _load(arm, run)
    d = f"{F.ROOT}/runs/Ysub/{run}_k0"; bins, genes, X = CT.L.load_area(d); assert os.path.exists(f"{d}/exp_labels_expanded.npy")
    exp = np.load(f"{d}/exp_labels_expanded.npy"); cells = pd.read_parquet(f"{d}/cells.parquet"); return d, bins, genes, X, exp, cells
def row_of(arm, run):
    if arm != "Ysub": return _row(arm, run)
    t = run.split("_")[1]; return pd.Series({"arm": "Ysub", "genes": "all", "A": t, "unit": run, "run": run, "set": "Ysub", "k": "0"})
CT.load_unit, CT.row_of = load_unit, row_of
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "unit": CT.OUT = f"{F.ROOT}/C"; CT.cmd_unit("Ysub", a[1])
    elif a[0] == "rerun": CT.OUT = f"{F.ROOT}/C_rerun"; CT.cmd_unit(a[1], a[2])
    elif a[0] == "table":
        rows = []
        for f in sorted(glob.glob(f"{F.ROOT}/C/Ysub/*.json")): r = json.load(open(f)); r.pop("diag"); rows.append(r)
        U = pd.DataFrame(rows)[CT.COLS]
        for c_ in CT.META: U[c_] = U[c_].astype(str)
        U = U.sort_values(["arm", "A", "run"]).reset_index(drop=True); U.to_csv(a[1], index=False)
        print("table C Ysub:", U.groupby(["arm", "A"]).size().to_dict(), "missing M:", int(U[["M1", "M2", "M3", "M4", "M5", "M6"]].isna().sum().sum()))
