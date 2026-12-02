"""tools/costruzione/C7_regdiag_areas.py - C7, controllo sulla catena congelata: nelle aree vere V del metro D (polmone CF_run, colon
CG_run) i nuclei StarDist dell'H&E (bins.parquet, label > 0) sono allineati con l'RNA? Correlazione incrociata fra UMI per quadratino da 2 um
e indicatore di nucleo, spostamenti interi -10..10 quadratini (-20..20 um), solo quadratini in tessuto. Descrittiva: nessuna misura M.
Uso: .venv/bin/python -B tools/costruzione/C7_regdiag_areas.py <out.csv>"""
import sys, glob, os, numpy as np, pandas as pd
K = 10
def grid(A):
    b = pd.read_parquet(A + "/bins.parquet"); X = pd.read_parquet(A + "/X.parquet")
    if "bin" in X.columns and "n" in X.columns:
        u = X.groupby("bin")["n"].sum()
    elif "bin_id" in X.columns:
        cnt = [c for c in X.columns if c not in ("bin_id", "gene", "gene_id", "g")]
        u = X.groupby("bin_id")[cnt[-1]].sum() if cnt else X.groupby("bin_id").size()
    else:
        u = pd.Series(np.asarray(X.sum(axis=1)).ravel(), index=b.bin_id.values[: len(X)])
    b["u"] = b.bin_id.map(u).fillna(0.0)
    r0, c0 = b.row.min(), b.col.min(); n0, n1 = b.row.max() - r0 + 1, b.col.max() - c0 + 1
    U = np.zeros((n0, n1)); N = np.zeros((n0, n1)); T = np.zeros((n0, n1), bool)
    U[b.row - r0, b.col - c0] = b.u; N[b.row - r0, b.col - c0] = b.label > 0; T[b.row - r0, b.col - c0] = b.in_tissue
    return U, N, T, list(X.columns)[:4]
def one(A, key):
    U, N, T, xc = grid(A); n0, n1 = U.shape; best, out = None, {}
    for dr in range(-K, K + 1):
        for dc in range(-K, K + 1):
            us = U[K + dr: n0 - K + dr, K + dc: n1 - K + dc]; ns = N[K: n0 - K, K: n1 - K]
            m = T[K + dr: n0 - K + dr, K + dc: n1 - K + dc] & T[K: n0 - K, K: n1 - K]
            r = np.corrcoef(us[m], ns[m])[0, 1]; out[(dr, dc)] = r
            if best is None or r > best[2]: best = (dr, dc, r)
    return dict(key=key, area=os.path.basename(A), peak_dr_um=2.0 * best[0], peak_dc_um=2.0 * best[1], r_peak=best[2], r_zero=out[(0, 0)],
                nuc_frac=float(N[T].mean()), X_cols=";".join(map(str, xc)))
rows = []
for key, pat in (("lung_Ysub", "/mnt/micron/geo_spatialtrans/CF_run/runs/Ysub/*"), ("colon_Ysub", "/mnt/micron/geo_spatialtrans/CG_run/runs/Ysub/*")):
    for A in sorted(glob.glob(pat)):
        if os.path.exists(A + "/bins.parquet"): rows.append(one(A, key))
D = pd.DataFrame(rows); D.to_csv(sys.argv[1], index=False)
print(D[["key", "area", "peak_dr_um", "peak_dc_um", "r_zero", "r_peak", "nuc_frac"]].round(3).to_string(index=False)); print("Xcols", D.X_cols.iloc[0])
