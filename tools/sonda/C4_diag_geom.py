"""tools/sonda/C4_diag_geom.py - costruzione 4 (docs/costruzione/REGOLA_C4.md): bilancio dell'errore di A5, sola lettura.
Per braccio (X1 vero, B banale, Ynuc, Ysub; dopo il calcolo anche Ygeo, Ypos) e area: conteggi di G_p per metodo relativi a E-area e guadagno
(dai cells.parquet di A5), vittorie per coppia; rapporto b2c / E-naive sui conteggi dei geni di ENACT, su tutte le cellule e sulle tenute, e per
distanza dal nucleo vicino; profilo radiale degli UMI attorno ai nuclei; disposizione (vicini) e forma (allungamento) dei nuclei.
Uscite: results/costruzione/C4/diag/*.csv. Uso: .venv/bin/python -B tools/sonda/C4_diag_geom.py [bracci,..]"""
import sys, os, json, glob, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy import ndimage as ndi
M = "/mnt/micron/geo_spatialtrans"; REPO = os.path.expanduser("~/2025.geo_spatialtrans"); OUT = f"{REPO}/results/costruzione/C4/diag"
METH = ["E-naive", "E-area", "E-gene", "E-cluster", "b2c"]
A5DIR = {"X1": f"{M}/S8_sonda/X1/*", "B": f"{M}/S8_sonda/B/*", "Ynuc": f"{M}/C1_costr/A5/Ynuc/*", "Ysub": f"{M}/C3_costr/A5/Ysub/*",
         "Ygeo": f"{M}/C4_costr/A5/Ygeo/*", "Ypos": f"{M}/C4_costr/A5/Ypos/*"}
NNB = [0, 5, 6, 7, 8, 9, 10, 12, 15, 99]; RINGS = [(0, .5), (.5, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 4.5), (4.5, 6.5), (6.5, 99)]
RN = ["d0", "d1", "d2", "d3", "d4", "d5-6", "d7+"]
tis = lambda s: "tumour" if "tumour" in s else "stroma"

def load_area(d):
    b = pd.read_parquet(f"{d}/bins.parquet"); g = pd.read_csv(f"{d}/genes.tsv", header=None)[0].astype(str).to_numpy()
    T = pd.read_parquet(f"{d}/X.parquet"); X = sp.csr_matrix((T.n.to_numpy().astype(float), (T.bin.to_numpy(), T.gene.to_numpy())), shape=(len(b), len(g)))
    return b, g, X

def nuclei(b):
    lab = b.label.to_numpy(); m = lab > 0
    df = pd.DataFrame({"l": lab[m], "x": b.x_um.to_numpy()[m], "y": b.y_um.to_numpy()[m]})
    c = df.groupby("l").agg(x=("x", "mean"), y=("y", "mean"), nb=("x", "size"))
    dd, _ = cKDTree(c[["x", "y"]].values).query(c[["x", "y"]].values, k=4); c["nn1"] = dd[:, 1]; c["nn3"] = dd[:, 3]
    df = df.join(c[["x", "y"]], on="l", rsuffix="_c"); df["xx"] = (df.x - df.x_c) ** 2; df["yy"] = (df.y - df.y_c) ** 2; df["xy"] = (df.x - df.x_c) * (df.y - df.y_c)
    s = df.groupby("l")[["xx", "yy", "xy"]].mean(); tr = s.xx + s.yy; det = s.xx * s.yy - s.xy ** 2; dsc = np.sqrt(np.maximum(tr ** 2 / 4 - det, 0))
    c["ar"] = np.sqrt((tr / 2 + dsc) / np.maximum(tr / 2 - dsc, 1e-9)); c.loc[c.nb < 4, "ar"] = np.nan
    return c

def radial(b, X):
    cnt = np.asarray(X.sum(axis=1)).ravel(); r = b.row.to_numpy() - b.row.min(); cc = b.col.to_numpy() - b.col.min()
    lab = np.zeros((r.max() + 1, cc.max() + 1), np.int64); lab[r, cc] = b.label.to_numpy(); C = np.full(lab.shape, np.nan); C[r, cc] = cnt
    it = np.zeros(lab.shape, bool); it[r, cc] = b.in_tissue.to_numpy().astype(bool); dist = ndi.distance_transform_edt(lab == 0)
    return {n: float(np.nanmean(C[(dist >= lo) & (dist < hi) & it])) for n, (lo, hi) in zip(RN, RINGS)}

def per_cell(cd, b, g, X):
    nv = pd.read_csv(f"{cd}/enact/naive/assign/patch_0_0.csv", index_col=0); lk = pd.read_csv(f"{cd}/enact/naive/lookup/patch_0_0.csv", index_col=0)
    ids = lk["id"].astype(str).str[1:].astype(int).to_numpy(); gs = [x for x in nv.columns if x in set(g)]
    Xs = np.asarray(X[:, pd.Index(g).get_indexer(gs)].sum(axis=1)).ravel(); e = np.load(f"{cd}/exp_b2c.npy")
    c = nuclei(b); c["b2c"] = pd.Series(Xs).groupby(e).sum().reindex(c.index).fillna(0); c["naive"] = pd.Series(nv[gs].sum(axis=1).to_numpy(), index=ids).reindex(c.index)
    c["kept"] = c.index.isin(set(pd.read_parquet(f"{cd}/cells.parquet").label.to_numpy())); return c.dropna(subset=["naive"])

def main(arms):
    os.makedirs(OUT, exist_ok=True); U, C, R = [], [], []
    for arm in [a for a in arms if a in A5DIR]:
        for cd in sorted(glob.glob(A5DIR[arm])):
            if not os.path.exists(f"{cd}/cells.parquet"): continue
            u = os.path.basename(cd); d = json.load(open(f"{cd}/unit.json"))["d"]; cl = pd.read_parquet(f"{cd}/cells.parquet")
            row = dict(arm=arm, unit=u, tissue=tis(u), n_kept=len(cl), truth=cl.truth_panel.mean())
            for m in METH: row[f"cnt_{m}"] = cl[f"panel_{m}"].mean(); row[f"gain_{m}"] = (cl[f"cos_{m}"] - cl[f"cosshuf_{m}"]).mean()
            if arm == "B" and not u.endswith("_k0"): U.append(row); continue          # geometria: un seme del banale basta
            b, g, X = load_area(d); c = per_cell(cd, b, g, X); c["arm"] = arm; c["unit"] = u; c["tissue"] = tis(u); C.append(c)
            row.update(ratio_all=c.b2c.sum() / c.naive.sum(), ratio_kept=c[c.kept].b2c.sum() / c[c.kept].naive.sum(), n_nuc=len(c), nn1=c.nn1.median(),
                       nn3=c.nn3.median(), frac_nn1_lt6=(c.nn1 < 6).mean(), ar_med=c.ar.median(), frac_ar_gt2=(c.ar > 2).mean(), nucbins_med=c.nb.median())
            U.append(row); R.append(dict(arm=arm, unit=u, tissue=tis(u), **radial(b, X)))
    for src, real in (("H2real", f"{M}/S3_sonda/runs/V/H2_*"), ("H1real", f"{M}/S3_sonda/runs/T/H1_*")):
        if src not in arms: continue
        for d in sorted(glob.glob(real)):
            b, g, X = load_area(d); c = nuclei(b); u = os.path.basename(d)
            U.append(dict(arm=src, unit=u, tissue=tis(u), n_nuc=len(c), nn1=c.nn1.median(), nn3=c.nn3.median(), frac_nn1_lt6=(c.nn1 < 6).mean(),
                          ar_med=c.ar.median(), frac_ar_gt2=(c.ar > 2).mean(), nucbins_med=c.nb.median()))
            R.append(dict(arm=src, unit=u, tissue=tis(u), **radial(b, X)))
    U = pd.DataFrame(U); C = pd.concat(C, ignore_index=True); R = pd.DataFrame(R); tag = "_".join(arms)
    for m in METH: U[f"rel_{m}"] = U[f"cnt_{m}"] / U["cnt_E-area"] if f"cnt_{m}" in U else np.nan
    U.to_csv(f"{OUT}/per_unit_{tag}.csv", index=False); R.to_csv(f"{OUT}/radial_{tag}.csv", index=False)
    C["nnb"] = pd.cut(C.nn1, NNB).astype(str)
    rows = []
    for (arm, t, nb_), s in C.groupby(["arm", "tissue", "nnb"]):
        rows.append(dict(arm=arm, tissue=t, nnb=nb_, n_all=len(s), ratio_all=s.b2c.sum() / s.naive.sum(), n_kept=int(s.kept.sum()),
                         ratio_kept=s[s.kept].b2c.sum() / s[s.kept].naive.sum() if s.kept.any() else np.nan))
    pd.DataFrame(rows).to_csv(f"{OUT}/ratio_by_nn_{tag}.csv", index=False)
    wins = []
    for (arm, t), s in U[U["cnt_E-area"].notna()].groupby(["arm", "tissue"]):
        wins.append(dict(arm=arm, tissue=t, n=len(s), cluster_gt_area=int((s["gain_E-cluster"] > s["gain_E-area"]).sum()),
                         b2c_gt_naive=int((s["gain_b2c"] > s["gain_E-naive"]).sum()), b2c_gt_gene=int((s["gain_b2c"] > s["gain_E-gene"]).sum())))
    pd.DataFrame(wins).to_csv(f"{OUT}/pair_wins_{tag}.csv", index=False)
    cols = ["n_kept", "rel_E-naive", "rel_E-gene", "rel_E-cluster", "rel_b2c", "ratio_all", "ratio_kept", "nn1", "frac_nn1_lt6", "nn3", "ar_med", "frac_ar_gt2", "nucbins_med"]
    print(U.groupby(["arm", "tissue"])[[c for c in cols if c in U]].mean().round(3).to_string()); print(pd.DataFrame(wins).to_string())
    g = R.groupby(["arm", "tissue"])[RN].mean(); print(g.div(g["d0"], axis=0).round(3).to_string())

if __name__ == "__main__":
    main(sys.argv[1].split(",") if len(sys.argv) > 1 else ["X1", "B", "Ynuc", "Ysub", "H2real", "H1real"])
