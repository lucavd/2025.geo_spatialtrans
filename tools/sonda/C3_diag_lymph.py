"""tools/sonda/C3_diag_lymph.py - C3, diagnostica descrittiva prima della regola: nelle cellule (nuclei allargati) con tipo trasferito
linfoide, quota di UMI dei marcatori di altri tipi e dei soli marcatori dei fibroblasti, per quartile di UMI della cellula e per quota di
vicini fibroblastici (nuclei entro 15 um, tipi trasferiti); quadratini per cellula allargata e distanza dal nucleo vicino piu' prossimo.
Bracci V, Ynuc, Ycp. Solo lettura. Uso: .venv-b2c/bin/python -B tools/sonda/C3_diag_lymph.py <out_dir>"""
import sys, os, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools")); import F3_3_common as L
G = "/mnt/micron/geo_spatialtrans"; L.REF = G + "/S3_sonda/ref"
DIRS = {"V": G + "/S3_sonda/runs/V/H2_{t}_{k}", "Ynuc": G + "/C1_costr/runs/Ynuc/H2_{t}_{k}_k0", "Ycp": G + "/C2_costr/runs/Ycp/H2_{t}_{k}_k0"}
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
mk = pd.read_csv(L.REF + "/markers_L.csv"); types = sorted(mk.cell_type.unique()); R = []
for a, dp in DIRS.items():
    for t in ["tumour", "stroma"]:
        for k in range(1, 6):
            d = dp.format(t=t, k=k); bins, genes, X = L.load_area(d); exp = L.expand(d, bins, genes, X, f"{d}/exp_labels_expanded.npy")
            nuc = bins["label"].to_numpy().astype(np.int64); xb, yb = bins.x_um.to_numpy(), bins.y_um.to_numpy()
            tl = pd.read_parquet(d + "/labels_transferred.parquet"); cts = pd.Series(tl.cell_type.to_numpy(), index=tl.label.to_numpy())
            gidx = pd.Series(np.arange(len(genes)), index=genes); m2 = mk[mk.gene.isin(gidx.index)]
            Mmat = np.zeros((len(genes), len(types)))
            for j, ty in enumerate(types): Mmat[gidx.reindex(m2.gene[m2.cell_type == ty]).dropna().astype(int).to_numpy(), j] = 1
            ids = np.unique(nuc[nuc > 0]); pos = pd.Series(np.arange(len(ids)), index=ids)
            seln = nuc > 0; inv = pos.reindex(nuc[seln]).to_numpy()
            cx = np.bincount(inv, weights=xb[seln], minlength=len(ids)) / np.bincount(inv, minlength=len(ids))
            cy = np.bincount(inv, weights=yb[seln], minlength=len(ids)) / np.bincount(inv, minlength=len(ids))
            sel = np.isin(exp, ids); I = sp.csr_matrix((np.ones(sel.sum()), (pos.reindex(exp[sel]).to_numpy(), np.flatnonzero(sel))), shape=(len(ids), len(bins)))
            C = I @ X; u = np.asarray(C.sum(axis=1)).ravel(); MU = np.asarray(C @ Mmat); nbx = np.asarray(I.sum(axis=1)).ravel()
            ct = cts.reindex(ids).to_numpy(); tree = cKDTree(np.c_[cx, cy]); dd, _ = tree.query(np.c_[cx, cy], k=2)
            nbrs = tree.query_ball_point(np.c_[cx, cy], r=15.0)
            jl = types.index("Lymphoid"); jf = types.index("Fibroblast lineage")
            for i in np.flatnonzero(ct == "Lymphoid"):
                tot = MU[i].sum()
                if tot < 5: continue
                nn = [j for j in nbrs[i] if j != i]; nt = ct[nn] if nn else np.array([])
                R.append(dict(arm=a, A=t, k=k, umi=u[i], n_exp_bins=nbx[i], nn_dist=dd[i, 1], other=1 - MU[i, jl] / tot, fibro=MU[i, jf] / tot,
                              n_nbr=len(nn), fibro_nbr=float(np.mean(nt == "Fibroblast lineage")) if len(nn) else np.nan,
                              lymph_nbr=float(np.mean(nt == "Lymphoid")) if len(nn) else np.nan))
D = pd.DataFrame(R); D.to_parquet(out + "/lymph_cells.parquet", index=False)
pd.set_option("display.width", 200)
for A in ["stroma", "tumour"]:
    x = D[D.A == A].copy()
    print("\n" + A + ": medie per braccio"); print(x.groupby("arm")[["umi", "n_exp_bins", "nn_dist", "other", "fibro", "n_nbr", "fibro_nbr", "lymph_nbr"]].mean().round(3).to_string())
    x["umi_q"] = x.groupby("arm").umi.transform(lambda s: pd.qcut(s, 4, labels=False, duplicates="drop"))
    print(A + ": quota di altri marcatori per quartile di UMI (colonne)"); print(x.pivot_table(index="arm", columns="umi_q", values="other").round(3).to_string())
    x["fn"] = pd.cut(x.fibro_nbr, [-0.01, 0.0, 0.25, 0.5, 1.0], labels=["0", "0-.25", ".25-.5", ".5-1"])
    print(A + ": quota di marcatori dei fibroblasti per quota di vicini fibroblastici"); print(x.pivot_table(index="arm", columns="fn", values="fibro", observed=False).round(3).to_string())
    print(x.pivot_table(index="arm", columns="fn", values="umi", aggfunc="count", observed=False).to_string())
