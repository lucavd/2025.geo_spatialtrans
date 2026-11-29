"""tools/sonda/C3_diag_density.py - C3, diagnostica descrittiva prima della regola: per tipo trasferito al nucleo, UMI per quadratino
nel nucleo e nella cellula allargata, quota di UMI dei marcatori di altri tipi nella cellula allargata (M-3 per tipo) e, nei blocchi
da 8 um di M-5 con nucleo linfoide o fibroblastico, quota degli UMI del blocco che sta nella cellula allargata del nucleo.
Bracci V, Ynuc, Gm, Ycp, AE. Solo lettura. Uso: .venv-b2c/bin/python -B tools/sonda/C3_diag_density.py <out_dir>"""
import sys, os, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools")); import F3_3_common as L
G = "/mnt/micron/geo_spatialtrans"; L.REF = G + "/S3_sonda/ref"
DIRS = {"V": G + "/S3_sonda/runs/V/H2_{t}_{k}", "Ynuc": G + "/C1_costr/runs/Ynuc/H2_{t}_{k}_k0", "AE": G + "/S4_sonda/runs/AE/H2_{t}_{k}_k0",
        "Gm": G + "/C2_costr/runs/Gm/H2_{t}_{k}_k0", "Ycp": G + "/C2_costr/runs/Ycp/H2_{t}_{k}_k0"}
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
mk = pd.read_csv(L.REF + "/markers_L.csv"); types = sorted(mk.cell_type.unique()); rows = []; brow = []
for a, dp in DIRS.items():
    for t in ["tumour", "stroma"]:
        for k in range(1, 6):
            d = dp.format(t=t, k=k); bins, genes, X = L.load_area(d); exp = L.expand(d, bins, genes, X, f"{d}/exp_labels_expanded.npy")
            umi = np.asarray(X.sum(axis=1)).ravel(); nuc = bins["label"].to_numpy().astype(np.int64)
            tl = pd.read_parquet(d + "/labels_transferred.parquet"); cts = pd.Series(tl.cell_type.to_numpy(), index=tl.label.to_numpy())
            gidx = pd.Series(np.arange(len(genes)), index=genes); m2 = mk[mk.gene.isin(gidx.index)]
            Mmat = np.zeros((len(genes), len(types)))
            for j, ty in enumerate(types): Mmat[gidx.reindex(m2.gene[m2.cell_type == ty]).dropna().astype(int).to_numpy(), j] = 1
            ids = np.unique(exp[exp > 0]); pos = pd.Series(np.arange(len(ids)), index=ids); sel = exp > 0
            I = sp.csr_matrix((np.ones(sel.sum()), (pos.reindex(exp[sel]).to_numpy(), np.flatnonzero(sel))), shape=(len(ids), len(bins)))
            C = I @ X; u = np.asarray(C.sum(axis=1)).ravel(); MU = np.asarray(C @ Mmat); nbx = np.asarray(I.sum(axis=1)).ravel()
            seln = nuc > 0; In = sp.csr_matrix((np.ones(seln.sum()), (pos.reindex(nuc[seln]).fillna(-1).astype(int).clip(0).to_numpy(), np.flatnonzero(seln))), shape=(len(ids), len(bins)))
            un = In @ umi; nbn = np.asarray(In.sum(axis=1)).ravel()
            ct = cts.reindex(ids).to_numpy()
            for j, ty in enumerate(types):
                w = (ct == ty) & (nbn > 0)
                if w.sum() < 5: continue
                tot = MU[w].sum(axis=1); ok = tot >= 5; fo = 1 - MU[w, j][ok] / tot[ok]
                rows.append(dict(arm=a, A=t, k=k, type=ty, n=int(w.sum()), umi_per_nuc_bin=float(un[w].sum() / nbn[w].sum()),
                                 umi_per_exp_bin=float(u[w].sum() / nbx[w].sum()), umi_cell=float(u[w].mean()), other_marker=float(fo.mean()) if ok.any() else np.nan))
            m = pd.read_csv(d + "/rctd_blocks.csv"); ok = m.spot_class.notna() & (m.spot_class != "reject") & (m.nuc_bins >= 4)
            m = m[ok]; nt = cts.reindex(m.nuc_label).to_numpy()
            r8 = (bins.y_um.to_numpy() // 8).astype(int) if "r8" not in bins else bins.r8.to_numpy()
            for ty in ["Lymphoid", "Fibroblast lineage", "Smooth muscle"]:
                mm = m[nt == ty]
                if len(mm) < 5: continue
                own_share = []
                bkey = pd.Series(np.arange(len(bins)))
                brow.append(dict(arm=a, A=t, k=k, type=ty, n_blocks=len(mm), first_fibro=float((mm["first"] == "Fibroblast lineage").mean()), umi_block=float(mm.umi.mean())))
P = pd.DataFrame(rows); P.to_csv(out + "/per_type_area.csv", index=False); B = pd.DataFrame(brow); B.to_csv(out + "/blocks_type_area.csv", index=False)
for A in ["stroma", "tumour"]:
    q = P[P.A == A].groupby(["type", "arm"])[["n", "umi_per_nuc_bin", "umi_per_exp_bin", "umi_cell", "other_marker"]].mean().round(3)
    print("\n" + A); print(q.loc[[x for x in ["Lymphoid", "Fibroblast lineage", "Smooth muscle", "Blood vessels", "Airway epithelium", "Myeloid"] if x in q.index.get_level_values(0)]].to_string())
    print(B[B.A == A].groupby(["type", "arm"])[["n_blocks", "first_fibro", "umi_block"]].mean().round(3).to_string())
