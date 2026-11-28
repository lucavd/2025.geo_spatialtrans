"""tools/sonda/C1_diag_nuc.py - costruzione 1, descrittivo: densita' degli UMI per distanza dal nucleo (StarDist o simulato) nelle aree
di V (H2, taratura), T (H1) e nei bracci simulati B e Yalt. Per area: quota di quadratini in_reg nel nucleo e nel nucleo allargato, quota
di UMI (M-1), densita' relativa per anello di distanza dal quadratino di nucleo piu' vicino. Non tocca la catena ne' il metro.
Uso: .venv/bin/python -B tools/sonda/C1_diag_nuc.py <out_csv>"""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
R = "/mnt/micron/geo_spatialtrans"
SRC = {"V": R + "/S3_sonda/runs/V/H2_{t}_{k}", "T": R + "/S3b_sonda/runs/T/H1_{t}_{k}",
       "B": R + "/S3_sonda/runs/B/H2_{t}_{k}_k0", "Yalt": R + "/S6_sonda/runs/Yalt/H2_{t}_{k}_k0"}
EDGES = [-0.1, 0.1, 2.9, 4.5, 6.5, 10.0, 1e9]; RING = ["nuc", "d2", "d4", "d6", "d10", "far"]
rows = []
for src, pat in SRC.items():
    for t in ("tumour", "stroma"):
        for k in range(1, 6):
            d = pat.format(t=t, k=k); b = pd.read_parquet(f"{d}/bins.parquet"); T = pd.read_parquet(f"{d}/X.parquet")
            umi = np.bincount(T.bin.to_numpy(), weights=T.n.to_numpy().astype(float), minlength=len(b))
            reg = b.in_reg.to_numpy().astype(bool); lab = b.label.to_numpy().astype(np.int64); exp = np.load(f"{d}/exp_labels_expanded.npy")
            xy = np.c_[b.x_um.to_numpy(), b.y_um.to_numpy()]; nuc = lab > 0
            dist, _ = cKDTree(xy[nuc]).query(xy[reg]); ring = np.digitize(dist, EDGES[1:-1], right=True)
            u = umi[reg]; mean = u.mean(); r = {"src": src, "tissue": t, "k": k, "n_reg": int(reg.sum()),
                 "frac_bins_nuc": float(nuc[reg].mean()), "frac_bins_exp": float((exp[reg] > 0).mean()),
                 "M1": float(u[exp[reg] > 0].sum() / u.sum()), "umi_share_nuc": float(u[nuc[reg]].sum() / u.sum()),
                 "c_nuc": float(u[nuc[reg]].mean() / u[~nuc[reg]].mean()), "rho": float(mean)}
            for j, nm in enumerate(RING):
                m = ring == j; r[f"frac_{nm}"] = float(m.mean()); r[f"rel_{nm}"] = float(u[m].mean() / mean) if m.any() else np.nan
            rows.append(r); print(src, t, k, round(r["M1"], 3), round(r["c_nuc"], 3), flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1], index=False)
