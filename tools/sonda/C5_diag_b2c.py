"""tools/sonda/C5_diag_b2c.py - costruzione 5 (docs/costruzione/REGOLA_C5.md), descrittivo di sola lettura dopo la parte 1 (nessuna regola di esito):
a parita' di rapporto dei conteggi raccolti r = panel_b2c / panel_E-naive per cellula, quale dei due metodi ha il coseno piu' alto con la verita'?
X1 (verita' Xenium, cellule tenute di S8) contro Ysub e B con la verita' Te. Classi di r: < 0,8; 0,8-1; 1-1,25; >= 1,25.
Per classe: quota di cellule, media di cos_b2c - cos_E-naive (e - E-gene), cellule pesate in parti uguali per area. Uso: .venv/bin/python -B tools/sonda/C5_diag_b2c.py"""
import glob, os, numpy as np, pandas as pd
M = "/mnt/micron/geo_spatialtrans"; RES = os.path.expanduser("~/2025.geo_spatialtrans/results/costruzione/C5")
BR = [0, 0.8, 1.0, 1.25, np.inf]; LAB = ["<0.8", "0.8-1", "1-1.25", ">=1.25"]
def rows(arm, files, cb, cn, cg):
    out = []
    for f in files:
        c = pd.read_parquet(f); t = "tumour" if "tumour" in f else "stroma"
        r = c["panel_b2c"] / c["panel_E-naive"]; k = pd.cut(r, BR, labels=LAB, right=False)
        d = pd.DataFrame({"cls": k, "d_naive": c[cb] - c[cn], "d_gene": c[cb] - c[cg]})
        g = d.groupby("cls", observed=False).agg(n=("d_naive", "size"), d_naive=("d_naive", "mean"), d_gene=("d_gene", "mean")).reset_index()
        g["share"] = g.n / g.n.sum(); g["arm"] = arm; g["tissue"] = t; g["unit"] = os.path.basename(os.path.dirname(f)); g["ratio_median"] = float(r.median()); out.append(g)
    return pd.concat(out)
T = [rows("X1", sorted(glob.glob(f"{M}/S8_sonda/X1/X1_*/cells.parquet")), "cos_b2c", "cos_E-naive", "cos_E-gene"),
     rows("Ysub_Te", sorted(glob.glob(f"{M}/C5_costr/A5/Ysub/*/cells.parquet")), "cos_Te_b2c", "cos_Te_E-naive", "cos_Te_E-gene"),
     rows("B_Te", sorted(glob.glob(f"{M}/C5_costr/A5/B/*/cells.parquet")), "cos_Te_b2c", "cos_Te_E-naive", "cos_Te_E-gene")]
T = pd.concat(T); T.to_csv(f"{RES}/diag_b2c_by_ratio_units.csv", index=False)
S = T.groupby(["arm", "tissue", "cls"], observed=False).agg(share=("share", "mean"), d_naive=("d_naive", "mean"), d_gene=("d_gene", "mean"),
      units_b2c_wins_naive=("d_naive", lambda s: int((s > 0).sum())), n_units=("d_naive", lambda s: int(s.notna().sum()))).reset_index()
S.to_csv(f"{RES}/diag_b2c_by_ratio.csv", index=False)
R = T.groupby(["arm", "tissue"]).ratio_median.agg(["mean", "min", "max"]).reset_index(); R.to_csv(f"{RES}/diag_b2c_ratio_median.csv", index=False)
pd.set_option("display.width", 200); print(S.round(4).to_string(index=False)); print(R.round(3).to_string(index=False))
