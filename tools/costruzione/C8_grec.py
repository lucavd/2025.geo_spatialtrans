"""tools/costruzione/C8_grec.py - costruzione 8, cancello G-REC (docs/costruzione/REGOLA_C8.md, «Cancelli»): stima puntuale dello sfasamento
(tools/costruzione/C8_shiftest.py, analyse con nboot = 0: la mediana per tessuto non usa il bootstrap) sulle uscite dei bracci prima delle
catene. Atteso per area: Yreg, Yreg_half = sfasamento imposto (-2 dr, -2 dc); Vreg = s_V,i (revisione di C7) + sfasamento imposto.
Passa se per ogni (tessuto, braccio) |mediana(stima) - mediana(atteso)| <= 1 um su righe e colonne.
Uso: .venv/bin/python -B tools/costruzione/C8_grec.py <arms> <out_csv> <out_json> [W]"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import C8_common as C8, C7_common as C7, C8_shiftest as SE
import numpy as np, pandas as pd
from multiprocessing import Pool
def one(r):
    L, U, _ = SE.load(r["dst"]); e = SE.analyse(L, U, nboot=0)[0]; return dict(r, est_row=e["s_row"], est_col=e["s_col"])
if __name__ == "__main__":
    arms = sys.argv[1].split(","); W = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    P = pd.read_csv(f"{C8.RES}/params.csv"); P = P[P.arm.isin(arms)]; G = {t: C8.grev_table(t) for t in ("lung", "colon")}
    rows = []
    for _, r in P.iterrows():
        sv = G[r.tissue].loc[r.area] if r.arm == "Vreg" else None
        rows.append(dict(tissue=r.tissue, arm=r.arm, area=r.area, dst=r.dst, dr=int(r.dr), dc=int(r.dc),
                         exp_row=(float(sv.s_row) if sv is not None else 0.0) + r.imposed_row_um, exp_col=(float(sv.s_col) if sv is not None else 0.0) + r.imposed_col_um))
    with Pool(W) as p: out = p.map(one, rows)
    D = pd.DataFrame(out); D.to_csv(C7.out(sys.argv[2]), index=False); res = {}
    for (t, a), g in D.groupby(["tissue", "arm"]):
        dr_, dc_ = float(g.est_row.median() - g.exp_row.median()), float(g.est_col.median() - g.exp_col.median())
        res[f"{t}/{a}"] = dict(n=len(g), est_row=float(g.est_row.median()), exp_row=float(g.exp_row.median()), est_col=float(g.est_col.median()),
                               exp_col=float(g.exp_col.median()), dev_row=dr_, dev_col=dc_, pass_=bool(abs(dr_) <= 1 and abs(dc_) <= 1))
    res["pass"] = all(v["pass_"] for v in res.values()); C7.dump(res, sys.argv[3]); print("G-REC", res["pass"], json.dumps(res, default=float)); sys.exit(0 if res["pass"] else 1)
