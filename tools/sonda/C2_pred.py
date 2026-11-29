"""tools/sonda/C2_pred.py - costruzione 2 (docs/costruzione/REGOLA_C2.md): previsione a tabella vuota di D per i bracci Ymix, Ycp, Gm,
dalla diagnostica tools/sonda/C2_diag_het.py (results/costruzione/C2/diag_het.csv), senza alcuna misura della catena sui bracci nuovi.
Area per area si parte da Ynuc di C1; M-1, M-2 invariate (stessi quadratini, UMI e nuclei allargati); M-3 = valore esatto della diagnostica;
M-5, M-6 = Ynuc + pendenza x (approssimata del braccio - approssimata di Ynuc), pendenza per tessuto dalla retta catena ~ approssimata sui
bracci V, Ynuc, AE (15 aree per tessuto; variante: rapporto degli scarti Ynuc - V); M-4 = Ynuc (non prevista). D con S3c_D invariato.
Uscite: results/costruzione/C2/prediction.json, prediction_units.csv. Uso: .venv/bin/python -B tools/sonda/C2_pred.py"""
import os, sys, json, numpy as np, pandas as pd
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools"); sys.path.insert(0, "tools/sonda")
import S3c_D as SC, S6_D as S6
RES = "results/costruzione/C2"; D4 = pd.read_csv(f"{RES}/diag_het.csv"); Y = pd.read_csv("results/costruzione/C1/area_values.csv"); Y = Y[Y.arm == "Ynuc"].copy()
Y["k"] = Y.unit.str.extract(r"_(\d+)$")[0].astype(int); out = {"fits": {}, "D": {}}; rows = []
fit, ratio = {}, {}
for A in SC.TIS:
    x = D4[(D4.tissue == A) & D4.arm.isin(["V", "Ynuc", "AE"])]
    for m in ("M5", "M6"):
        b = np.polyfit(x[f"{m}_proxy"], x[f"{m}_rctd"], 1); fit[(A, m)] = float(b[0])
        gy = D4[(D4.tissue == A) & (D4.arm == "Ynuc")][[f"{m}_proxy", f"{m}_rctd"]].mean(); gv = D4[(D4.tissue == A) & (D4.arm == "V")][[f"{m}_proxy", f"{m}_rctd"]].mean()
        ratio[(A, m)] = float((gy[f"{m}_rctd"] - gv[f"{m}_rctd"]) / (gy[f"{m}_proxy"] - gv[f"{m}_proxy"]))
        out["fits"][f"{A} {m}"] = {"slope_fit": fit[(A, m)], "r": float(np.corrcoef(x[f"{m}_proxy"], x[f"{m}_rctd"])[0, 1]), "slope_ratio": ratio[(A, m)]}
tabs = []
for arm in ("Ymix", "Ycp", "Gm"):
    for nm, sl in (("fit", fit), ("ratio", ratio)):
        T = Y.copy(); T["arm"] = f"{arm}_{nm}"
        for j, r in T.iterrows():
            a = D4[(D4.tissue == r.A) & (D4.k == r.k) & (D4.arm == arm)].iloc[0]; yy = D4[(D4.tissue == r.A) & (D4.k == r.k) & (D4.arm == "Ynuc")].iloc[0]
            T.loc[j, "M3"] = a.M3_exact
            for m in ("M5", "M6"): T.loc[j, m] = r[m] + sl[(r.A, m)] * (a[f"{m}_proxy"] - yy[f"{m}_proxy"])
        tabs.append(T)
P = pd.concat(tabs, ignore_index=True); P.to_csv(f"{RES}/prediction_units.csv", index=False)
data, drop, Vs = SC.load(S6.T3, S6.H3); names = sorted(P.arm.unique()); pc = S6.add(data, P, names); S6.add(data, Y, ("Ynuc",))
Dp = SC.D_of(data, pc + ["Ynuc"], SC.TIS); out["D"] = {k: float(v) for k, v in Dp.items()}
for A in SC.TIS:
    for a in pc:
        q = SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])
        for j, m in enumerate(data[A]["meas"]): rows.append(dict(A=A, arm=a, measure=m, q=float(q[j])))
out["q"] = rows; json.dump(out, open(f"{RES}/prediction.json", "w"), indent=1); print(json.dumps(out["D"], indent=1)); print(json.dumps(out["fits"]))
