"""tools/generalita/CG_post.py - conferma 6: verifiche dopo la corsa unica del colon (docs/generalita/G-GEN.md, «Dichiarazioni»). Codice proprio, nessuna
funzione congelata importata; non cambia alcun esito di REGOLA_CG.
1. G-ID con il tetto mediato per indice k (come lo stimatore appaiato): media su 120 permutazioni di q appaiato contro q non appaiato con sd combinata
   di V e T mediato; il G-ID congelato di S3c_D.py usa il primo insieme di T (solo P1) e fallisce per costruzione quando T ha due pazienti.
2. Robustezza al seme del bootstrap (descrittiva): 200 semi (1001-1200), B = 2000, bootstrap per coppie dentro il tessuto, f = 1,584;
   regola 2 (d + w < 0 per Ysub - B) e C-4 (P - T, margine 1 h).
3. G-REV: confronto dei valori del sotto-agente senza storia (results/generalita/G-REV_values.csv, script tools/generalita/CG_grev_D.py) con
   results/generalita/D_generalita.json; cancello: scarto <= 1e-9.
Uscita: results/generalita/CG_post.json.  Uso: .venv/bin/python -B tools/generalita/CG_post.py"""
import os, json, itertools, numpy as np, pandas as pd
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); R = "results/generalita"
U = pd.read_csv(f"{R}/area_values_L.csv"); H = pd.read_csv(f"{R}/h_L.csv"); DG = json.load(open(f"{R}/D_generalita.json"))
U["area"] = U.unit.str.extract(r"_(tumour|stroma)_(\d+)$")[1].astype(int)
MEAS = ["M1", "M2", "M3", "M4", "M5", "M6"]; F = 1.584; X = {}; h = {}; keepm = {}
for A in ("tumour", "stroma"):
    u = U[U.A == A]; keepm[A] = [m for m in MEAS if not (m == "M4" and u[u.arm == "V"].M4.mean() >= 0.99)]
    h[A] = np.array([float(H[(H.A == A) & (H.measure == "M-" + m[1])].h.iloc[0]) for m in keepm[A]])
    X[A] = {a: u[u.arm == a].groupby("area")[keepm[A]].mean().to_numpy(float) for a in ("V", "T", "B", "P", "Ysub", "Ylung")}
out = {"script": "tools/generalita/CG_post.py"}
# 1. G-ID con T mediato
rows = []; worst = 0.0
for A in X:
    V = X[A]["V"]; T = X[A]["T"]
    for j, m in enumerate(keepm[A]):
        qbar = np.mean([((T[list(p), j] - V[:, j]).mean() ** 2 - (T[list(p), j] - V[:, j]).var(ddof=1) / 5) / h[A][j] ** 2 for p in itertools.permutations(range(5))])
        v, t = V[:, j], T[:, j]; sp2 = (((v - v.mean()) ** 2).sum() + ((t - t.mean()) ** 2).sum()) / (len(v) + len(t) - 2)
        qi = ((t.mean() - v.mean()) ** 2 - sp2 / len(t) - sp2 / len(v)) / h[A][j] ** 2
        rel = abs(qbar - qi) / max(abs(qi), 1e-12); worst = max(worst, rel); rows.append({"A": A, "measure": m, "q_perm_mean": qbar, "q_indep_Tmean": qi, "rel_dev": rel})
out["GID_Tmean"] = {"cells": rows, "max_rel_dev": worst, "pass": bool(worst <= 1e-9)}
# 2. robustezza al seme
def D(arm, idx=None):
    qs = []
    for A in X:
        xa, xv = X[A][arm], X[A]["V"]
        if idx is not None: xa, xv = xa[idx[A]], xv[idx[A]]
        d = xa - xv; qs.append((d.mean(-2) ** 2 - d.var(-2, ddof=1) / d.shape[-2]) / h[A] ** 2)
    q = np.concatenate(qs, axis=-1).mean(-1); return np.sign(q) * np.sqrt(np.abs(q))
pt = {a: float(D(a)) for a in ("T", "B", "P", "Ysub", "Ylung")}; w2, w4 = [], []
for s in range(1001, 1201):
    rng = np.random.default_rng(s); idx = {A: rng.integers(0, 5, size=(2000, 5)) for A in X}; Db = {a: D(a, idx) for a in ("T", "B", "P", "Ysub")}
    for (a, b), L in (((("Ysub", "B")), w2), (("P", "T"), w4)):
        lo, hi = np.percentile(Db[a] - Db[b], [2.5, 97.5]); L.append(F * (hi - lo) / 2)
w2, w4 = np.array(w2), np.array(w4); d2, d4 = pt["Ysub"] - pt["B"], pt["P"] - pt["T"]
c4 = np.where(abs(d4) - w4 > 1, "different", np.where(abs(d4) + w4 <= 1, "equal", "undetermined"))
out["seed_robustness"] = {"point_D": pt, "n_seeds": 200, "B": 2000, "rule2": {"d": d2, "w_min": float(w2.min()), "w_max": float(w2.max()), "n_beats_trivial": int((d2 + w2 < 0).sum())},
                          "C4": {"d": d4, "w_min": float(w4.min()), "w_max": float(w4.max()), "outcomes": {k: int(v) for k, v in zip(*np.unique(c4, return_counts=True))}}}
# 3. G-REV
G = pd.read_csv(f"{R}/G-REV_values.csv"); cmp = []
for _, r in G.iterrows(): cmp.append({"group": r.group, "arm": r.arm, "grev": float(r.D), "metro": DG["by"][r.group]["D"][r.arm]})
ts = DG["by"]["tumour+stroma"]
for k, a, b in (("delta_Ysub_B", "Ysub", "B"), ("delta_Ylung_Ysub", "Ylung", "Ysub")):
    cmp.append({"group": "tumour+stroma", "arm": k, "grev": float(G[(G.group == "tumour+stroma") & (G.arm == a)].D.iloc[0] - G[(G.group == "tumour+stroma") & (G.arm == b)].D.iloc[0]), "metro": ts["comp_ii"][f"{a}-{b}"]["delta_ab"]})
for c_ in cmp: c_["absdiff"] = abs(c_["grev"] - c_["metro"])
mx = max(c_["absdiff"] for c_ in cmp); out["G_REV"] = {"n_values": len(cmp), "max_abs_diff": mx, "pass": bool(mx <= 1e-9), "values": cmp}
json.dump(out, open(f"{R}/CG_post.json", "w"), indent=1)
print("GID_Tmean", out["GID_Tmean"]["pass"], f"{worst:.2e}", "| rule2", out["seed_robustness"]["rule2"]["n_beats_trivial"], "/200 w", round(w2.min(), 3), round(w2.max(), 3),
      "| C4", out["seed_robustness"]["C4"]["outcomes"], "| G-REV", out["G_REV"]["pass"], len(cmp), mx)
