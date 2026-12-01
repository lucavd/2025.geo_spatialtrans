"""tools/conferma/CF_D.py - conferma, metro (REGOLA_CF «Metro e soglie», «Esiti per affermazione» 1-3) con funzioni congelate invariate:
S3c_D.load / D_of / intervals / compare / boot_idx (stimatore appaiato, B = 2000, seme 20261123), S6_D.add (aggiunge Ysub'), C1_D.a2 (A2),
S9_A.F (f = 1,584) e S9_A.esito_basso. Intervallo sempre (ii) (scelta 5: SC.intervals(...)[1], se = f x sd bootstrap), mai la scelta
automatica di S3c_D. Stessi indici bootstrap di S3c_D.py main (:171) e di C5_full_D.py (:26, :72).
Per catena X in {L (HLCA), U (LuCA), C (CellTypist)}: D, se, intervallo (ii) di T', B', P', B0', B1', Ysub'; confronti (regola di S3c:
uguale se |d| + w <= 1, diverso se |d| - w > 1, w con f); L: pavimento' = D(B'), tetto' = D(T'), soglia' = tetto' + 1, A1, uscita C, A2,
C-4, C-5, sensibilita' (a) h e soglia di sviluppo (1,336) e (b) delta = 0,5; U e C: e_X, se, esito, CP-chain, C-4, C-5.
Uso: .venv/bin/python -B tools/conferma/CF_D.py [--out <CF_RES>/D_conferma.json]  (tabelle e h in <CF_RES>, scritte da CF_run.sh)"""
import os, sys, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
os.chdir(CF.REPO)
import numpy as np, pandas as pd
import S3c_D as SC, S6_D as S6, C1_D as C1D, S9_A as S9
SOGLIA_DEV = C1D.SOGLIA; H_DEV = f"{CF.REPO}/results/sonda/S3b/h.csv"
PAIRS = (("B", "T"), ("P", "T"), ("B0", "B1"), ("P", "B"), ("Ysub", "T"), ("Ysub", "B"))

def load(table, h, ysub_table=None):
    data, drop, Vs = SC.load(table, h)
    Y = pd.read_csv(ysub_table or table); pres = S6.add(data, Y[Y.arm == "Ysub"], ("Ysub",)); assert pres == ["Ysub"], pres
    return data, drop, Vs

def chain(data):
    F = S9.F; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB); arms = list(SC.ARMS) + ["Ysub"]; res = {}
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        r = {"D": Dobs, "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in arms}, "ci_ii": {k: SC.intervals(Dobs[k], Dbs[k], F)[1] for k in arms},
             "comp_ii": {f"{a}-{b}": SC.compare(Dobs, Dbs, a, b, F) for a, b in PAIRS}}
        e = Dobs["Ysub"] - (Dobs["T"] + 1.0); se = float(F * np.std(Dbs["Ysub"] - Dbs["T"], ddof=1))
        eB = Dobs["B"] - (Dobs["T"] + 1.0); seB = float(F * np.std(Dbs["B"] - Dbs["T"], ddof=1))
        r.update(tetto=Dobs["T"], pavimento=Dobs["B"], soglia=Dobs["T"] + 1.0, e_Ysub=e, e_Ysub_se=se, e_B=eB, e_B_se=seB)
        res[g] = r
    return res, idx

def esito_int(lo, hi, thr):
    return "regge" if hi <= thr else ("non regge" if lo > thr else "incerta")

def compute(tabL, hL, tabU, hU, tabC, hC, ysubL=None, ysubU=None, ysubC=None, h_dev=H_DEV):
    out = {"rule": "docs/conferma/REGOLA_CF.md", "f": S9.F, "B_boot": SC.NB, "seed": SC.SEED, "interval": "ii", "tables": dict(L=tabL, U=tabU, C=tabC, hL=hL, hU=hU, hC=hC)}
    # catena principale (HLCA)
    data, drop, Vs = load(tabL, hL, ysubL); r, idx = chain(data); ts = r["tumour+stroma"]
    v, se = ts["D"]["Ysub"], ts["D_se"]["Ysub"]; lo, hi = ts["ci_ii"]["Ysub"]; thr = ts["soglia"]; pav = ts["pavimento"]
    A1 = {"valore": v, "se": se, "ci_ii": [lo, hi], "soglia": thr, "esito": esito_int(lo, hi, thr),
          "esito_strumento": "regge" if v + 2 * se <= thr else ("non regge" if v - 2 * se > thr else "incerta")}
    A1["differenza_strumento"] = bool(A1["esito"] != A1["esito_strumento"])
    o2, P2 = C1D.a2(data, "Ysub", {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS})   # come C5_full_D.py:56
    o2["esito"] = S9.esito_basso(o2["A2"], o2["A2_se"], 0.0)
    c4 = ts["comp_ii"]["P-T"]; c5 = ts["comp_ii"]["B0-B1"]
    out["L"] = {"by": r, "M4_dropped": drop, "V_M4_mean": Vs, "A1": A1, "A2": o2, "A2_voices": P2.to_dict("records"),
                "pavimento": pav, "tetto": ts["tetto"], "soglia": thr, "pavimento_ci_ii": ts["ci_ii"]["B"], "tetto_ci_ii": ts["ci_ii"]["T"],
                "uscita_C": bool(lo > pav - 1.0), "floor_minus_ceiling": pav - ts["tetto"], "floor_ceiling_le_1h": bool(pav - ts["tetto"] <= 1.0),
                "C4": {"comparison": c4, "pass": bool(c4["outcome"] == "different" and c4["better"] == "T")},
                "C5": {"comparison": c5, "pass": bool(c5["outcome"] in ("equal", "undetermined"))},
                "sens_delta_0.5": {"soglia": ts["tetto"] + 0.5, "esito": esito_int(lo, hi, ts["tetto"] + 0.5)}}
    dD, _, _ = load(tabL, h_dev, ysubL); rD, _ = chain(dD); tD = rD["tumour+stroma"]; loD, hiD = tD["ci_ii"]["Ysub"]
    out["L"]["sens_h_dev"] = {"h": h_dev, "soglia_dev": SOGLIA_DEV, "D_Ysub": tD["D"]["Ysub"], "ci_ii": [loD, hiD], "esito": esito_int(loD, hiD, SOGLIA_DEV)}
    # A4: catene U e C
    a4 = {}
    for X, tab, h, ys in (("U", tabU, hU, ysubU), ("C", tabC, hC, ysubC)):
        dX, dropX, VsX = load(tab, h, ys); rX, _ = chain(dX); t = rX["tumour+stroma"]; c = t["comp_ii"]
        cp = bool(c["B-T"]["outcome"] == "different"); es = S9.esito_basso(t["e_Ysub"], t["e_Ysub_se"], 0.0)
        a4[X] = {"by": rX, "M4_dropped": dropX, "e": t["e_Ysub"], "e_se": t["e_Ysub_se"], "esito": es if cp else "non misurabile", "esito_regola": es,
                 "D_Ysub": t["D"]["Ysub"], "D_Ysub_se": t["D_se"]["Ysub"], "tetto": t["tetto"], "pavimento": t["pavimento"], "soglia": t["soglia"],
                 "e_B": t["e_B"], "e_B_se": t["e_B_se"], "CP_chain_pass": cp, "C4_pass": bool(c["P-T"]["outcome"] == "different" and c["P-T"]["better"] == "T"),
                 "C5_pass": bool(c["B0-B1"]["outcome"] != "different")}
    es = [a4[X]["esito"] for X in ("U", "C")]
    a4["esito"] = "regge" if all(e == "regge" for e in es) else ("non misurabile" if "non misurabile" in es else ("non regge" if "non regge" in es else "incerta"))
    out["A4"] = a4
    return out

if __name__ == "__main__":
    CF.check_layout(); R = CF.RES
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default=f"{R}/D_conferma.json"); o = ap.parse_args()
    res = compute(f"{R}/area_values_L.csv", f"{R}/h_L.csv", f"{R}/area_values_U.csv", f"{R}/h_U.csv", f"{R}/area_values_C.csv", f"{R}/h_C.csv")
    pd.DataFrame(res["L"].pop("A2_voices")).to_csv(CF.out(f"{R}/A2_voices.csv"), index=False); CF.dump(res, o.out)
    L = res["L"]; print(json.dumps({"pavimento": L["pavimento"], "tetto": L["tetto"], "soglia": L["soglia"], "A1": L["A1"], "A2": {k: L["A2"][k] for k in ("A2", "A2_se", "esito")},
                      "C4": L["C4"]["pass"], "C5": L["C5"]["pass"], "uscita_C": L["uscita_C"],
                      "A4": {X: {k: res["A4"][X][k] for k in ("e", "e_se", "esito", "CP_chain_pass")} for X in ("U", "C")} | {"esito": res["A4"]["esito"]}}, default=float))
