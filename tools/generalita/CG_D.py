"""tools/generalita/CG_D.py - prova sul colon, metro ed esiti (docs/generalita/REGOLA_CG.md, «Metro e soglie», «Esiti», «Controprove») con le
funzioni congelate invariate: S3c_D.load / D_of / intervals / compare / boot_idx (stimatore appaiato, B = 2000, seme 20261123), S6_D.add (bracci in
piu'), S9_A.F (f = 1,584), C3_sim_sub.measured (cellule misurate). Intervallo sempre (ii) = SC.intervals(...)[1]; differenza appaiata = SC.compare
(semi-ampiezza w = f x meta' dell'intervallo percentile al 95 % della differenza bootstrap; uguale se |d| + w <= 1, diversa se |d| - w > 1).
Stessi indici bootstrap per tutti i bracci (come tools/conferma/CF_D.py).
T = P1 e P5, media per indice k (10 righe, S3c_D.load); T1 = solo P1, T5 = solo P5 (sensibilita', CP-PAT).
Regole: 1 (A1 sul colon) estremo superiore di (ii) di D(Ysub) <= soglia_c regge, inferiore > soglia_c non regge, altrimenti incerta;
2 batte il banale se d + w < 0 per D(Ysub) - D(B); 3 il profilo del polmone si trasferisce se |d| <= w per D(Ylung) - D(Ysub).
Esito: A (2 si', 1 regge), B (2 si', 1 incerta o non regge), C (2 no). Nota se pavimento_c - tetto_c <= 1 h.
Uso: .venv/bin/python -B tools/generalita/CG_D.py   (tabelle in <CG_RES>: area_values_L.csv, h_L.csv; aree V in <CG_ROOT>/runs/V)"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CG_common as CG
os.chdir(CG.REPO)
import numpy as np, pandas as pd
import S3c_D as SC, S6_D as S6, S9_A as S9
EXTRA = ("Ysub", "Ylung", "T1", "T5")
PAIRS = (("Ysub", "B"), ("Ylung", "Ysub"), ("P", "T"), ("B0", "B1"), ("T1", "T5"), ("B", "T"), ("Ysub", "T"))

def esito_int(lo, hi, thr): return "regge" if hi <= thr else ("non regge" if lo > thr else "incerta")

def load(table, h):
    U = pd.read_csv(table)
    base = U[U.arm.isin(["V", "T", "P", "B"])]; tmp = CG.out(f"{CG.RES}/area_values_L_VTPB.csv"); base.to_csv(tmp, index=False)
    data, drop, Vs = SC.load(tmp, h)
    X = U[U.arm.isin(["Ysub", "Ylung"])].copy()
    T = U[U.arm == "T"].copy(); T["arm"] = np.where(T.unit.str.startswith("P1_"), "T1", np.where(T.unit.str.startswith("P5_"), "T5", "?"))
    assert (T.arm != "?").all() and (T.arm == "T1").sum() == 10 and (T.arm == "T5").sum() == 10
    pres = S6.add(data, pd.concat([X, T]), EXTRA); assert pres == list(EXTRA), pres
    return data, drop, Vs

def compute(table, h):
    data, drop, Vs = load(table, h); F = S9.F; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB); arms = list(SC.ARMS) + list(EXTRA); by = {}
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        by[g] = {"D": Dobs, "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in arms}, "ci_ii": {k: SC.intervals(Dobs[k], Dbs[k], F)[1] for k in arms},
                 "comp_ii": {f"{a}-{b}": SC.compare(Dobs, Dbs, a, b, F) for a, b in PAIRS}}
    ts = by["tumour+stroma"]; D = ts["D"]; ci = ts["ci_ii"]; cp = ts["comp_ii"]
    pav, tet = D["B"], D["T"]; soglia = tet + 1.0; lo, hi = ci["Ysub"]
    r1 = esito_int(lo, hi, soglia)
    c2 = cp["Ysub-B"]; r2 = bool(c2["delta_ab"] + c2["w"] < 0)
    c3 = cp["Ylung-Ysub"]; r3 = bool(abs(c3["delta_ab"]) <= c3["w"])
    esito = ("A" if r1 == "regge" else "B") if r2 else "C"
    voices = {}
    for A in SC.TIS:
        voices[A] = {a: dict(zip(data[A]["meas"], SC.ssqrt(SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])).tolist())) for a in ("B", "T", "Ysub", "Ylung", "P")}
    sens = {}
    for Tx in ("T1", "T5"):
        s = D[Tx] + 1.0; sens[Tx] = {"tetto": D[Tx], "soglia": s, "esito_regola1": esito_int(lo, hi, s), "floor_minus_ceiling": pav - D[Tx]}
    sens["delta_0.5"] = {"soglia": tet + 0.5, "esito_regola1": esito_int(lo, hi, tet + 0.5)}
    c4 = cp["P-T"]; cpat = cp["T1-T5"]
    out = {"rule": "docs/generalita/REGOLA_CG.md", "f": S9.F, "B_boot": SC.NB, "seed": SC.SEED, "interval": "ii", "M4_dropped": drop, "V_M4_mean": Vs, "by": by,
           "pavimento_c": pav, "tetto_c": tet, "soglia_c": soglia, "pavimento_ci_ii": ci["B"], "tetto_ci_ii": ci["T"],
           "regola1": {"D_Ysub": D["Ysub"], "se": ts["D_se"]["Ysub"], "ci_ii": [lo, hi], "soglia_c": soglia, "esito": r1},
           "regola2": {"comparison": c2, "batte_il_banale": r2}, "regola3": {"comparison": c3, "profilo_polmone_si_trasferisce": r3},
           "esito": esito, "floor_minus_ceiling": pav - tet, "floor_ceiling_le_1h": bool(pav - tet <= 1.0),
           "C4": {"comparison": c4, "pass": bool(c4["outcome"] == "different" and c4["better"] == "T")},
           "CP_PAT": {"comparison": cpat, "pass": bool(cpat["outcome"] != "different")}, "sensibilita": sens, "voices": voices}
    return out

def cp_ref():
    """CP-REF: quota di cellule misurate (C3_sim_sub.measured) tipizzate Tumor o Intestinal Epithelial fra le tipizzate, per area di V."""
    import C3_sim_sub as C3S
    rows = []
    for i, (t, k) in enumerate(CG.UNITS):
        d = CG.run_dir("V", i); b = pd.read_parquet(f"{d}/bins.parquet"); cs = C3S.measured(b)
        tl = pd.read_parquet(f"{d}/labels_transferred.parquet").set_index("label").cell_type.reindex(cs); ty = tl[tl.notna()]
        rows.append(dict(unit=CG.label("V", i), tissue=t, n_measured=int(len(cs)), n_typed=int(len(ty)),
                         share_epi=float(ty.isin(["Tumor", "Intestinal Epithelial"]).mean()) if len(ty) else float("nan")))
    R = pd.DataFrame(rows); R.to_csv(CG.out(f"{CG.RES}/CP-REF.csv"), index=False)
    mt, ms = float(R[R.tissue == "tumour"].share_epi.median()), float(R[R.tissue == "stroma"].share_epi.median())
    return {"median_tumour": mt, "median_stroma": ms, "pass": bool(mt > ms), "per_area": rows}

if __name__ == "__main__":
    CG.check_layout(); R = CG.RES
    res = compute(f"{R}/area_values_L.csv", f"{R}/h_L.csv"); res["CP_REF"] = cp_ref()
    CG.dump(res, f"{R}/D_generalita.json")
    print(json.dumps({k: res[k] for k in ("pavimento_c", "tetto_c", "soglia_c", "esito", "floor_ceiling_le_1h")} |
                     {"r1": res["regola1"]["esito"], "r2": res["regola2"]["batte_il_banale"], "r3": res["regola3"]["profilo_polmone_si_trasferisce"],
                      "C4": res["C4"]["pass"], "CP_PAT": res["CP_PAT"]["pass"], "CP_REF": res["CP_REF"]["pass"]}, default=float))
