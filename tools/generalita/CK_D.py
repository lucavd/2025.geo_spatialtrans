"""tools/generalita/CK_D.py - prova sigillata su rene e fegato, metro ed esiti (docs/costruzione/REGOLA_C11.md, «Metro e soglie», «Esiti»,
«Controprove») con le funzioni congelate invariate, come tools/generalita/CG_D.py: S3c_D.load / D_of / intervals / compare / boot_idx (stimatore
appaiato, B = 2000, seme 20261123), S6_D.add (bracci in piu'), S9_A.F (f = 1,584), C3_sim_sub.measured (cellule misurate); h con
tools/sonda/S3b_h.py eseguito con exec. Compartimento unico: SC.TIS = ("tumour",), SC.GROUPS = {"tumour+stroma": ("tumour",)} (REGOLA_C11
«Note per il driver»; il nome del gruppo resta quello del codice congelato). M-4 tolta se la media di V >= 0,99 (S3c_D.load invariata).
Intervallo sempre (ii) = SC.intervals(...)[1]; differenza appaiata = SC.compare (w = f x meta' dell'intervallo percentile al 95 %).
  h <table> <out>  S3b_h.py con exec, MAP = {"tumour": ("A2", 1)} (sostituzione contata: l'asserzione sulle 5 aree di stroma non si applica);
                   semi [20261115, 1, j] come il tumore del polmone
  metro            (kidney/liver) <CK_RES>/area_values_L.csv e h_L.csv -> <CK_RES>/D_CK.json, esito.json, CP-REF.csv
                   Regola 1: estremo superiore di (ii) di D(Yreg) <= soglia_t regge, inferiore > soglia_t non regge, altrimenti incerta;
                   regola 2: batte il banale se d + w < 0 per D(Yreg) - D(B). Esito A (2 si', 1 regge), B (2 si', 1 incerta o non regge), C (2 no).
                   Sensibilita': delta = 0,5 h; D(Ysub) con le stesse regole (nessuna decisione ne dipende). Nota se pavimento_t - tetto_t <= 1 h.
                   C-4: D(P) - D(T) diverso, P peggio. CP-REF: tipo piu' frequente fra le cellule misurate tipizzate delle 5 aree V.
  dpos             (lung, controllo positivo di G-FROZEN) stesso calcolo sulle tabelle della conferma (results/conferma/area_values_L.csv, h_L.csv,
                   Ysub come braccio in piu'): D, se e (ii) del gruppo tumour devono essere quelli di results/conferma/D_conferma.json (L, by, tumour)
Uso: .venv/bin/python -B tools/generalita/CK_D.py <h|metro|dpos> [..]"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CK_common as CK
os.chdir(CK.REPO)
import numpy as np, pandas as pd
import S3c_D as SC, S6_D as S6, S9_A as S9
G = "tumour+stroma"
EXTRA = ("Yreg", "Ysub")
PAIRS = (("Yreg", "B"), ("Ysub", "B"), ("Ysub", "Yreg"), ("P", "T"), ("B0", "B1"), ("B", "T"), ("Yreg", "T"))
CP_EXPECT = {"kidney": ("PT", "DTL", "ATL", "TAL", "DCT", "CNT", "PC", "IC"), "liver": ("hepatocytes",)}   # epitelio tubulare (Lake 2023, subclass.l1); epatociti

def patch_SC():
    CK._set(SC, "TIS", ("tumour",), "data"); CK._set(SC, "GROUPS", {G: ("tumour",)}, "data"); return SC
def esito_int(lo, hi, thr): return "regge" if hi <= thr else ("non regge" if lo > thr else "incerta")
def esito_of(r1, r2): return ("A" if r1 == "regge" else "B") if r2 else "C"   # tabella di REGOLA_C11 «Esiti»

def load(table, h, extra, tmpdir):
    patch_SC(); U = pd.read_csv(table)
    base = U[U.arm.isin(["V", "T", "P", "B"])]; tmp = CK.out(f"{tmpdir}/area_values_L_VTPB.csv"); base.to_csv(tmp, index=False)
    data, drop, Vs = SC.load(tmp, h)
    pres = S6.add(data, U[U.arm.isin(extra)], extra); assert pres == list(extra), pres
    return data, drop, Vs

def compute(table, h, extra=EXTRA, pairs=PAIRS, tmpdir=None):
    data, drop, Vs = load(table, h, extra, tmpdir or CK.RES); F = S9.F
    idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB); arms = list(SC.ARMS) + list(extra); by = {}
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        by[g] = {"D": Dobs, "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in arms}, "ci_ii": {k: SC.intervals(Dobs[k], Dbs[k], F)[1] for k in arms},
                 "comp_ii": {f"{a}-{b}": SC.compare(Dobs, Dbs, a, b, F) for a, b in pairs}}
    return data, drop, Vs, by

def cp_ref():
    """CP-REF: tipo piu' frequente fra le cellule misurate (C3_sim_sub.measured) con tipo trasferito, sulle 5 aree V insieme."""
    import C3_sim_sub as C3S
    rows, tot = [], {}
    for i in range(len(CK.UNITS)):
        d = CK.run_dir("V", i); b = pd.read_parquet(f"{d}/bins.parquet"); cs = C3S.measured(b)
        tl = pd.read_parquet(f"{d}/labels_transferred.parquet").set_index("label").cell_type.reindex(cs); ty = tl[tl.notna()]
        vc = ty.value_counts(); rows.append(dict(unit=CK.label("V", i), n_measured=int(len(cs)), n_typed=int(len(ty)), top=str(vc.index[0]) if len(vc) else ""))
        for t, n in vc.items(): tot[t] = tot.get(t, 0) + int(n)
    R = pd.DataFrame(rows); R.to_csv(CK.out(f"{CK.RES}/CP-REF.csv"), index=False)
    top = max(tot, key=tot.get) if tot else ""
    return {"expected": list(CP_EXPECT[CK.TISSUE]), "top_type": top, "counts": tot, "pass": bool(top in CP_EXPECT[CK.TISSUE]), "per_area": rows}

def metro():
    R = CK.RES; data, drop, Vs, by = compute(f"{R}/area_values_L.csv", f"{R}/h_L.csv")
    ts = by[G]; D = ts["D"]; ci = ts["ci_ii"]; cp = ts["comp_ii"]
    pav, tet = D["B"], D["T"]; soglia = tet + 1.0; lo, hi = ci["Yreg"]
    r1 = esito_int(lo, hi, soglia); c2 = cp["Yreg-B"]; r2 = bool(c2["delta_ab"] + c2["w"] < 0)
    esito = esito_of(r1, r2)
    ls, hs = ci["Ysub"]; cs2 = cp["Ysub-B"]; r2s = bool(cs2["delta_ab"] + cs2["w"] < 0); r1s = esito_int(ls, hs, soglia)
    sens = {"delta_0.5": {"soglia": tet + 0.5, "esito_regola1": esito_int(lo, hi, tet + 0.5)},
            "Ysub": {"D": D["Ysub"], "ci_ii": [ls, hs], "esito_regola1": r1s, "batte_il_banale": r2s, "esito": esito_of(r1s, r2s),
                     "Ysub-Yreg": cp["Ysub-Yreg"]}}
    voices = {A: {a: dict(zip(data[A]["meas"], SC.ssqrt(SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])).tolist())) for a in ("B", "T", "P", "Yreg", "Ysub")}
              for A in SC.TIS}
    c4 = cp["P-T"]
    out = {"rule": "docs/costruzione/REGOLA_C11.md", "tissue": CK.TISSUE, "compartment_alias": "tumour", "f": S9.F, "B_boot": SC.NB, "seed": SC.SEED,
           "interval": "ii", "M4_dropped": drop, "V_M4_mean": Vs, "by": by, "pavimento_t": pav, "tetto_t": tet, "soglia_t": soglia,
           "pavimento_ci_ii": ci["B"], "tetto_ci_ii": ci["T"],
           "regola1": {"D_Yreg": D["Yreg"], "se": ts["D_se"]["Yreg"], "ci_ii": [lo, hi], "soglia_t": soglia, "esito": r1},
           "regola2": {"comparison": c2, "batte_il_banale": r2}, "esito": esito, "floor_minus_ceiling": pav - tet, "floor_ceiling_le_1h": bool(pav - tet <= 1.0),
           "C4": {"comparison": c4, "pass": bool(c4["outcome"] == "different" and c4["better"] == "T")}, "C5": cp["B0-B1"], "sensibilita": sens, "voices": voices,
           "overrides": {k: (kind, str(v)) for k, (kind, v) in CK.OVR.items()}}
    out["CP_REF"] = cp_ref()
    CK.dump(out, f"{R}/D_CK.json")
    e = {k: out[k] for k in ("tissue", "esito", "pavimento_t", "tetto_t", "soglia_t", "floor_minus_ceiling", "floor_ceiling_le_1h")}
    e.update(regola1=r1, regola2=r2, C4=out["C4"]["pass"], CP_REF=out["CP_REF"]["pass"], esito_Ysub=sens["Ysub"]["esito"], source=f"{R}/D_CK.json")
    CK.dump(e, f"{R}/esito.json"); print(json.dumps({k: e[k] for k in ("tissue", "esito", "regola1", "regola2", "floor_ceiling_le_1h", "C4", "CP_REF")}))

def dpos():
    assert CK.LUNG; td = f"{CK.ROOT}/dpos"
    _, drop, _, by = compute(f"{CK.REPO}/results/conferma/area_values_L.csv", f"{CK.REPO}/results/conferma/h_L.csv", extra=("Ysub",),
                             pairs=(("Ysub", "B"), ("P", "T"), ("B0", "B1"), ("B", "T")), tmpdir=td)
    ref = json.load(open(f"{CK.REPO}/results/conferma/D_conferma.json"))["L"]["by"]["tumour"]; me = by[G]; dev = 0.0; keys = []
    for k in ("D", "D_se", "ci_ii"):
        for arm, v in ref[k].items():
            a, b = np.atleast_1d(np.asarray(me[k][arm], float)), np.atleast_1d(np.asarray(v, float)); dev = max(dev, float(np.max(np.abs(a - b)))); keys.append(f"{k}.{arm}")
    g = {"compared": keys, "max_abs_dev": dev, "M4_dropped": drop, "pass": bool(dev <= 1e-12 and len(keys) == 18)}
    CK.dump(g, f"{td}/dpos.json"); print(json.dumps({"dpos": g["pass"], "n": len(keys), "max_abs_dev": dev}))

if __name__ == "__main__":
    CK.check_layout(); a = sys.argv[1:]
    if a[0] == "h":
        CK.out(a[2]); CK.exec_frozen(CK.P_H, [a[1], a[2]]); print(json.dumps({"subst": CK.SUBST, "out": a[2]}))
    elif a[0] == "metro": assert not CK.LUNG; metro()
    elif a[0] == "dpos": dpos()
    else: raise SystemExit(a[0])
