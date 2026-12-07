"""Ricalcolo indipendente di pavimento, tetto e misura (compiti A, B, C). Codice scritto da zero: non importa S3c_D.py ne' altri
moduli del repository. Legge solo le tabelle in results/ (sola lettura); scrive solo nella cartella di questo script.
Uso: python3 -B ricalcolo.py"""
import os, json, numpy as np, pandas as pd
from scipy import stats

REPO = "/home/user/2025.geo_spatialtrans"
OUT = os.path.dirname(os.path.abspath(__file__))
COMP = ("tumour", "stroma")
MS = ["M1", "M2", "M3", "M4", "M5", "M6"]
SEED, NB, DELTA = 20261123, 2000, 1.0
N = 5
F = float(np.sqrt(N / (N - 1)) * stats.t.ppf(0.975, N - 1) / stats.norm.ppf(0.975))
GROUPS = {"tumour+stroma": COMP, "tumour": ("tumour",), "stroma": ("stroma",)}


def read(path):
    U = pd.read_csv(path)
    parts = U.unit.str.split("_")
    U["area"] = parts.str[-1].astype(int)
    assert (parts.str[-2] == U.A).all(), path
    return U


def build(U, hpath, arms):
    """per compartimento: matrici 5 aree x misure (media delle righe per area), h, misure tenute (M4 tolta se media di V >= 0,99)."""
    H = pd.read_csv(hpath); data = {}
    for A in COMP:
        v = U[(U.A == A) & (U.arm == "V")]
        assert len(v) == 5
        meas = [m for m in MS if not (m == "M4" and v.M4.mean() >= 0.99)]
        h = np.array([H.loc[(H.A == A) & (H.measure == "M-" + m[1:]), "h"].item() for m in meas], float)
        X = {}
        for a in ["V"] + list(arms):
            u = U[(U.A == A) & (U.arm == a)]
            g = u.groupby("area")[meas].mean().sort_index()
            X[a] = g
        ref = list(X["V"].index)
        for a, g in X.items():
            assert list(g.index) == ref and len(ref) == 5, (A, a, list(g.index))
        data[A] = {"X": {a: g.to_numpy(float) for a, g in X.items()}, "h": h, "meas": ["M-" + m[1:] for m in meas]}
    return data


def qcell(Xa, Xv, h):
    """q = (media(d)^2 - var(d)/n) / h^2, d = braccio - V per area; Xa, Xv (..., n, m)."""
    d = Xa - Xv; n = d.shape[-2]
    mu = d.sum(axis=-2) / n
    s2 = ((d - mu[..., None, :]) ** 2).sum(axis=-2) / (n - 1)
    return (mu ** 2 - s2 / n) / h ** 2


def sroot(x): return np.sign(x) * np.sqrt(np.abs(x))


def Dval(data, arm, comps, idx=None):
    qs = []
    for A in comps:
        X, h = data[A]["X"], data[A]["h"]
        if idx is None: qs.append(qcell(X[arm], X["V"], h))
        else: qs.append(qcell(X[arm][idx[A]], X["V"][idx[A]], h))
    return sroot(np.concatenate(qs, axis=-1).mean(axis=-1))


def boot(seed):
    rng = np.random.default_rng(seed)
    return {A: rng.integers(0, N, size=(NB, N)) for A in COMP}   # tumore poi stroma


def summarise(data, arms, idx, pairs):
    res = {}
    for g, comps in GROUPS.items():
        Do = {a: float(Dval(data, a, comps)) for a in arms}
        Db = {a: Dval(data, a, comps, idx) for a in arms}
        r = {"D": Do, "se": {}, "ci_ii": {}, "comp": {}}
        for a in arms:
            r["se"][a] = float(F * np.std(Db[a], ddof=1))
            shift = np.median(Db[a]) - Do[a]
            lo, hi = np.percentile(Db[a], [2.5, 97.5]) - shift
            r["ci_ii"][a] = [float(Do[a] + F * (lo - Do[a])), float(Do[a] + F * (hi - Do[a]))]
        for a, b in pairs:
            d = Do[a] - Do[b]; lo, hi = np.percentile(Db[a] - Db[b], [2.5, 97.5]); w = float(F * (hi - lo) / 2)
            out = "equal" if abs(d) + w <= DELTA else ("different" if abs(d) - w > DELTA else "undetermined")
            r["comp"][f"{a}-{b}"] = {"delta": float(d), "w": w, "lo": float(d - w), "hi": float(d + w), "outcome": out}
        res[g] = r
    return res, Db


def voices(data, arm):
    rows = []
    for A in COMP:
        X, h = data[A]["X"], data[A]["h"]; q = qcell(X[arm], X["V"], h)
        for j, m in enumerate(data[A]["meas"]):
            rows.append({"A": A, "measure": m, "q_h2": float(q[j]), "s_signed_h": float(sroot(q[j])), "mean_d_over_h": float((X[arm][:, j] - X["V"][:, j]).mean() / h[j])})
    P = pd.DataFrame(rows); P["share_of_sum_q"] = P.q_h2 / P.q_h2.sum()
    return P.sort_values("q_h2", ascending=False).reset_index(drop=True)


def maxdev(pairs):
    pairs = [(k, float(a), float(b)) for k, a, b in pairs]
    k, a, b = max(pairs, key=lambda x: abs(x[1] - x[2]))
    return {"max_abs_dev": abs(a - b), "where": k, "n": len(pairs)}


def main():
    rep = {"f": F, "seed": SEED, "NB": NB}
    # ---------- A1 polmone (conferma)
    UL = read(f"{REPO}/results/conferma/area_values_L.csv")
    armsL = ["T", "B", "P", "Ysub"]
    dL = build(UL, f"{REPO}/results/conferma/h_L.csv", armsL)
    pL = (("Ysub", "B"), ("Ysub", "T"), ("B", "T"), ("P", "T"))
    idx = boot(SEED); idx2 = boot(1)
    rL, _ = summarise(dL, armsL, idx, pL); rL2, _ = summarise(dL, armsL, idx2, pL)
    J = json.load(open(f"{REPO}/results/conferma/D_conferma.json"))["L"]["by"]
    cmpD, cmpCI, cmpSE, cmpC = [], [], [], []
    for g in GROUPS:
        for a in armsL:
            cmpD.append((f"{g} {a} D", rL[g]["D"][a], J[g]["D"][a])); cmpSE.append((f"{g} {a} se", rL[g]["se"][a], J[g]["D_se"][a]))
            for i in (0, 1): cmpCI.append((f"{g} {a} ci[{i}]", rL[g]["ci_ii"][a][i], J[g]["ci_ii"][a][i]))
        for k in ("Ysub-B", "Ysub-T", "B-T", "P-T"):
            cmpC.append((f"{g} {k} delta", rL[g]["comp"][k]["delta"], J[g]["comp_ii"][k]["delta_ab"])); cmpC.append((f"{g} {k} w", rL[g]["comp"][k]["w"], J[g]["comp_ii"][k]["w"]))
    rep["A1_lung"] = {"mine": rL["tumour+stroma"], "D": maxdev(cmpD), "se": maxdev(cmpSE), "ci": maxdev(cmpCI), "comp": maxdev(cmpC),
                      "otherseed_vs_file_ci": maxdev([(f"{g} {a} ci[{i}]", rL2[g]["ci_ii"][a][i], J[g]["ci_ii"][a][i]) for g in GROUPS for a in armsL for i in (0, 1)]),
                      "otherseed_vs_file_w": maxdev([(f"{g} {k} w", rL2[g]["comp"][k]["w"], J[g]["comp_ii"][k]["w"]) for g in GROUPS for k in ("Ysub-B", "Ysub-T", "B-T", "P-T")])}
    # ---------- A2 colon (generalita)
    UC = read(f"{REPO}/results/generalita/area_values_L.csv")
    armsC = ["T", "B", "P", "Ysub", "Ylung"]
    dC = build(UC, f"{REPO}/results/generalita/h_L.csv", armsC)
    pC = (("Ysub", "B"), ("Ylung", "Ysub"), ("P", "T"), ("B", "T"), ("Ysub", "T"))
    rC, _ = summarise(dC, armsC, idx, pC); rC2, _ = summarise(dC, armsC, idx2, pC)
    J = json.load(open(f"{REPO}/results/generalita/D_generalita.json"))["by"]
    cmpD, cmpCI, cmpSE, cmpC = [], [], [], []
    for g in GROUPS:
        for a in armsC:
            cmpD.append((f"{g} {a} D", rC[g]["D"][a], J[g]["D"][a])); cmpSE.append((f"{g} {a} se", rC[g]["se"][a], J[g]["D_se"][a]))
            for i in (0, 1): cmpCI.append((f"{g} {a} ci[{i}]", rC[g]["ci_ii"][a][i], J[g]["ci_ii"][a][i]))
        for a, b in pC:
            k = f"{a}-{b}"; cmpC.append((f"{g} {k} delta", rC[g]["comp"][k]["delta"], J[g]["comp_ii"][k]["delta_ab"])); cmpC.append((f"{g} {k} w", rC[g]["comp"][k]["w"], J[g]["comp_ii"][k]["w"]))
    rep["A2_colon"] = {"mine": rC["tumour+stroma"], "D": maxdev(cmpD), "se": maxdev(cmpSE), "ci": maxdev(cmpCI), "comp": maxdev(cmpC),
                       "otherseed_vs_file_ci": maxdev([(f"{g} {a} ci[{i}]", rC2[g]["ci_ii"][a][i], J[g]["ci_ii"][a][i]) for g in GROUPS for a in armsC for i in (0, 1)])}
    # ---------- A3 sfasamento (C8): V, T, B, P, Ysub dalle tabelle di conferma / generalita, bracci nuovi da C8
    DA = pd.read_csv(f"{REPO}/results/costruzione/C8/D_arms.csv"); DD = pd.read_csv(f"{REPO}/results/costruzione/C8/D_diff.csv")
    tissues = {"lung": (UL, f"{REPO}/results/conferma/h_L.csv", ["Yreg", "Yreg_half", "Vreg"]),
               "colon": (UC, f"{REPO}/results/generalita/h_L.csv", ["Yreg", "Vreg"])}
    cmpD, cmpCI, cmpSE, cmpC = [], [], [], []; data8 = {}; res8 = {}
    for t, (Ub, hp, new) in tissues.items():
        U8 = read(f"{REPO}/results/costruzione/C8/area_values_{t}.csv")
        U = pd.concat([Ub[Ub.arm.isin(["V", "T", "B", "P", "Ysub"])], U8], ignore_index=True)
        arms = ["T", "Ysub"] + new
        d = build(U, hp, arms); data8[t] = d
        pairs = [(a, "Ysub") for a in new] + ([("Yreg_half", "Yreg")] if "Yreg_half" in new else [])
        r, _ = summarise(d, arms, idx, pairs); res8[t] = r
        for _, row in DA[DA.tissue == t].iterrows():
            g, a = row.group, row.arm
            cmpD.append((f"{t} {g} {a} D", r[g]["D"][a], row.D)); cmpSE.append((f"{t} {g} {a} se", r[g]["se"][a], row.D_se))
            cmpCI.append((f"{t} {g} {a} lo", r[g]["ci_ii"][a][0], row.ci_lo)); cmpCI.append((f"{t} {g} {a} hi", r[g]["ci_ii"][a][1], row.ci_hi))
        for _, row in DD[DD.tissue == t].iterrows():
            c = r[row.group]["comp"][row.pair]
            for x in ("delta", "w", "lo", "hi"): cmpC.append((f"{t} {row.group} {row.pair} {x}", c[x], row[x]))
    rep["A3_C8"] = {"D": maxdev(cmpD), "se": maxdev(cmpSE), "ci": maxdev(cmpCI), "diff": maxdev(cmpC), "n_rows_D_arms": len(DA), "n_rows_D_diff": len(DD),
                    "mine_ts": {t: {"D": res8[t]["tumour+stroma"]["D"], "ci_ii": res8[t]["tumour+stroma"]["ci_ii"]} for t in res8}}
    # ---------- B sostituzione con V (versione perfetta della voce 2)
    soglia = {"lung": rL["tumour+stroma"]["D"]["T"] + 1.0, "colon": rC["tumour+stroma"]["D"]["T"] + 1.0}
    cases = {"i_stroma_M5": [("stroma", "M-5")], "ii_M1M2M5_both": [(A, m) for A in COMP for m in ("M-1", "M-2", "M-5")]}
    rowsB = []
    for t in ("lung", "colon"):
        d = data8[t]
        for base in ("Yreg", "Ysub"):
            for cname, cells in cases.items():
                nm = f"{base}_{cname}"
                for A in COMP: d[A]["X"][nm] = d[A]["X"][base].copy()
                for A, m in cells:
                    j = d[A]["meas"].index(m); d[A]["X"][nm][:, j] = d[A]["X"]["V"][:, j]
                Do = {a: float(Dval(d, a, COMP)) for a in (nm, base, "Yreg")}; Db = {a: Dval(d, a, COMP, idx) for a in (nm, base, "Yreg")}
                sh = np.median(Db[nm]) - Do[nm]; lo, hi = np.percentile(Db[nm], [2.5, 97.5]) - sh
                ci = [Do[nm] + F * (lo - Do[nm]), Do[nm] + F * (hi - Do[nm])]
                st = "regge" if ci[1] <= soglia[t] else ("non regge" if ci[0] > soglia[t] else "incerta")
                row = dict(tissue=t, arm=base, case=cname, D=Do[nm], se=float(F * np.std(Db[nm], ddof=1)), ci_lo=ci[0], ci_hi=ci[1], soglia=soglia[t], A1=st,
                           D_base=Do[base], ci_base_lo=None, ci_base_hi=None)
                for ref in sorted({base, "Yreg"}):
                    dd = Do[nm] - Do[ref]; pl, ph = np.percentile(Db[nm] - Db[ref], [2.5, 97.5]); w = F * (ph - pl) / 2
                    row[f"diff_vs_{ref}"] = dd; row[f"diff_vs_{ref}_lo"] = dd - w; row[f"diff_vs_{ref}_hi"] = dd + w
                shb = np.median(Db[base]) - Do[base]; lb, hb = np.percentile(Db[base], [2.5, 97.5]) - shb
                row["ci_base_lo"], row["ci_base_hi"] = Do[base] + F * (lb - Do[base]), Do[base] + F * (hb - Do[base])
                rowsB.append(row)
    B = pd.DataFrame(rowsB); B.to_csv(f"{OUT}/B_substitution.csv", index=False)
    rep["soglia"] = soglia
    # ---------- C voci di Yreg (e di Ysub per confronto)
    for t in ("lung", "colon"):
        for a in ("Yreg", "Ysub"):
            voices(data8[t], a).to_csv(f"{OUT}/C_voices_{t}_{a}.csv", index=False)
    json.dump(rep, open(f"{OUT}/ricalcolo.json", "w"), indent=1, default=float)
    print("f", F)
    for k in ("A1_lung", "A2_colon", "A3_C8"):
        print(k, {x: (f"{v['max_abs_dev']:.2e}", v["where"], v["n"]) for x, v in rep[k].items() if isinstance(v, dict) and "max_abs_dev" in v})
    print("lung ts D", {a: round(v, 4) for a, v in rL["tumour+stroma"]["D"].items()}, "ci", {a: [round(x, 4) for x in v] for a, v in rL["tumour+stroma"]["ci_ii"].items()})
    print("colon ts D", {a: round(v, 4) for a, v in rC["tumour+stroma"]["D"].items()}, "ci", {a: [round(x, 4) for x in v] for a, v in rC["tumour+stroma"]["ci_ii"].items()})
    print("C8 ts", {t: {a: round(v, 4) for a, v in rep["A3_C8"]["mine_ts"][t]["D"].items()} for t in res8})
    print("soglia", soglia)
    pd.set_option("display.width", 250)
    print(B[["tissue", "arm", "case", "D", "ci_lo", "ci_hi", "A1", "D_base", "ci_base_lo", "ci_base_hi"] + [c for c in B.columns if c.startswith("diff_vs")]].round(3).to_string())
    for t in ("lung", "colon"):
        print(t, "Yreg voices"); print(voices(data8[t], "Yreg").round(4).to_string())


if __name__ == "__main__":
    main()
