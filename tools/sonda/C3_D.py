"""tools/sonda/C3_D.py - costruzione 3 (docs/costruzione/REGOLA_C3.md): D dei bracci Ysub, Ysp, Yden con lo stimatore appaiato di S3c
invariato (attraverso S6_D.add, stessi indici bootstrap, seme 20261123, B = 2000, metodo (ii)), accanto ai bracci di C1 e C2.
Cancello G-INT: D e intervalli di tutti i bracci di C2 identici a results/costruzione/C2/D.json (1e-12).
Regole: pezzo (Ysub - Ynuc tutto sotto 0), controprova CP-SUB (Ysub - Yden tutto sotto 0), uscita di G1, A1, A2 con il simulatore scelto.
Uscite: results/costruzione/C3/D.json, per_measure.csv, A2_voices.csv. Uso: .venv/bin/python -B tools/sonda/C3_D.py"""
import os, sys, json, numpy as np, pandas as pd
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools"); sys.path.insert(0, "tools/sonda")
import S3c_D as SC, S6_D as S6, C1_D as C1D
RES = "results/costruzione/C3"; T7 = "results/costruzione/C1/area_values.csv"; T8 = "results/costruzione/C2/area_values.csv"; T9 = f"{RES}/area_values.csv"
OLDC = ("Ymix", "Ycp", "Gm"); NEWC = ("Ysub", "Ysp", "Yden"); SOGLIA, USCITA, F = C1D.SOGLIA, C1D.USCITA, C1D.F

if __name__ == "__main__":
    data, drop, Vs = SC.load(S6.T3, S6.H3); p4 = S6.add(data, pd.read_csv(S6.T4), S6.OLD); p6 = S6.add(data, pd.read_csv(S6.T6), S6.NEW)
    p7 = S6.add(data, pd.read_csv(T7), ("Ynuc", "Yrand")); p8 = S6.add(data, pd.read_csv(T8), OLDC); pc = S6.add(data, pd.read_csv(T9), NEWC); assert pc == list(NEWC), pc
    r3 = json.load(open(S6.REF3)); r2 = json.load(open("results/costruzione/C2/D.json")); meth = r3["COV"]["method"]; f = r3["f"]; fac = 1.0 if meth == "i" else f
    arms = list(SC.ARMS) + p4 + p6 + p7 + p8 + pc; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)
    res = {"rule": "docs/costruzione/REGOLA_C3.md", "method": meth, "f": f, "arms": arms, "by": {}}; dev = []
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        ci = {k: SC.intervals(Dobs[k], Dbs[k], f)[0 if meth == "i" else 1] for k in arms}
        for k, v in r2["by"][g]["D"].items(): dev.append(abs(Dobs[k] - v))
        for k, v in r2["by"][g]["D_ci"].items(): dev += [abs(a - b) for a, b in zip(ci[k], v)]
        def diff(a, b):
            d = Dobs[a] - Dobs[b]; lo, hi = np.percentile(Dbs[a] - Dbs[b], [2.5, 97.5]); w = fac * (hi - lo) / 2
            return {"a": a, "b": b, "delta": float(d), "w": float(w), "lo": float(d - w), "hi": float(d + w), "same_sign_share": float(np.mean(np.sign(Dbs[a] - Dbs[b]) == np.sign(d)))}
        pairs = [("Ysub", "Ynuc"), ("Ysub", "Yden"), ("Ysp", "Ynuc"), ("Yden", "Ynuc"), ("Ysub", "Ysp"), ("Ysub", "Ycp"), ("Ysub", "Gm"), ("Ysub", "T")]
        res["by"][g] = {"D": {k: Dobs[k] for k in ("T", "B", "Yalt", "Ynuc") + OLDC + NEWC}, "D_ci": {k: list(map(float, ci[k])) for k in ("T", "B", "Ynuc") + OLDC + NEWC},
                        "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in ("Ynuc",) + NEWC}, "diff": {f"{a}-{b}": diff(a, b) for a, b in pairs}}
    ts = res["by"]["tumour+stroma"]; dd = ts["diff"]
    res["G-INT"] = {"max_dev": float(max(dev)), "n": len(dev), "pass": bool(max(dev) <= 1e-12)}
    res["piece_enters_Ysub"] = bool(dd["Ysub-Ynuc"]["hi"] < 0); res["CP-SUB_pass"] = bool(dd["Ysub-Yden"]["hi"] < 0); res["Yden_passes_rule1"] = bool(dd["Yden-Ynuc"]["hi"] < 0)
    arm = "Ynuc"
    if res["piece_enters_Ysub"]: arm = "Ysub" if (res["CP-SUB_pass"] or not res["Yden_passes_rule1"]) else "Yden"
    v, se = ts["D"][arm], ts["D_se"][arm]; res["simulator"] = arm; res["G1_exit_close"] = bool(ts["D_ci"][arm][0] > USCITA)
    res["A1"] = {"valore": v, "se": se, "esito": "regge" if v + 2 * se <= SOGLIA else ("non regge" if v - 2 * se > SOGLIA else "incerta")}
    per = []
    for A in SC.TIS:
        for a in ("Ynuc", "Ycp", "Gm") + NEWC:
            q = SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])
            for j, m in enumerate(data[A]["meas"]): per.append(dict(A=A, measure=m, arm=a, q=float(q[j]), d=float(SC.ssqrt(q[j])), arm_mean=float(data[A]["X"][a][:, j].mean()), V_mean=float(data[A]["X"]["V"][:, j].mean())))
    pd.DataFrame(per).to_csv(f"{RES}/per_measure.csv", index=False)
    o2, P2 = C1D.a2(data, arm, {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); P2.to_csv(f"{RES}/A2_voices.csv", index=False)
    res["A2"] = o2; json.dump(res, open(f"{RES}/D.json", "w"), indent=1)
    print(json.dumps({"D": ts["D"], "ci": ts["D_ci"], "diff": dd, "piece_Ysub": res["piece_enters_Ysub"], "CP-SUB": res["CP-SUB_pass"], "simulator": arm,
                      "exit": res["G1_exit_close"], "A1": res["A1"], "A2": o2, "G-INT": res["G-INT"]}, indent=1))
