"""tools/sonda/C4_D.py - costruzione 4 (docs/costruzione/REGOLA_C4.md): D di Ygeo con lo stimatore appaiato di S3c invariato (S6_D.add, stessi
indici bootstrap, seme 20261123, B = 2000, metodo (ii)), accanto ai bracci di C1, C2, C3. G-INT: D e intervalli dei bracci di C3 identici a
results/costruzione/C3/D.json (1e-12). Regole: pezzo (A5 da results/costruzione/C4/A5.json e A1 con Ygeo), A1, uscita di G1, A2.
Uscite: results/costruzione/C4/D.json, per_measure.csv, A2_voices.csv. Uso: .venv/bin/python -B tools/sonda/C4_D.py"""
import os, sys, json, numpy as np, pandas as pd
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools"); sys.path.insert(0, "tools/sonda")
import S3c_D as SC, S6_D as S6, C1_D as C1D
RES = "results/costruzione/C4"; T7 = "results/costruzione/C1/area_values.csv"; T8 = "results/costruzione/C2/area_values.csv"; T9 = "results/costruzione/C3/area_values.csv"
T10 = f"{RES}/area_values.csv"; OLDC = ("Ymix", "Ycp", "Gm"); C3A = ("Ysub", "Ysp", "Yden"); NEWC = ("Ygeo",); SOGLIA, USCITA, F = C1D.SOGLIA, C1D.USCITA, C1D.F

if __name__ == "__main__":
    data, drop, Vs = SC.load(S6.T3, S6.H3); p4 = S6.add(data, pd.read_csv(S6.T4), S6.OLD); p6 = S6.add(data, pd.read_csv(S6.T6), S6.NEW)
    p7 = S6.add(data, pd.read_csv(T7), ("Ynuc", "Yrand")); p8 = S6.add(data, pd.read_csv(T8), OLDC); p9 = S6.add(data, pd.read_csv(T9), C3A)
    pc = S6.add(data, pd.read_csv(T10), NEWC); assert pc == list(NEWC), pc
    r3 = json.load(open(S6.REF3)); rc3 = json.load(open("results/costruzione/C3/D.json")); meth = r3["COV"]["method"]; f = r3["f"]; fac = 1.0 if meth == "i" else f
    arms = list(SC.ARMS) + p4 + p6 + p7 + p8 + p9 + pc; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)
    a5 = json.load(open(f"{RES}/A5.json")); res = {"rule": "docs/costruzione/REGOLA_C4.md", "method": meth, "f": f, "arms": arms, "by": {}}; dev = []
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        ci = {k: SC.intervals(Dobs[k], Dbs[k], f)[0 if meth == "i" else 1] for k in arms}
        for k, v in rc3["by"][g]["D"].items(): dev.append(abs(Dobs[k] - v))
        for k, v in rc3["by"][g]["D_ci"].items(): dev += [abs(a - b) for a, b in zip(ci[k], v)]
        def diff(a, b):
            d = Dobs[a] - Dobs[b]; lo, hi = np.percentile(Dbs[a] - Dbs[b], [2.5, 97.5]); w = fac * (hi - lo) / 2
            return {"a": a, "b": b, "delta": float(d), "w": float(w), "lo": float(d - w), "hi": float(d + w), "same_sign_share": float(np.mean(np.sign(Dbs[a] - Dbs[b]) == np.sign(d)))}
        pairs = [("Ygeo", "Ysub"), ("Ygeo", "Ynuc"), ("Ygeo", "T")]
        res["by"][g] = {"D": {k: Dobs[k] for k in ("T", "B", "Ynuc", "Ysub") + NEWC}, "D_ci": {k: list(map(float, ci[k])) for k in ("T", "B", "Ynuc", "Ysub") + NEWC},
                        "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in ("Ysub",) + NEWC}, "diff": {f"{a}-{b}": diff(a, b) for a, b in pairs}}
    ts = res["by"]["tumour+stroma"]; dd = ts["diff"]
    res["G-INT"] = {"max_dev": float(max(dev)), "n": len(dev), "pass": bool(max(dev) <= 1e-12)}
    vg, sg = ts["D"]["Ygeo"], ts["D_se"]["Ygeo"]; res["A1_Ygeo_regge"] = bool(vg + 2 * sg <= SOGLIA); res["A5_rule"] = bool(a5["piece_rule_A5"])
    res["piece_enters_Ygeo"] = bool(res["A5_rule"] and res["A1_Ygeo_regge"]); res["regression_A1"] = bool(res["A5_rule"] and not res["A1_Ygeo_regge"])
    arm = "Ygeo" if res["piece_enters_Ygeo"] else "Ysub"; v, se = ts["D"][arm], ts["D_se"][arm]; res["simulator"] = arm; res["G1_exit_close"] = bool(ts["D_ci"][arm][0] > USCITA)
    res["A1"] = {"valore": v, "se": se, "esito": "regge" if v + 2 * se <= SOGLIA else ("non regge" if v - 2 * se > SOGLIA else "incerta")}
    res["A5"] = {k: a5["arms"][arm][k] for k in ("A5", "A5_se", "esito")}; res["CP-SHAPE_pass"] = bool(a5["CP-SHAPE_pass"]); res["P5_contains_0"] = bool(dd["Ygeo-Ysub"]["lo"] <= 0 <= dd["Ygeo-Ysub"]["hi"])
    per = []
    for A in SC.TIS:
        for a in ("Ysub",) + NEWC:
            q = SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])
            for j, m in enumerate(data[A]["meas"]): per.append(dict(A=A, measure=m, arm=a, q=float(q[j]), d=float(SC.ssqrt(q[j])), arm_mean=float(data[A]["X"][a][:, j].mean()), V_mean=float(data[A]["X"]["V"][:, j].mean())))
    pd.DataFrame(per).to_csv(f"{RES}/per_measure.csv", index=False)
    o2, P2 = C1D.a2(data, arm, {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); P2.to_csv(f"{RES}/A2_voices.csv", index=False)
    res["A2"] = o2; json.dump(res, open(f"{RES}/D.json", "w"), indent=1)
    print(json.dumps({"D": ts["D"], "ci": ts["D_ci"], "diff": dd, "A5_rule": res["A5_rule"], "A1_Ygeo_regge": res["A1_Ygeo_regge"], "simulator": arm, "exit": res["G1_exit_close"],
                      "A1": res["A1"], "A5": res["A5"], "A2": o2, "G-INT": res["G-INT"], "P5": res["P5_contains_0"]}, indent=1))
