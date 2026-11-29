"""tools/sonda/C2_D.py - costruzione 2 (docs/costruzione/REGOLA_C2.md): D dei bracci Ymix, Ycp, Gm con lo stimatore appaiato di S3c
invariato (attraverso S6_D.add, stessi indici bootstrap, seme 20261123, B = 2000, metodo (ii)), accanto ai bracci di C1.
Cancello G-INT: D e intervalli di tutti i bracci di C1 identici a results/costruzione/C1/D.json (1e-12).
Regole: pezzo (Ymix - Ynuc tutto sotto 0), controprova CP-GAM (Gm - Ymix tutto sopra 0), riferimento Ycp (Ycp - Ymix), uscita di G1
(estremo inferiore di D del simulatore > 2,151), A1 (D + 2 se <= 1,336), A2 con il simulatore scelto (a2 di C1_D).
Uscite: results/costruzione/C2/D.json, per_measure.csv, A2_voices.csv. Uso: .venv/bin/python -B tools/sonda/C2_D.py"""
import os, sys, json, numpy as np, pandas as pd
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools"); sys.path.insert(0, "tools/sonda")
import S3c_D as SC, S6_D as S6, C1_D as C1D
RES = "results/costruzione/C2"; T7 = "results/costruzione/C1/area_values.csv"; T8 = f"{RES}/area_values.csv"; NEWC = ("Ymix", "Ycp", "Gm")
SOGLIA, USCITA, F = C1D.SOGLIA, C1D.USCITA, C1D.F

if __name__ == "__main__":
    data, drop, Vs = SC.load(S6.T3, S6.H3); p4 = S6.add(data, pd.read_csv(S6.T4), S6.OLD); p6 = S6.add(data, pd.read_csv(S6.T6), S6.NEW)
    p7 = S6.add(data, pd.read_csv(T7), ("Ynuc", "Yrand")); pc = S6.add(data, pd.read_csv(T8), NEWC); assert pc == list(NEWC), pc
    r3 = json.load(open(S6.REF3)); r1 = json.load(open("results/costruzione/C1/D.json")); meth = r3["COV"]["method"]; f = r3["f"]; fac = 1.0 if meth == "i" else f
    arms = list(SC.ARMS) + p4 + p6 + p7 + pc; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)
    res = {"rule": "docs/costruzione/REGOLA_C2.md", "method": meth, "f": f, "arms": arms, "by": {}}; dev = []
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        ci = {k: SC.intervals(Dobs[k], Dbs[k], f)[0 if meth == "i" else 1] for k in arms}
        for k, v in r1["by"][g]["D"].items(): dev.append(abs(Dobs[k] - v))
        for k, v in r1["by"][g]["D_ci"].items(): dev += [abs(a - b) for a, b in zip(ci[k], v)]
        def diff(a, b):
            d = Dobs[a] - Dobs[b]; lo, hi = np.percentile(Dbs[a] - Dbs[b], [2.5, 97.5]); w = fac * (hi - lo) / 2
            return {"a": a, "b": b, "delta": float(d), "w": float(w), "lo": float(d - w), "hi": float(d + w), "same_sign_share": float(np.mean(np.sign(Dbs[a] - Dbs[b]) == np.sign(d)))}
        pairs = [("Ymix", "Ynuc"), ("Gm", "Ymix"), ("Gm", "Ynuc"), ("Ycp", "Ymix"), ("Ycp", "Ynuc"), ("Ymix", "T"), ("Ycp", "T")]
        res["by"][g] = {"D": {k: Dobs[k] for k in ("T", "B", "Yalt", "Ynuc", "Yrand") + NEWC}, "D_ci": {k: list(map(float, ci[k])) for k in ("T", "B", "Yalt", "Ynuc") + NEWC},
                        "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in ("Ynuc",) + NEWC}, "diff": {f"{a}-{b}": diff(a, b) for a, b in pairs}}
    ts = res["by"]["tumour+stroma"]; dd = ts["diff"]
    res["G-INT"] = {"max_dev": float(max(dev)), "n": len(dev), "pass": bool(max(dev) <= 1e-12)}
    res["piece_enters"] = bool(dd["Ymix-Ynuc"]["hi"] < 0); res["CP-GAM_pass"] = bool(dd["Gm-Ymix"]["lo"] > 0)
    res["P4_Gm_no_gain"] = bool(dd["Gm-Ynuc"]["lo"] <= 0 <= dd["Gm-Ynuc"]["hi"]); res["Ycp_better_than_Ymix"] = bool(dd["Ycp-Ymix"]["hi"] < 0)
    arm = "Ymix" if res["piece_enters"] else "Ynuc"; v, se = ts["D"][arm], ts["D_se"][arm]; res["simulator"] = arm
    res["G1_exit_close"] = bool(ts["D_ci"][arm][0] > USCITA)
    res["A1"] = {"valore": v, "se": se, "esito": "regge" if v + 2 * se <= SOGLIA else ("non regge" if v - 2 * se > SOGLIA else "incerta")}
    per = []
    for A in SC.TIS:
        for a in ("Ynuc",) + NEWC:
            q = SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])
            for j, m in enumerate(data[A]["meas"]): per.append(dict(A=A, measure=m, arm=a, q=float(q[j]), d=float(SC.ssqrt(q[j])), arm_mean=float(data[A]["X"][a][:, j].mean()), V_mean=float(data[A]["X"]["V"][:, j].mean())))
    pd.DataFrame(per).to_csv(f"{RES}/per_measure.csv", index=False)
    o2, P2 = C1D.a2(data, arm, {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); P2.to_csv(f"{RES}/A2_voices.csv", index=False)
    oc, Pc = C1D.a2(data, "Ycp", {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); Pc.to_csv(f"{RES}/A2_voices_Ycp.csv", index=False)
    res["A2"] = o2; res["A2_Ycp"] = oc; json.dump(res, open(f"{RES}/D.json", "w"), indent=1)
    print(json.dumps({"D": ts["D"], "ci": ts["D_ci"], "diff": dd, "piece": res["piece_enters"], "CP": res["CP-GAM_pass"], "exit": res["G1_exit_close"],
                      "A1": res["A1"], "A2": o2, "A2_Ycp": oc, "G-INT": res["G-INT"]}, indent=1))
