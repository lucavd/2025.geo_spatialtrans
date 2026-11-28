"""tools/sonda/C1_D.py - costruzione 1 (docs/costruzione/REGOLA_C1.md): D dei bracci Ynuc e Yrand con lo stimatore appaiato di S3c
invariato (tools/sonda/S3c_D.py, attraverso tools/sonda/S6_D.py: stesse tabelle, stessi indici bootstrap, seme 20261123, B = 2000, metodo (ii)).
Cancello G-INT: D e intervalli di tutti i bracci di S6 identici a results/sonda/S6/D.json (1e-12).
Regole: pezzo (Ynuc - Yalt, intervallo appaiato tutto sotto 0), controprova CP-RAND (Yrand - Ynuc tutto sopra 0), uscita di G1
(estremo inferiore di D(Ynuc) > 2,151), A1 (D(Ynuc) + 2 se <= 1,336), A2 per Ynuc (codice di tools/sonda/S9_A.py a2 con il braccio come argomento).
Uscite: results/costruzione/C1/D.json, per_measure.csv, A2.json. Uso: .venv/bin/python -B tools/sonda/C1_D.py"""
import os, sys, json, numpy as np, pandas as pd
from scipy import stats
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools"); sys.path.insert(0, "tools/sonda")
import S3c_D as SC, S6_D as S6
RES = "results/costruzione/C1"; T7 = f"{RES}/area_values.csv"; NEWC = ("Ynuc", "Yrand"); SOGLIA, USCITA = 1.336, 2.151
N = 5; F = float(np.sqrt(N / (N - 1)) * stats.t.ppf(0.975, N - 1) / stats.norm.ppf(0.975))


def a2(data, arm, idx):
    rows, bs = [], []
    for A in SC.TIS:
        X = data[A]["X"]; hh = data[A]["h"]; qT = SC.q_paired(X["T"], X["V"], hh); qa = SC.q_paired(X[arm], X["V"], hh)
        bs.append(SC.ssqrt(SC.q_paired(X[arm][idx[A]], X["V"][idx[A]], hh)))
        for j, m in enumerate(data[A]["meas"]): rows.append(dict(A=A, measure=m, T_d=float(SC.ssqrt(qT[j])), arm_d=float(SC.ssqrt(qa[j]))))
    P = pd.DataFrame(rows); bs = np.concatenate(bs, axis=1); Tmax = float(P.T_d.max()); P["se"] = F * bs.std(axis=0, ddof=1)
    P["class"] = np.where(P.arm_d - 2 * P.se > Tmax, "oltre", np.where(P.arm_d + 2 * P.se <= Tmax, "dentro", "indeterminata"))
    cnt = int((P.arm_d > Tmax).sum()); cb = (bs > Tmax).sum(axis=1)
    return dict(arm=arm, T_max=Tmax, A2=cnt, A2_se=float(F * cb.std(ddof=1)), classes=P["class"].value_counts().to_dict()), P


if __name__ == "__main__":
    data, drop, Vs = SC.load(S6.T3, S6.H3); p4 = S6.add(data, pd.read_csv(S6.T4), S6.OLD); p6 = S6.add(data, pd.read_csv(S6.T6), S6.NEW)
    pc = S6.add(data, pd.read_csv(T7), NEWC); assert pc == list(NEWC), pc
    r3 = json.load(open(S6.REF3)); r6 = json.load(open("results/sonda/S6/D.json")); meth = r3["COV"]["method"]; f = r3["f"]; fac = 1.0 if meth == "i" else f
    arms = list(SC.ARMS) + p4 + p6 + pc; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)
    res = {"rule": "docs/costruzione/REGOLA_C1.md", "method": meth, "f": f, "arms": arms, "by": {}}; dev = []
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, arms, ts).items()}; Dbs = SC.D_of(data, arms, ts, idx)
        ci = {k: SC.intervals(Dobs[k], Dbs[k], f)[0 if meth == "i" else 1] for k in arms}
        for k in list(SC.ARMS) + p4 + p6:
            dev.append(abs(Dobs[k] - r6["by"][g]["D"][k])); dev += [abs(u - v) for u, v in zip(ci[k], r6["by"][g]["D_ci"][k])]
        def diff(a, b):
            d = Dobs[a] - Dobs[b]; lo, hi = np.percentile(Dbs[a] - Dbs[b], [2.5, 97.5]); w = fac * (hi - lo) / 2
            return {"a": a, "b": b, "delta": float(d), "w": float(w), "lo": float(d - w), "hi": float(d + w)}
        dd = {"Ynuc-Yalt": diff("Ynuc", "Yalt"), "Yrand-Ynuc": diff("Yrand", "Ynuc"), "Yrand-Yalt": diff("Yrand", "Yalt"), "Ynuc-T": diff("Ynuc", "T")}
        comps = [SC.compare(Dobs, Dbs, a, b, fac) for a, b in (("Ynuc", "Yalt"), ("Ynuc", "T"), ("Ynuc", "B"), ("Yrand", "Ynuc"))]
        res["by"][g] = {"D": {k: Dobs[k] for k in ("T", "B", "Y", "Yalt", "YH1", "Yshuf", "Ynuc", "Yrand")},
                        "D_ci": {k: list(map(float, ci[k])) for k in ("T", "B", "Y", "Yalt", "Ynuc", "Yrand")},
                        "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in ("B", "Yalt", "Ynuc", "Yrand")}, "diff": dd, "compare_delta1": comps}
    ts = res["by"]["tumour+stroma"]; v, se = ts["D"]["Ynuc"], ts["D_se"]["Ynuc"]
    res["G-INT"] = {"max_dev": float(max(dev)), "pass": bool(max(dev) <= 1e-12)}
    res["piece_enters"] = bool(ts["diff"]["Ynuc-Yalt"]["hi"] < 0)
    res["CP-RAND_pass"] = bool(ts["diff"]["Yrand-Ynuc"]["lo"] > 0)
    res["G1_exit_close"] = bool(ts["D_ci"]["Ynuc"][0] > USCITA)
    res["A1"] = {"valore": v, "se": se, "esito": "regge" if v + 2 * se <= SOGLIA else ("non regge" if v - 2 * se > SOGLIA else "incerta")}
    per = []
    for A in SC.TIS:
        for a in ("Yalt", "Ynuc", "Yrand"):
            q = SC.q_paired(data[A]["X"][a], data[A]["X"]["V"], data[A]["h"])
            for j, m in enumerate(data[A]["meas"]): per.append(dict(A=A, measure=m, arm=a, q=float(q[j]), d=float(SC.ssqrt(q[j])), arm_mean=float(data[A]["X"][a][:, j].mean()), V_mean=float(data[A]["X"]["V"][:, j].mean())))
    pd.DataFrame(per).to_csv(f"{RES}/per_measure.csv", index=False)
    o2, P2 = a2(data, "Ynuc", {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); P2.to_csv(f"{RES}/A2_voices.csv", index=False)
    res["A2"] = o2; json.dump(res, open(f"{RES}/D.json", "w"), indent=1)
    print(json.dumps({"D": ts["D"], "ci": ts["D_ci"], "diff": ts["diff"], "piece": res["piece_enters"], "CP": res["CP-RAND_pass"], "exit": res["G1_exit_close"],
                      "A1": res["A1"], "A2": o2, "G-INT": res["G-INT"]}, indent=1))
