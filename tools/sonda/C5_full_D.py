"""tools/sonda/C5_full_D.py - costruzione 5, parte 2 (docs/costruzione/REGOLA_C5.md, F2 e F4).
  d       F2: D con il codice di tools/sonda/C3_D.py (main copiato riga per riga; funzioni di S3c_D, S6_D, C1_D invariate, stessi indici bootstrap,
          seme 20261123, B = 2000, metodo di S3c): bracci di C1, C2 e S6 dalle loro tabelle, Ysub dalla tabella rigenerata ($C5F_RES/area_values.csv),
          Ysp e Yden da results/costruzione/C3/area_values.csv (non rifatti: servono solo alle differenze che C3 riporta). A2 con C1_D.a2 come C3.
          Cancello G-FULL F2: tutto D.json (D, intervalli, se, differenze, A1, A2), per_measure.csv e A2_voices.csv = results/costruzione/C3 (<= 1e-12).
  a4 U|C  F4: A4 per catena con il codice di tools/sonda/S9_A.py a4 (copiato; funzioni di S3c_D invariate, stessi indici, metodo (ii), f = S9_A.F):
          tabella di S9 (V, T, B, P; A4_<X>.json di S9 per tabella e h) piu' le righe Ysub della catena X ($C5F_RES/area_values_<X>_Ysub.csv).
          e_X(Ysub) = D_X(Ysub) - (D_X(T) + 1); se = f x sd bootstrap di D_X(Ysub) - D_X(T); esito di S9 (regge se e + 2 se <= 0, non regge se
          e - 2 se > 0, altrimenti incerta). Cancello G-FULL F4: tutte le voci di A4_<X>.json di S9 ricalcolate (tetto, pavimento, ...) <= 1e-12.
Uscite in $C5F_RES: D.json, per_measure.csv, A2_voices.csv, A4_U.json, A4_C.json. Stampa solo i cancelli.
Uso: .venv/bin/python -B tools/sonda/C5_full_D.py d | a4 <U|C>"""
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C5_full_common as F
os.chdir(F.REPO); sys.path.insert(0, "tools"); sys.path.insert(0, "tools/sonda")
import S3c_D as SC, S6_D as S6, C1_D as C1D, C3_D as C3D, S9_A as S9
RES = F.RES; C3R = "results/costruzione/C3"

def cmd_d():
    T7, T8 = C3D.T7, C3D.T8; OLDC, NEWC, SOGLIA, USCITA, Fc = C3D.OLDC, C3D.NEWC, C3D.SOGLIA, C3D.USCITA, C3D.F
    t9 = pd.concat([pd.read_csv(f"{RES}/area_values.csv"), (lambda o: o[o.arm.isin(["Ysp", "Yden"])])(pd.read_csv(f"{C3R}/area_values.csv"))], ignore_index=True)
    assert (t9.arm == "Ysub").sum() == 10 and t9.arm.nunique() == 3
    # --- da qui come C3_D.py main, con T9 = t9 e RES = $C5F_RES ---
    data, drop, Vs = SC.load(S6.T3, S6.H3); p4 = S6.add(data, pd.read_csv(S6.T4), S6.OLD); p6 = S6.add(data, pd.read_csv(S6.T6), S6.NEW)
    p7 = S6.add(data, pd.read_csv(T7), ("Ynuc", "Yrand")); p8 = S6.add(data, pd.read_csv(T8), OLDC); pc = S6.add(data, t9, NEWC); assert pc == list(NEWC), pc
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
                        "D_se": {k: float(Fc * np.std(Dbs[k], ddof=1)) for k in ("Ynuc",) + NEWC}, "diff": {f"{a}-{b}": diff(a, b) for a, b in pairs}}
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
    P1 = pd.DataFrame(per); P1.to_csv(f"{RES}/per_measure.csv", index=False)
    o2, P2 = C1D.a2(data, arm, {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); P2.to_csv(f"{RES}/A2_voices.csv", index=False)
    res["A2"] = o2
    # --- fine della copia; A1 del check completo e' D(Ysub) (REGOLA_C5, F2 e F5), qualunque sia il simulatore delle regole di C3 ---
    res["A1_Ysub"] = {"valore": ts["D"]["Ysub"], "se": ts["D_se"]["Ysub"]}
    o2s, P2s = C1D.a2(data, "Ysub", {A: SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)[A] for A in SC.TIS}); res["A2_Ysub"] = o2s
    ref = json.load(open(f"{C3R}/D.json")); md, bad = F.maxdiff(json.loads(json.dumps({k: res[k] for k in ref}, default=float)), ref)
    p_ref = pd.read_csv(f"{C3R}/per_measure.csv"); a_ref = pd.read_csv(f"{C3R}/A2_voices.csv"); P1 = pd.read_csv(f"{RES}/per_measure.csv"); P2 = pd.read_csv(f"{RES}/A2_voices.csv")
    num = lambda X: X.select_dtypes("number"); txt = lambda X: X.select_dtypes(exclude="number")
    pm = float((num(P1) - num(p_ref)).abs().max().max()); am = float((num(P2) - num(a_ref)).abs().max().max())
    g = {"D_json_maxdiff": md, "D_json_other": bad, "per_measure_maxdiff": pm, "per_measure_text_equal": bool(txt(P1).equals(txt(p_ref))),
         "A2_voices_maxdiff": am, "A2_voices_text_equal": bool(txt(P2).equals(txt(a_ref))), "simulator_C3": ref["simulator"], "simulator_now": arm,
         "G-INT_pass": res["G-INT"]["pass"]}
    g["pass"] = bool(md <= 1e-12 and not bad and pm <= 1e-12 and am <= 1e-12 and g["per_measure_text_equal"] and g["A2_voices_text_equal"] and arm == ref["simulator"])
    res["G-FULL"] = g; res["rule_C5"] = "docs/costruzione/REGOLA_C5.md (F2)"; res["table_Ysub"] = f"{RES}/area_values.csv"
    F.dump(res, f"{RES}/D.json"); print(json.dumps({"F2 G-FULL": {k: v for k, v in g.items()}}))

def cmd_a4(X):
    ref = json.load(open(f"results/sonda/S9/A4_{X}.json")); table, h = ref["table"], ref["h"]; ysub = pd.read_csv(f"{RES}/area_values_{X}_Ysub.csv")
    # --- come S9_A.a4, con Ysub aggiunto (S6_D.add) ---
    data, drop, Vs = SC.load(table, h); pres = S6.add(data, ysub, ("Ysub",)); assert pres == ["Ysub"]
    idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB); Fs = S9.F; ARMS = list(SC.ARMS) + ["Ysub"]
    res = {"chain": X, "table": table, "h": h, "f": Fs, "M4_dropped": drop, "V_M4_mean": Vs, "table_Ysub": f"{RES}/area_values_{X}_Ysub.csv"}
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, ARMS, ts).items()}; Dbs = SC.D_of(data, ARMS, ts, idx)
        r = {"D": Dobs, "D_se": {k: float(Fs * np.std(Dbs[k], ddof=1)) for k in ARMS}, "ci": {k: SC.intervals(Dobs[k], Dbs[k], Fs)[1] for k in ARMS},
             "comp": {f"{a}-{b}": SC.compare(Dobs, Dbs, a, b, Fs) for a, b in (("B", "T"), ("P", "T"), ("B0", "B1"), ("P", "B"))}}
        if g == "tumour+stroma":
            e = Dobs["B"] - (Dobs["T"] + 1.0); se = float(Fs * np.std(Dbs["B"] - Dbs["T"], ddof=1)); c = r["comp"]
            r.update(e=e, e_se=se, esito=S9.esito_basso(e, se, 0.0), tetto=Dobs["T"], pavimento=Dobs["B"], soglia=Dobs["T"] + 1.0,
                     CP_chain_pass=c["B-T"]["outcome"] == "different", C4_pass=c["P-T"]["outcome"] == "different" and c["P-T"]["better"] == "T",
                     C5_pass=c["B0-B1"]["outcome"] != "different")
            eY = Dobs["Ysub"] - (Dobs["T"] + 1.0); seY = float(Fs * np.std(Dbs["Ysub"] - Dbs["T"], ddof=1))
            r["Ysub"] = dict(e=eY, e_se=seY, esito=S9.esito_basso(eY, seY, 0.0), D=Dobs["Ysub"], D_se=r["D_se"]["Ysub"], ci=r["ci"]["Ysub"], soglia=Dobs["T"] + 1.0)
        res[g] = r
    # --- cancello: tutte le voci di S9 ricalcolate (senza Ysub) ---
    strip = lambda r: {k: ({kk: vv for kk, vv in v.items() if kk != "Ysub"} if isinstance(v, dict) and k in ("D", "D_se", "ci") else v) for k, v in r.items() if k != "Ysub"}
    mine = json.loads(json.dumps({k: (strip(res[k]) if k in SC.GROUPS else res[k]) for k in ref}, default=float)); md, bad = F.maxdiff(mine, ref)
    ts = res["tumour+stroma"]; rt = ref["tumour+stroma"]
    g = {"maxdiff_all_S9_fields": md, "other": bad, "tetto_diff": abs(ts["tetto"] - rt["tetto"]), "pavimento_diff": abs(ts["pavimento"] - rt["pavimento"]),
         "e_B_diff": abs(ts["e"] - rt["e"]), "e_se_B_diff": abs(ts["e_se"] - rt["e_se"])}
    g["pass"] = bool(md <= 1e-12 and not bad); res["G-FULL"] = g; res["rule_C5"] = "docs/costruzione/REGOLA_C5.md (F4)"
    F.dump(res, f"{RES}/A4_{X}.json"); print(json.dumps({f"F4 {X} G-FULL": g}))

if __name__ == "__main__":
    c = sys.argv[1]
    if c == "d": cmd_d()
    elif c == "a4": cmd_a4(sys.argv[2])
