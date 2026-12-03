"""tools/costruzione/C8_D.py - costruzione 8, esiti (docs/costruzione/REGOLA_C8.md, «Regole di esito» 1-4) con il metro congelato invariato,
riusando tools/costruzione/C7_D.py (load_tissue, evaluate, paired, voice: S3c_D, S6_D.add, S9_A.F = 1,584, B = 2000, seme 20261123, h
congelati). Stessi indici bootstrap per tutti i bracci e tutte le voci. Bracci: polmone Yreg, Yreg_half, Vreg; colon Yreg, Vreg.
CP-REAL: differenza appaiata Vreg - V dei valori grezzi di M-5 (media delle 5 aree dello stroma), stessa formula di C7_D.paired.
Descrittive: dose, quote dello scarto spiegate, D e voci di Ysub contro Vreg al posto di V.
--dry: identita' bit per bit della prova a vuoto (Yreg0 contro Ysub con C7_common.ident; Vreg0 contro V: file della catena e misure).
--selftest: regole su numeri sintetici con esiti noti.
Uso: .venv/bin/python -B tools/costruzione/C8_D.py [--dry | --selftest]"""
import os, sys, json, copy, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import C8_common as C8, C7_common as C7, C7_D as D7
import numpy as np, pandas as pd
SC, F, DELTA, G = D7.SC, D7.F, D7.DELTA, D7.G
ARMS_T = {"lung": ["Yreg", "Yreg_half", "Vreg"], "colon": ["Yreg", "Vreg"]}
VMEAS = {"lung": f"{C8.M}/CF_run/measures/V", "colon": f"{C8.M}/CG_run/measures/V"}

def cp_real(data, arm="Vreg", m="M-5", A="stroma"):
    idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB); X = data[A]["X"]; j = data[A]["meas"].index(m)
    xa, xb = X[arm][:, j], X["V"][:, j]
    p = D7.paired(xa.mean(), xb.mean(), xa[idx[A]].mean(1), xb[idx[A]].mean(1))
    return dict(A=A, measure=m, arm_mean=float(xa.mean()), V_mean=float(xb.mean()), Ysub_mean=float(X["Ysub"][:, j].mean()), **p)

def ysub_vs_vreg(data):
    """descrittiva: Ysub misurato contro Vreg come vero (D sul gruppo tumore + stroma e |s| delle voci)."""
    d2 = copy.deepcopy(data)
    for A in SC.TIS: d2[A]["X"]["V"] = d2[A]["X"]["Vreg"]
    Dv = float(SC.D_of(d2, ["Ysub"], SC.GROUPS[G])["Ysub"]); Do = float(SC.D_of(data, ["Ysub"], SC.GROUPS[G])["Ysub"]); vo = []
    for A in SC.TIS:
        X = data[A]["X"]; h = data[A]["h"]
        s_old = SC.ssqrt(SC.q_paired(X["Ysub"], X["V"], h)); s_new = SC.ssqrt(SC.q_paired(X["Ysub"], X["Vreg"], h))
        for j, m in enumerate(data[A]["meas"]): vo.append(dict(A=A, measure=m, abs_s_vs_V=float(abs(s_old[j])), abs_s_vs_Vreg=float(abs(s_new[j]))))
    return dict(D_Ysub_vs_V=Do, D_Ysub_vs_Vreg=Dv, voices=vo)

def rules(R, V, CP):
    o = {}
    a = D7.voice(V, "lung", "stroma", "M-5", "Yreg"); a2 = D7.voice(V, "colon", "stroma", "M-5", "Yreg")
    o["1a_lung_M5_stroma_drops"] = bool(a.absdiff_hi < 0)
    o["1a2_colon_M5_stroma_not_worse_beyond_margin"] = bool(not (a2.absdiff_lo > DELTA))
    o["1b_D_not_worse"] = {t: bool(R[t]["by"][G]["diff"]["Yreg-Ysub"]["hi"] < DELTA) for t in ("lung", "colon")}
    items = []
    for t in ("lung", "colon"):
        for _, v in V[(V.tissue == t) & (V.arm == "Yreg")].iterrows():
            st = "worse_beyond_margin" if v.absdiff_lo > DELTA else ("straddle" if v.absdiff_lo <= DELTA <= v.absdiff_hi else "not_worse")
            items.append(dict(tissue=t, A=v.A, measure=v.measure, lo=float(v.absdiff_lo), hi=float(v.absdiff_hi), status=st))
    o["1c_items"] = items; o["1c_no_voice_worse"] = not any(x["status"] == "worse_beyond_margin" for x in items)
    o["1c_straddle_declared"] = [f"{x['tissue']} {x['A']} {x['measure']}" for x in items if x["status"] == "straddle"]
    o["2_cp_real_lung"] = bool(CP["lung"]["lo"] > 0); o["2_cp_real_colon_descriptive"] = CP["colon"]
    o["1d"] = o["2_cp_real_lung"]
    o["Yreg_entra"] = bool(o["1a_lung_M5_stroma_drops"] and o["1a2_colon_M5_stroma_not_worse_beyond_margin"] and all(o["1b_D_not_worse"].values())
                           and o["1c_no_voice_worse"] and o["1d"])
    o["simulatore"] = "Yreg" if o["Yreg_entra"] else "Ysub"
    vy = D7.voice(V, "lung", "stroma", "M-5", "Yreg"); vh = D7.voice(V, "lung", "stroma", "M-5", "Yreg_half")
    o["3_dose_lung"] = dict(Ysub=float(vy.Ysub_mean), Yreg_half=float(vh.arm_mean), Yreg=float(vy.arm_mean),
                            monotone=bool(vy.Ysub_mean > vh.arm_mean > vy.arm_mean))
    fr = {}
    for t in ("lung", "colon"):
        v = D7.voice(V, t, "stroma", "M-5", "Yreg"); gap = float(v.Ysub_mean - v.V_mean)
        fr[t] = dict(gap_Ysub_minus_V=gap, sim_side=float((v.Ysub_mean - v.arm_mean) / gap), real_side=float((CP[t]["arm_mean"] - CP[t]["V_mean"]) / gap))
    o["4_fraction_of_gap"] = fr
    return o

def selftest():
    def mk(case):
        R = {t: {"by": {G: {"diff": {"Yreg-Ysub": {"lo": -0.5, "hi": 0.5 if not (case == "B" and t == "colon") else 1.4}}}}} for t in ("lung", "colon")}
        rows = []
        for t in ("lung", "colon"):
            for A in SC.TIS:
                for m in ("M-1", "M-2", "M-3", "M-4", "M-5", "M-6"):
                    for arm in ARMS_T[t]:
                        lo, hi = -0.3, 0.3
                        if (t, A, m, arm) == ("lung", "stroma", "M-5", "Yreg"): lo, hi = -2.0, -0.6
                        if case == "B" and (t, A, m, arm) == ("lung", "tumour", "M-1", "Yreg"): lo, hi = 1.2, 1.8
                        if case == "B" and (t, A, m, arm) == ("colon", "stroma", "M-2", "Yreg"): lo, hi = 0.7, 1.3
                        mean = {"Yreg": 0.65, "Yreg_half": 0.75, "Vreg": 0.70}[arm] if case == "A" else {"Yreg": 0.75, "Yreg_half": 0.65, "Vreg": 0.6}[arm]
                        rows.append(dict(tissue=t, A=A, measure=m, arm=arm, absdiff_lo=lo, absdiff_hi=hi, arm_mean=mean, Ysub_mean=0.84, V_mean=0.567))
        CP = {t: dict(lo=0.05 if case == "A" else -0.02, arm_mean=0.70, V_mean=0.567) for t in ("lung", "colon")}
        return R, pd.DataFrame(rows), CP
    a = rules(*mk("A")); b = rules(*mk("B"))
    chk = {"A_entra": a["Yreg_entra"] is True, "A_dose": a["3_dose_lung"]["monotone"] is True, "A_no_straddle": a["1c_straddle_declared"] == [],
           "A_frac_sim": abs(a["4_fraction_of_gap"]["lung"]["sim_side"] - (0.84 - 0.65) / (0.84 - 0.567)) < 1e-12,
           "B_not_entra": b["Yreg_entra"] is False, "B_colon_D_fails": b["1b_D_not_worse"]["colon"] is False, "B_c_fails": b["1c_no_voice_worse"] is False,
           "B_straddle": b["1c_straddle_declared"] == ["colon stroma M-2"], "B_cp_fails": b["1d"] is False, "B_dose": b["3_dose_lung"]["monotone"] is False}
    return {k: bool(v) for k, v in chk.items()}

def ident_v(t, arm, units):
    out = []
    for i in units:
        s, d = f"{C8.VDIR[t]}/{C8.vname(t, i)}", C8.run_dir(t, arm, i); u = {"unit": C7.label(t, i), "files": {}}
        for f in C7.CHAIN_FILES:
            if f.endswith(".log") or f == "chain_times.tsv": continue
            if not os.path.exists(f"{d}/{f}"): u["files"][f] = "missing"; continue
            if C7.md5(f"{s}/{f}") == C7.md5(f"{d}/{f}"): u["files"][f] = "identical"; continue
            if f.endswith(".json"):
                ja, jb = json.load(open(f"{s}/{f}")), json.load(open(f"{d}/{f}"))
                dk, mx = C7._cmp_json(ja, jb, C7.TIMING)
                dk = [k for k in dk if not (isinstance(ja.get(k), float) and isinstance(jb.get(k), float) and ja[k] != ja[k] and jb[k] != jb[k])]   # NaN = NaN
                u["files"][f] = "identical_except_timing" if not dk else f"diff {dk}"
            else: u["files"][f] = "different"
        ma = json.load(open(f"{VMEAS[t]}/{C7.label(t, i)}.json")); mb = json.load(open(f"{C8.ROOT}/{t}/measures/{arm}/{C7.label(t, i)}.json")); rows = []
        for ra in ma:
            rb = [r for r in mb if r["labels"] == ra["labels"]]; dk, mx = C7._cmp_json(ra, rb[0], C7.TIMING + ("arm", "set", "k"))
            rows.append(dict(labels=ra["labels"], different_keys=dk, M_bit_identical=all(rb[0][m] == ra[m] for m in D7.MS)))
        u["measures"] = rows
        u["identical"] = all(v in ("identical", "identical_except_timing") for v in u["files"].values()) and all(not r["different_keys"] for r in rows)
        out.append(u)
    return {"tissue": t, "arm": arm, "units": out, "identical": all(u["identical"] for u in out)}

if __name__ == "__main__":
    C7.check_layout(); ap = argparse.ArgumentParser(); ap.add_argument("--dry", action="store_true"); ap.add_argument("--selftest", action="store_true"); o = ap.parse_args()
    st = selftest()
    if o.selftest: print("RULES_SELFTEST", "PASS" if all(st.values()) else "FAIL", st); sys.exit(0 if all(st.values()) else 1)
    assert all(st.values()), st
    if o.dry:
        res = {t: {"Yreg0_vs_Ysub": C7.ident(t, "Yreg0", [5]), "Vreg0_vs_V": ident_v(t, "Vreg0", [5])} for t in ("lung", "colon")}
        res["pass"] = all(res[t][k]["identical"] for t in ("lung", "colon") for k in ("Yreg0_vs_Ysub", "Vreg0_vs_V"))
        C7.dump(res, f"{C8.RES}/dry_ident.json"); print("DRY_IDENT", res["pass"], {t: {k: res[t][k]["identical"] for k in res[t]} for t in ("lung", "colon")}); sys.exit(0 if res["pass"] else 1)
    R, Vs, As, CP, YV = {}, [], [], {}, {}
    for t in ("lung", "colon"):
        data, drop, info = D7.load_tissue(t, f"{C8.RES}/area_values_{t}.csv", ARMS_T[t], False)
        by, gint, V, A = D7.evaluate(t, data, ARMS_T[t], (("Yreg_half", "Yreg"),))
        R[t] = {"by": by, "G-INT": gint, **info}; Vs.append(V); As.append(A); CP[t] = cp_real(data); YV[t] = ysub_vs_vreg(data)
    V = pd.concat(Vs, ignore_index=True); A = pd.concat(As, ignore_index=True)
    rows = [dict(tissue=t, group=g, arm=a, D=b["D"][a], D_se=b["D_se"][a], ci_lo=b["ci_ii"][a][0], ci_hi=b["ci_ii"][a][1])
            for t in R for g, b in R[t]["by"].items() for a in ["Ysub"] + ARMS_T[t]]
    Dd = [dict(tissue=t, group=g, pair=k, **{x: v[x] for x in ("delta", "w", "lo", "hi")}, outcome_delta1=v["compare"]["outcome"])
          for t in R for g, b in R[t]["by"].items() for k, v in b["diff"].items()]
    pd.DataFrame(rows).to_csv(C7.out(f"{C8.RES}/D_arms.csv"), index=False); pd.DataFrame(Dd).to_csv(C7.out(f"{C8.RES}/D_diff.csv"), index=False)
    V.to_csv(C7.out(f"{C8.RES}/voices_diff.csv"), index=False); A.to_csv(C7.out(f"{C8.RES}/area_diff.csv"), index=False)
    pd.DataFrame([dict(tissue=t, **CP[t]) for t in CP]).to_csv(C7.out(f"{C8.RES}/cp_real.csv"), index=False)
    out = {"rule": "docs/costruzione/REGOLA_C8.md", "metro": "tools/sonda/S3c_D.py (congelato) via tools/costruzione/C7_D.py", "f": F, "B_boot": SC.NB,
           "seed": SC.SEED, "delta": DELTA, "arms": ARMS_T, "rules_selftest": st,
           "gates": {t: {"G-INT": R[t]["G-INT"], "G-TAB": R[t]["G-TAB"]} for t in R}, "drop_M4": {t: R[t]["drop_M4"] for t in R},
           "cp_real": CP, "ysub_vs_vreg": YV, "esiti": rules(R, V, CP)}
    C7.dump(out, f"{C8.RES}/esiti.json")
    e = out["esiti"]; print(json.dumps({"gates": out["gates"], "Yreg_entra": e["Yreg_entra"], "1a": e["1a_lung_M5_stroma_drops"], "1a2": e["1a2_colon_M5_stroma_not_worse_beyond_margin"],
                                        "1b": e["1b_D_not_worse"], "1c": e["1c_no_voice_worse"], "straddle": e["1c_straddle_declared"], "1d": e["1d"],
                                        "dose": e["3_dose_lung"], "frac": e["4_fraction_of_gap"]}, default=float))
