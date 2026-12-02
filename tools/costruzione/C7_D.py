"""tools/costruzione/C7_D.py - costruzione 7, esiti (docs/costruzione/REGOLA_C6.md, «Bracci», «Regole di esito» 1-4) con il metro congelato
invariato: S3c_D.load / D_of / q_paired / ssqrt / boot_idx / compare (stimatore appaiato, B = 2000, seme 20261123, metodo (ii)), S6_D.add
(bracci in piu'), S9_A.F (f = 1,584). h CONGELATO della conferma (results/conferma/h_L.csv) e della generalita' (results/generalita/h_L.csv),
mai ricalcolato; V, T, P, B dalle tabelle congelate area_values_L_VTPB.csv, Ysub da area_values_L.csv (come CF_D.py, CG_D.py).
Stessi indici bootstrap per tutti i bracci e per tutte le voci (SC.boot_idx(default_rng(SC.SEED), SC.NB), come CF_D.chain e CG_D.compute).
Differenza appaiata (formula di C1_D/C3_D diff e di SC.compare): d = x(a) - x(b), w = f x meta' dell'intervallo percentile al 95 % della
differenza bootstrap, intervallo [d - w, d + w]. Per D: x = D(braccio) sul gruppo tumore + stroma; per le voci: x = |s|, s = ssqrt(q_paired)
della voce (S3c_D.per_measure, CG_D voices), distanza dal vero in unita' h.
Cancelli interni: G-INT (D di T, B, P, B0, B1, Ysub ricalcolati = D_conferma.json / D_generalita.json, 1e-12), G-TAB (righe Ysub della tabella
congelata = JSON delle misure Ysub, uguaglianza esatta di M1...M6; tabella letta con float_precision = round_trip, perche' il lettore
predefinito di pandas sbaglia l'ultima cifra binaria in 12 + 28 valori, scarto relativo <= 1,5e-16; il metro resta con la lettura predefinita).
--dry: braccio Ycopy (stub di copia) sulle sole aree misurate; le altre aree del braccio sono le righe di Ysub (dichiarato: riempimento),
cosi' ogni differenza deve essere 0 esatto; mutanti sintetici del codice (Ymut_V = V, Ymut_m5 = Ysub con stroma M-5 = V) e regole 1-4 con tutti
i ruoli assegnati a Ycopy (esiti attesi noti).
Test della logica delle regole su numeri sintetici (rules_selftest, eseguito a ogni avvio): --selftest.
Uso: .venv/bin/python -B tools/costruzione/C7_D.py [--dry] [--selftest] [--arms Ysf,Ysf_tr,Ysf_half,Ybg]   (tabelle <C7_RES>/area_values_<tessuto>.csv
     scritte da C7_run.sh con tools/sonda/S3_table.py; uscite in <C7_RES>: esiti.json, D_arms.csv, D_diff.csv, voices_diff.csv, area_diff.csv)"""
import os, sys, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C7_common as C7
os.chdir(C7.REPO); sys.path.insert(0, f"{C7.REPO}/tools"); sys.path.insert(0, f"{C7.REPO}/tools/sonda")
import numpy as np, pandas as pd
import S3c_D as SC, S6_D as S6, S9_A as S9
F = S9.F; DELTA = 1.0; G = "tumour+stroma"; MS = ("M1", "M2", "M3", "M4", "M5", "M6")
RULES = {
 "1": "Pezzo (livello: pezzo). Ysf entra nel simulatore se valgono tutte: (a) nello stroma la distanza della voce M-5 dal vero, in unità h, scende: intervallo di |s(Ysf)| − |s(Ysub)| tutto sotto 0 in entrambi i tessuti; (b) D non peggiora oltre il margine: estremo superiore di D(Ysf) − D(Ysub) sotto δ = 1 h in entrambi i tessuti; (c) nessuna delle voci M-3 e M-4 (stroma e tumore, 8 voci) peggiora oltre il margine: intervallo di |s(Ysf)| − |s(Ysub)| tutto sopra 1 h. Se (c) è a cavallo per una voce, si dichiara. Se non entra, il simulatore resta Ysub: è il primo colpo isolato sull'ipotesi dello spostamento.",
 "2": "Generalità (Luca, punto 3). D(Ysf_tr) − D(Ysf): intervallo tutto dentro (−1; 1) h in entrambi i tessuti = si trasferisce, un preset unico di spostamento basta; tutto fuori in un tessuto = specifico del tessuto; a cavallo = indeterminato, dichiarato.",
 "3": "Controprova CP-BG. Se Ybg da solo abbassa la voce M-5 dello stroma (intervallo come in 1a tutto sotto 0), il guadagno non è dello spostamento: la regola 1 si legge con la voce rinominata.",
 "4": "Dose (descrittiva). M-5 dello stroma in ordine Ysub > Ysf_half > Ysf in entrambi i tessuti; se non è monotona, è un dubbio da spiegare."}

def paired(xa, xb, xa_b, xb_b, fac=F):
    d = float(xa - xb); lo, hi = np.percentile(xa_b - xb_b, [2.5, 97.5]); w = float(fac * (hi - lo) / 2)
    return {"delta": d, "w": w, "lo": d - w, "hi": d + w}

def load_tissue(t, table, arms, dry):
    T = C7.TISSUES[t]; data, drop, Vs = SC.load(f"{T['res']}/area_values_L_VTPB.csv", f"{T['res']}/h_L.csv")
    full = pd.read_csv(f"{T['res']}/area_values_L.csv"); Y = full[full.arm == "Ysub"]
    assert S6.add(data, Y, ("Ysub",)) == ["Ysub"]
    # G-TAB: righe Ysub congelate = JSON delle misure Ysub (labels = tl)
    gt = []; Yr = pd.read_csv(f"{T['res']}/area_values_L.csv", float_precision="round_trip"); Yr = Yr[Yr.arm == "Ysub"]   # lettura esatta solo per G-TAB
    for i in range(10):
        r = [x for x in json.load(open(f"{T['ysub_meas']}/{C7.label(t, i)}.json")) if x["labels"] == "tl"][0]; row = Yr[Yr.unit == C7.label(t, i)]
        assert len(row) == 1, (t, i); gt.append(all(float(row[m].iloc[0]) == float(r[m]) for m in MS))
    U = pd.read_csv(table); U = U[U.arm.isin(arms)].copy(); fill = {}
    if dry:
        rows = [U]
        for a in arms:
            have = set(U[U.arm == a].unit); add = Y[~Y.unit.isin(have)].copy(); add["arm"] = a; rows.append(add)
            fill[a] = {"measured": sorted(have), "filled_from_Ysub": sorted(add.unit)}
        U = pd.concat(rows, ignore_index=True)
    pres = S6.add(data, U, tuple(arms)); assert pres == list(arms), (t, pres, arms)
    return data, drop, {"G-TAB": {"n": len(gt), "pass": bool(all(gt))}, "fill": fill, "drop_M4": drop}

def evaluate(t, data, arms, extra_pairs):
    T = C7.TISSUES[t]; idx = SC.boot_idx(np.random.default_rng(SC.SEED), SC.NB)
    allarms = list(SC.ARMS) + ["Ysub"] + list(arms); by = {}
    for g, ts in SC.GROUPS.items():
        Dobs = {k: float(v) for k, v in SC.D_of(data, allarms, ts).items()}; Dbs = SC.D_of(data, allarms, ts, idx)
        pairs = [(a, "Ysub") for a in arms] + [p for p in extra_pairs if p[0] in arms and p[1] in arms]
        by[g] = {"D": Dobs, "D_se": {k: float(F * np.std(Dbs[k], ddof=1)) for k in allarms},
                 "ci_ii": {k: SC.intervals(Dobs[k], Dbs[k], F)[1] for k in allarms},
                 "diff": {f"{a}-{b}": paired(Dobs[a], Dobs[b], Dbs[a], Dbs[b]) | {"compare": SC.compare(Dobs, Dbs, a, b, F)} for a, b in pairs}}
    # G-INT: D congelati
    J = json.load(open(f"{T['res']}/{T['djson'][0]}")); node = J
    for k in T["djson"][1][:-1]: node = node[k]
    dev = {k: abs(by[G]["D"][k] - float(v)) for k, v in node.items() if k in by[G]["D"]}
    gint = {"compared": sorted(dev), "max_dev": float(max(dev.values())), "pass": bool("Ysub" in dev and max(dev.values()) <= 1e-12)}
    # voci: |s(braccio)| - |s(Ysub)|, stessi indici
    vo = []
    for A in SC.TIS:
        X = data[A]["X"]; h = data[A]["h"]
        sY = SC.ssqrt(SC.q_paired(X["Ysub"], X["V"], h)); sYb = SC.ssqrt(SC.q_paired(X["Ysub"][idx[A]], X["V"][idx[A]], h))
        for a in arms:
            sa = SC.ssqrt(SC.q_paired(X[a], X["V"], h)); sab = SC.ssqrt(SC.q_paired(X[a][idx[A]], X["V"][idx[A]], h))
            for j, m in enumerate(data[A]["meas"]):
                p = paired(abs(sa[j]), abs(sY[j]), np.abs(sab[:, j]), np.abs(sYb[:, j]))
                vo.append(dict(tissue=t, A=A, measure=m, arm=a, s_arm=float(sa[j]), s_Ysub=float(sY[j]), arm_mean=float(X[a][:, j].mean()),
                               Ysub_mean=float(X["Ysub"][:, j].mean()), V_mean=float(X["V"][:, j].mean()), h=float(h[j]), **{f"absdiff_{k}": v for k, v in p.items()}))
    # per area: braccio - Ysub, valori grezzi
    ar = []
    for A in SC.TIS:
        X = data[A]["X"]
        for a in arms:
            for r, k in enumerate(data[A]["areas"]):
                for j, m in enumerate(data[A]["meas"]):
                    ar.append(dict(tissue=t, A=A, area=int(k), measure=m, arm=a, arm_value=float(X[a][r, j]), Ysub_value=float(X["Ysub"][r, j]),
                                   V_value=float(X["V"][r, j]), diff=float(X[a][r, j] - X["Ysub"][r, j])))
    return by, gint, pd.DataFrame(vo), pd.DataFrame(ar)

def voice(V, t, A, m, arm):
    x = V[(V.tissue == t) & (V.A == A) & (V.measure == m) & (V.arm == arm)]
    return None if len(x) == 0 else x.iloc[0]

def rules(R, V, roles):
    """regole 1-4 parola per parola; roles: ruolo (Ysf, Ysf_tr, Ysf_half, Ybg) -> nome del braccio."""
    Ysf, Ytr, Yh, Ybg = roles["Ysf"], roles["Ysf_tr"], roles["Ysf_half"], roles["Ybg"]; tis = list(C7.TISSUES); o = {"roles": roles, "text": RULES}
    a = {t: (lambda v: None if v is None else bool(v.absdiff_hi < 0))(voice(V, t, "stroma", "M-5", Ysf)) for t in tis}
    b = {t: bool(R[t]["by"][G]["diff"][f"{Ysf}-Ysub"]["hi"] < DELTA) for t in tis}
    c_items = []
    for t in tis:
        for A in SC.TIS:
            for m in ("M-3", "M-4"):
                v = voice(V, t, A, m, Ysf)
                if v is None: c_items.append(dict(tissue=t, A=A, measure=m, status="missing (M-4 tolta dal metro: V >= 0,99)")); continue
                st = "worse_beyond_margin" if v.absdiff_lo > DELTA else ("straddle" if v.absdiff_lo <= DELTA <= v.absdiff_hi else "not_worse")
                c_items.append(dict(tissue=t, A=A, measure=m, lo=float(v.absdiff_lo), hi=float(v.absdiff_hi), status=st))
    c = not any(x["status"] == "worse_beyond_margin" for x in c_items)
    o["1"] = {"a": a, "a_all": bool(all(x is True for x in a.values())), "b": b, "b_all": bool(all(b.values())), "c_items": c_items, "c": bool(c),
              "c_straddle_declared": [f"{x['tissue']} {x['A']} {x['measure']}" for x in c_items if x["status"] == "straddle"],
              "c_missing": [f"{x['tissue']} {x['A']} {x['measure']}" for x in c_items if x["status"].startswith("missing")]}
    o["1"]["Ysf_entra"] = bool(o["1"]["a_all"] and o["1"]["b_all"] and c)
    o["1"]["simulatore"] = "Ysf" if o["1"]["Ysf_entra"] else "Ysub"
    r2 = {}
    for t in tis:
        d = R[t]["by"][G]["diff"].get(f"{Ytr}-{Ysf}")
        if d is None: r2[t] = {"status": "missing"}; continue
        st = "inside" if (d["lo"] > -DELTA and d["hi"] < DELTA) else ("outside" if (d["hi"] <= -DELTA or d["lo"] >= DELTA) else "straddle")
        r2[t] = {"lo": d["lo"], "hi": d["hi"], "status": st}
    sts = [r2[t]["status"] for t in tis]
    o["2"] = {"by_tissue": r2, "esito": "si trasferisce" if all(s == "inside" for s in sts) else
              ("specifico del tessuto: " + ", ".join(t for t in tis if r2[t]["status"] == "outside") if "outside" in sts else "indeterminato")}
    cp = {t: (lambda v: None if v is None else bool(v.absdiff_hi < 0))(voice(V, t, "stroma", "M-5", Ybg)) for t in tis}
    o["3"] = {"by_tissue": cp, "Ybg_abbassa_M5_stroma_entrambi": bool(all(x is True for x in cp.values())),
              "Ybg_abbassa_M5_stroma_almeno_uno": bool(any(x is True for x in cp.values()))}
    o["3"]["regola1_con_voce_rinominata"] = o["3"]["Ybg_abbassa_M5_stroma_entrambi"]
    r4 = {}
    for t in tis:
        val = {k: float(voice(V, t, "stroma", "M-5", arm).arm_mean) for k, arm in (("Ysf_half", Yh), ("Ysf", Ysf))}
        val["Ysub"] = float(voice(V, t, "stroma", "M-5", Ysf).Ysub_mean)
        dist = {k: abs(float(voice(V, t, "stroma", "M-5", arm).s_arm)) for k, arm in (("Ysf_half", Yh), ("Ysf", Ysf))}
        dist["Ysub"] = abs(float(voice(V, t, "stroma", "M-5", Ysf).s_Ysub))
        r4[t] = {"M5_stroma_mean": val, "abs_s": dist, "monotone": bool(val["Ysub"] > val["Ysf_half"] > val["Ysf"])}
    o["4"] = {"by_tissue": r4, "monotone_both": bool(all(r4[t]["monotone"] for t in tis))}
    o["4"]["esito"] = "monotona" if o["4"]["monotone_both"] else "non monotona: dubbio da spiegare"
    return o

def rules_selftest():
    """regole 1-4 su numeri sintetici costruiti a mano (nessun dato): due casi con esiti noti per ogni ramo."""
    def mk(case):
        R, rows = {}, []
        for t in C7.TISSUES:
            d = {"Ysf-Ysub": {"lo": -0.5, "hi": 0.5}, "Ysf_tr-Ysf": {"lo": -0.4, "hi": 0.4}}
            if case == "B" and t == "colon": d["Ysf_tr-Ysf"] = {"lo": 1.2, "hi": 2.0}
            if case == "B" and t == "lung": d["Ysf-Ysub"] = {"lo": 0.5, "hi": 1.5}
            R[t] = {"by": {G: {"diff": d}}}
            for A in SC.TIS:
                for m in ("M-3", "M-4", "M-5"):
                    for arm in ("Ysf", "Ysf_half", "Ybg"):
                        lo, hi = -0.3, 0.3
                        if m == "M-5" and A == "stroma" and arm == "Ysf": lo, hi = -0.9, -0.1
                        if m == "M-5" and A == "stroma" and arm == "Ybg": lo, hi = (-0.5, 0.2) if case == "A" else (-0.6, -0.05)
                        if case == "B" and t == "lung" and A == "tumour" and m == "M-3" and arm == "Ysf": lo, hi = 1.1, 1.6
                        if case == "B" and t == "colon" and A == "stroma" and m == "M-4" and arm == "Ysf": lo, hi = 0.8, 1.3
                        mean = {"Ysf": 0.60, "Ysf_half": 0.70, "Ybg": 0.80}[arm] if case == "A" else {"Ysf": 0.70, "Ysf_half": 0.60, "Ybg": 0.80}[arm]
                        rows.append(dict(tissue=t, A=A, measure=m, arm=arm, absdiff_lo=lo, absdiff_hi=hi, arm_mean=mean, Ysub_mean=0.80, s_arm=1.0, s_Ysub=2.0))
        return R, pd.DataFrame(rows)
    roles = {k: k for k in ("Ysf", "Ysf_tr", "Ysf_half", "Ybg")}
    a = rules(*mk("A"), roles); b = rules(*mk("B"), roles)
    chk = {"A_entra": a["1"]["Ysf_entra"] is True, "A_no_straddle": a["1"]["c_straddle_declared"] == [], "A_r2": a["2"]["esito"] == "si trasferisce",
           "A_r3": a["3"]["regola1_con_voce_rinominata"] is False, "A_r4": a["4"]["monotone_both"] is True,
           "B_b_lung_fails": b["1"]["b"]["lung"] is False, "B_c_fails": b["1"]["c"] is False, "B_not_entra": b["1"]["Ysf_entra"] is False,
           "B_straddle": b["1"]["c_straddle_declared"] == ["colon stroma M-4"], "B_r2": b["2"]["esito"] == "specifico del tessuto: colon",
           "B_r3": b["3"]["regola1_con_voce_rinominata"] is True, "B_r4": b["4"]["esito"].startswith("non monotona")}
    return {k: bool(v) for k, v in chk.items()}

def mutants(t, data):
    """controlli del codice (solo --dry): Ymut_V = V (D = 0, ogni |s| = 0); Ymut_m5 = Ysub con stroma M-5 = V."""
    j = data["stroma"]["meas"].index("M-5")
    for A in SC.TIS:
        data[A]["X"]["Ymut_V"] = data[A]["X"]["V"].copy(); x = data[A]["X"]["Ysub"].copy()
        if A == "stroma": x[:, j] = data[A]["X"]["V"][:, j]
        data[A]["X"]["Ymut_m5"] = x
    by, _, V, _ = evaluate(t, data, ["Ymut_V", "Ymut_m5"], ())
    dV = by[G]["diff"]["Ymut_V-Ysub"]; v1 = V[V.arm == "Ymut_V"]; v2 = V[V.arm == "Ymut_m5"]
    m5 = v2[(v2.A == "stroma") & (v2.measure == "M-5")].iloc[0]; others = v2[~((v2.A == "stroma") & (v2.measure == "M-5"))]
    chk = {"D_Ymut_V_zero": abs(by[G]["D"]["Ymut_V"]) <= 1e-12, "D_diff_eq_minus_DYsub": abs(dV["delta"] + by[G]["D"]["Ysub"]) <= 1e-12,
           "voices_V_eq_minus_absYsub": bool(np.allclose(v1.absdiff_delta, -np.abs(v1.s_Ysub), atol=1e-12, rtol=0)),
           "m5_eq_minus_absYsub_nonzero": bool(abs(m5.absdiff_delta + abs(m5.s_Ysub)) <= 1e-12 and abs(m5.absdiff_delta) > 0),
           "m5_others_zero": bool((others.absdiff_delta.abs() <= 1e-12).all() and (others.absdiff_w.abs() <= 1e-12).all())}
    return {k: bool(v) for k, v in chk.items()}

if __name__ == "__main__":
    C7.check_layout(); ap = argparse.ArgumentParser(); ap.add_argument("--dry", action="store_true")
    ap.add_argument("--arms", default="Ysf,Ysf_tr,Ysf_half,Ybg"); ap.add_argument("--selftest", action="store_true"); o = ap.parse_args()
    st = rules_selftest()
    if o.selftest: print("RULES_SELFTEST", "PASS" if all(st.values()) else "FAIL", st); sys.exit(0 if all(st.values()) else 1)
    assert all(st.values()), st
    arms = ["Ycopy"] if o.dry else o.arms.split(","); R = {}; Vs, As = [], []
    out = {"rule": "docs/costruzione/REGOLA_C6.md", "metro": "tools/sonda/S3c_D.py (congelato)", "f": F, "B_boot": SC.NB, "seed": SC.SEED,
           "interval": "ii", "delta": DELTA, "dry": bool(o.dry), "arms": arms, "tables": {}, "h": {}, "rules_selftest": st}
    for t in C7.TISSUES:
        tab = f"{C7.RES}/area_values_{t}.csv"; out["tables"][t] = tab; out["h"][t] = f"{C7.TISSUES[t]['res']}/h_L.csv"
        data, drop, info = load_tissue(t, tab, arms, o.dry)
        by, gint, V, A = evaluate(t, data, arms, (("Ysf_tr", "Ysf"), ("Ysf_half", "Ysf")))
        R[t] = {"by": by, "G-INT": gint, **info}; Vs.append(V); As.append(A)
        if o.dry: R[t]["mutants"] = mutants(t, data)
    V = pd.concat(Vs, ignore_index=True); A = pd.concat(As, ignore_index=True)
    rows = []
    for t in R:
        for g, b in R[t]["by"].items():
            for a in ["Ysub"] + arms: rows.append(dict(tissue=t, group=g, arm=a, D=b["D"][a], D_se=b["D_se"][a], ci_lo=b["ci_ii"][a][0], ci_hi=b["ci_ii"][a][1]))
    Dd = [dict(tissue=t, group=g, pair=k, **{x: v[x] for x in ("delta", "w", "lo", "hi")}, outcome_delta1=v["compare"]["outcome"])
          for t in R for g, b in R[t]["by"].items() for k, v in b["diff"].items()]
    pd.DataFrame(rows).to_csv(C7.out(f"{C7.RES}/D_arms.csv"), index=False); pd.DataFrame(Dd).to_csv(C7.out(f"{C7.RES}/D_diff.csv"), index=False)
    V.to_csv(C7.out(f"{C7.RES}/voices_diff.csv"), index=False); A.to_csv(C7.out(f"{C7.RES}/area_diff.csv"), index=False)
    out["gates"] = {t: {"G-INT": R[t]["G-INT"], "G-TAB": R[t]["G-TAB"]} for t in R}
    out["by_tissue"] = {t: {"by": R[t]["by"], "drop_M4": R[t]["drop_M4"], "fill": R[t]["fill"]} for t in R}
    if o.dry:
        roles = {k: "Ycopy" for k in ("Ysf", "Ysf_tr", "Ysf_half", "Ybg")}
        # con Ysf_tr = Ysf = Ycopy la differenza della regola 2 e' Ycopy - Ycopy: si aggiunge come coppia esplicita
        for t in R:
            R[t]["by"][G]["diff"]["Ycopy-Ycopy"] = {"delta": 0.0, "w": 0.0, "lo": 0.0, "hi": 0.0}
        rr = rules(R, V, roles)
        exp = {"1a": rr["1"]["a_all"] is False, "1b": rr["1"]["b_all"] is True, "1c": rr["1"]["c"] is True and not rr["1"]["c_straddle_declared"],
               "1_entra": rr["1"]["Ysf_entra"] is False, "2": rr["2"]["esito"] == "si trasferisce", "3": rr["3"]["regola1_con_voce_rinominata"] is False,
               "4": rr["4"]["monotone_both"] is False}
        allzero = bool((V.absdiff_delta.abs().max() == 0) and (V.absdiff_w.abs().max() == 0) and (A["diff"].abs().max() == 0)
                       and all(abs(v[x]) == 0 for t in R for b in R[t]["by"].values() for k, v in b["diff"].items() for x in ("delta", "w")))
        out["dry_check"] = {"all_paired_differences_zero": allzero, "max_abs_voice_diff": float(V.absdiff_delta.abs().max()),
                            "max_abs_voice_w": float(V.absdiff_w.abs().max()), "max_abs_area_diff": float(A["diff"].abs().max()),
                            "max_abs_D_diff": float(max(abs(v["delta"]) for t in R for b in R[t]["by"].values() for v in b["diff"].values())),
                            "mutants": {t: R[t]["mutants"] for t in R}, "rules_expected_with_identity": exp, "rules_identity": rr,
                            "pass": bool(allzero and all(exp.values()) and all(all(R[t]["mutants"].values()) for t in R))}
    else:
        out["esiti"] = rules(R, V, {k: k for k in ("Ysf", "Ysf_tr", "Ysf_half", "Ybg")})
    C7.dump(out, f"{C7.RES}/esiti.json")
    print(json.dumps({"gates": out["gates"], "dry_pass": out.get("dry_check", {}).get("pass")}, default=float))
