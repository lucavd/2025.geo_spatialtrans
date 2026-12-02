"""tools/costruzione/C7_recipe_summary.py - costruzione 7, binario Ricetta: tabella per tessera, mediane per sezione con il bootstrap di S2.0
(S2.0_analysis.boot_med: B = 2000, seme 20261103, sulle tessere senza errore), parametri per sezione, cancelli G-REC e G-PLAUS, coda oltre 10 um.
Scelte: results/costruzione/C7/recipe/PREREG_recipe.md. Legge <C7R_ROOT>/s20_wfix/edges (dopo C7_recipe.py merge).
Uso: .venv/bin/python -B tools/costruzione/C7_recipe_summary.py"""
import os, sys, json, glob, importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C7_recipe_common as K
import numpy as np, pandas as pd
os.chdir(K.REPO)
os.environ["S20_RES"] = f"{K.ROOT}/s20_analysis_unused"        # S2.0_analysis crea la cartella all'import: dentro ROOT
old = sys.argv; sys.argv = ["S2.0_analysis.py", K.ROOT, "none"]
sp = importlib.util.spec_from_file_location("s20an_c7", f"{K.REPO}/tools/S2.0_analysis.py"); AN = importlib.util.module_from_spec(sp); sp.loader.exec_module(AN)
sys.argv = old
S = AN.S; boot_med = AN.boot_med
PRM = ["sigma_e", "D", "w", "ell", "dr", "dc", "a", "b"]
SIG_IN = S.SIG_IN; R10 = 10.0
def tail10(w, ell): return w * (1.0 + R10 / ell) * np.exp(-R10 / ell)
def gauss10(s): return np.exp(-R10 ** 2 / (2.0 * s ** 2))

def tiles_table():
    rows = []
    for f in sorted(glob.glob(f"{K.ROOT}/s20_wfix/edges/*.json")):
        d = json.load(open(f)); r = {"key": d["key"], "section": K.NAME[d["key"]], "tile": d["tile"], "error": "error" in d}
        if not r["error"]:
            r["n_bins"] = d["n_bins"]; r["ph5_start_present"] = d.get("PH5") is not None
            for k in PRM + ["nll", "aic", "sec"]: r[f"C2_{k}"] = d["C2"].get(k)
            r["C2_wfix_improvement"] = d["C2"].get("wfix_improvement", 0.0)
            for k in ("sigma", "w", "ell", "dr", "dc", "a", "b", "nll", "aic"): r[f"K2_{k}"] = d["C0"][k]
            r["K2_nll_recomputed_absdiff"] = abs(d["C0"]["nll"] - d["C0"]["nll_recomputed"])
            r["dAIC_C2_vs_K2"] = r["C2_aic"] - r["K2_aic"]
            r["tail10_C2"] = tail10(r["C2_w"], r["C2_ell"])
            r["C2_D_at_upper_bound"] = bool(r["C2_D"] >= 0.999 * 1e4); r["C2_w_zero"] = bool(r["C2_w"] < 1e-6)
        tj = f"{K.ROOT}/timing/{d['key']}_{d['tile']}.json"
        if os.path.exists(tj):
            t = json.load(open(tj)); r.update({f"time_{k}": t[k] for k in ("k2_s", "ph5_s", "c2_s", "wfix_s")}); r["wfix_run"] = t["wfix_run"]
        rows.append(r)
    return pd.DataFrame(rows)

def section_params(T, key):
    t = T[(T.key == key) & (~T.error)]
    ex = json.load(open(f"{K.ROOT}/tiles/{key}_exclusion.json")); bg = json.load(open(f"{K.ROOT}/tiles/{key}_background.json"))
    P = {"section": K.NAME[key], "rule": "C2 (zona di bordo, S2.0)", "sigma_in_um": {"value": SIG_IN, "fixed": True},
         "bootstrap": {"B": S.B, "seed": S.SEED, "unit": "tessera di bordo (300 um)", "interval": "percentili 2,5 e 97,5 della mediana"},
         "n_tiles_used": int(len(t)), "n_tiles_error": int(((T.key == key) & T.error).sum()), "tiles": ex,
         "n_wfix_replaced": int((t.C2_wfix_improvement > 1e-6).sum()), "n_ph5_start_missing": int((~t.ph5_start_present).sum()),
         "n_D_at_upper_bound": int(t.C2_D_at_upper_bound.sum()), "n_w_zero": int(t.C2_w_zero.sum()),
         "b_far_glass_R5": bg["b_far"], "b_far_rule": bg["rule"], "params": {}}
    unit = {"sigma_e": "um", "D": "um", "w": "frazione", "ell": "um", "dr": "um (scarto di registrazione, righe)", "dc": "um (scarto di registrazione, colonne)",
            "a": "scala", "b": "UMI per bin di 2 um"}
    for p in PRM:
        m, lo, hi = boot_med(t[f"C2_{p}"]); P["params"][p] = {"median": m, "lo": lo, "hi": hi, "n_tiles": int(len(t)), "unit": unit[p]}
    m, lo, hi = boot_med(t["dAIC_C2_vs_K2"]); P["dAIC_C2_vs_K2_per_tile"] = {"median": m, "lo": lo, "hi": hi}
    P["K2_nll_recomputed_max_absdiff"] = float(t.K2_nll_recomputed_absdiff.max()) if len(t) else None
    return P

def s20():
    E = pd.read_csv(K.S20_SECTIONS); E = E[E.rule == "C2"]
    return {k: {p: E[(E.key == k) & (E.param == p)].iloc[0][["median", "lo", "hi", "n_tiles"]].astype(float).to_dict() for p in PRM} for k in sorted(set(E.key))}

def g_rec(Pp, R):
    ref = R["A23"]; out = {"id": "G-REC", "what": "parametri della ricetta su P2 Space Ranger 3.0.0 contro l'intervallo bootstrap di S2.0 su P2 4.0.1 (A23, regola C2)",
                           "source_ref": "results/S2.0/wfix/S2.0_edges_sections.csv (righe A23, C2); B-380 di docs/BIO_REFERENCES.md", "criterion": "mediana di P2 SR 3.0.0 dentro [lo, hi] di S2.0", "params": {}}
    for p in ("sigma_e", "D", "w", "ell", "b"):
        x = Pp["params"][p]; r = ref[p]
        out["params"][p] = {"P2_SR300": x, "S20_P2_SR401": r, "inside": bool(r["lo"] <= x["median"] <= r["hi"]), "ci_inside": bool(r["lo"] <= x["lo"] and x["hi"] <= r["hi"]),
                            "ci_overlap": bool(x["lo"] <= r["hi"] and r["lo"] <= x["hi"])}
    out["descriptive_registration_offset"] = {p: {"P2_SR300": Pp["params"][p], "S20_P2_SR401": ref[p]} for p in ("dr", "dc", "a")}
    a23 = json.load(open(K.R5_A23_BG))
    out["note_b"] = ("il valore 0,197 di REGOLA_C6 (fatti, punto 3) e la tabella dei parametri di S2.0 e' il fondo del vetro lontano di R5 (b_far, "
                     f"A23 run3 {a23['b_far']:.4f}); la b della regola C2 di S2.0 su A23 e' {ref['b']['median']:.4f}. Il cancello usa la b della C2 (stesso adattamento).")
    out["b_far_glass"] = {"P2_SR300": Pp["b_far_glass_R5"], "A23_R5_run3": a23["b_far"]}
    out["n_inside"] = int(sum(v["inside"] for v in out["params"].values())); out["pass"] = bool(out["n_inside"] == 5)
    return out

def g_plaus(Ph, R):
    secs = ["A1", "A23", "A4", "A5"]
    out = {"id": "G-PLAUS", "what": "parametri del polmone H2 dentro l'intervallo dei 5 tessuti del pannello (A1, A23 = tumore e stroma, A4, A5 di S2.0) allargato dai loro intervalli bootstrap",
           "criterion": "mediana di H2 dentro [min lo, max hi] su A1, A23, A4, A5 (PREREG_recipe.md punto 5)", "source": "results/S2.0/wfix/S2.0_edges_sections.csv", "params": {}}
    for p in ("sigma_e", "D", "w", "ell"):
        env = [min(R[k][p]["lo"] for k in secs), max(R[k][p]["hi"] for k in secs)]
        med = [min(R[k][p]["median"] for k in secs), max(R[k][p]["median"] for k in secs)]
        env6 = [min(R[k][p]["lo"] for k in secs + ["A6"]), max(R[k][p]["hi"] for k in secs + ["A6"])]
        x = Ph["params"][p]
        out["params"][p] = {"H2": x, "envelope": env, "inside": bool(env[0] <= x["median"] <= env[1]), "ci_inside_envelope": bool(env[0] <= x["lo"] and x["hi"] <= env[1]),
                            "sens_range_of_medians": med, "sens_inside_range_of_medians": bool(med[0] <= x["median"] <= med[1]),
                            "sens_envelope_with_A6": env6, "sens_inside_with_A6": bool(env6[0] <= x["median"] <= env6[1])}
    out["descriptive"] = {p: {"H2": Ph["params"][p], **{k: R[k][p] for k in secs}} for p in ("b", "dr", "dc", "a")}
    out["n_inside"] = int(sum(v["inside"] for v in out["params"].values())); out["pass"] = bool(out["n_inside"] == 4)
    return out

def kernel_tail(Ps, T, R):
    out = {"what": "quota di trascritti spostati oltre 10 um implicata dai parametri della regola C2", "r_um": R10,
           "formulas": {"tail": "w (1 + r/ell) exp(-r/ell): coda radiale Gamma(2, ell) di E(r) = exp(-r/ell)/(2 pi ell^2)",
                        "gauss": "(1 - w) exp(-r^2 / (2 sigma^2)): spostamento gaussiano 2D isotropo (Rayleigh)",
                        "total_upper": "tail + gauss(sigma_e): sorgente sul bordo (peso pi = 1)", "total_lower": "tail + gauss(sigma_in = 0,7 um): sorgente profonda (pi = 0)"},
           "reference": "nota 10x CG000686: meno dell'1,5 % dei trascritti oltre 10 um", "reference_value": 0.015, "sections": {}}
    def one(pr):
        w, ell, se = pr["w"], pr["ell"], pr["sigma_e"]
        tl = tail10(w, ell); ge = (1 - w) * gauss10(se); gi = (1 - w) * gauss10(SIG_IN)
        return {"tail": tl, "gauss_sigma_e": ge, "gauss_sigma_in": gi, "total_upper": tl + ge, "total_lower": tl + gi}
    for k in K.KEYS:
        pr = {p: Ps[k]["params"][p]["median"] for p in ("w", "ell", "sigma_e")}; o = one(pr); o["plugin_params"] = pr
        t = T[(T.key == k) & (~T.error)]
        m, lo, hi = boot_med(t.tail10_C2); o["tail_per_tile_median_boot"] = {"median": m, "lo": lo, "hi": hi, "n_tiles": int(len(t))}
        tot_u = t.tail10_C2 + (1 - t.C2_w) * gauss10(t.C2_sigma_e)
        m, lo, hi = boot_med(tot_u); o["total_upper_per_tile_median_boot"] = {"median": m, "lo": lo, "hi": hi}
        o["below_reference_plugin_upper"] = bool(o["total_upper"] < 0.015); o["below_reference_tail_ci"] = bool(o["tail_per_tile_median_boot"]["hi"] < 0.015)
        out["sections"][K.NAME[k]] = o
    out["context_S20"] = {k: one({p: R[k][p]["median"] for p in ("w", "ell", "sigma_e")}) for k in R}
    return out

def diag_bounds(T):
    """diagnostica descrittiva (non decide nulla): tessere con lo scarto di registrazione al limite dell'ottimizzatore (S2_0_common.DLT), con S2.0
    per confronto; identita' di PH-6 nella controprova su A23 (poscheck) con l'uscita congelata di S2.0 run1."""
    lim = max(abs(S.DLT[0]), abs(S.DLT[1])) - 0.01
    out = {"offset_limit_um": list(S.DLT), "sections": {}, "S20": {}}
    for k in K.KEYS:
        t = T[(T.key == k) & (~T.error)]
        out["sections"][K.NAME[k]] = {"n_tiles": int(len(t)), "C2_dr_at_limit": int((t.C2_dr.abs() >= lim).sum()), "C2_dc_at_limit": int((t.C2_dc.abs() >= lim).sum()),
                                      "K2_dr_at_limit": int((t.K2_dr.abs() >= lim).sum()), "K2_dc_at_limit": int((t.K2_dc.abs() >= lim).sum()),
                                      "n_dAIC_C2_vs_K2_positive": int((t.dAIC_C2_vs_K2 > 0).sum())}
    E = pd.read_csv(K.S20_TILES); E = E[~E.error]
    for k, t in E.groupby("key"):
        out["S20"][k] = {"n_tiles": int(len(t)), "C2_dr_at_limit": int((t.C2_dr.abs() >= lim).sum()), "C2_dc_at_limit": int((t.C2_dc.abs() >= lim).sum())}
    pj = f"{K.RES}/poscheck_A23.json"
    if os.path.exists(pj):
        tile = json.load(open(pj))["tile"]; a = f"{K.M}/C7_run/recipe/poscheck_A23/s20/edges_wfix/A23_{tile}.json"; b = f"{K.M}/S2.0/run1/edges_wfix/A23_{tile}.json"
        if os.path.exists(a) and os.path.exists(b):
            x, y = json.load(open(a))["C2"]["new"], json.load(open(b))["C2"]["new"]
            ks = ["sigma_e", "D", "w", "ell", "dr", "dc", "a", "b", "nll"]
            out["poscheck_wfix_identical"] = {"tile": tile, "identical": bool(all(x[q] == y[q] for q in ks))}
    return out

if __name__ == "__main__":
    T = tiles_table(); T.to_csv(K.out(f"{K.RES}/tiles_recipe.csv"), index=False)
    X = pd.concat([pd.read_csv(f"{K.ROOT}/tiles/{k}_exclusion.csv").assign(section=K.NAME[k]) for k in K.KEYS]); X.to_csv(K.out(f"{K.RES}/tiles_candidates_exclusion.csv"), index=False)
    R = s20(); Ps = {k: section_params(T, k) for k in K.KEYS}
    for k in K.KEYS: K.dump(Ps[k], f"{K.RES}/params_{K.NAME[k]}.json")
    gr = g_rec(Ps["P2"], R); gp = g_plaus(Ps["H2"], R); kt = kernel_tail(Ps, T, R)
    K.dump(diag_bounds(T), f"{K.RES}/diag_bounds.json")
    K.dump(gr, f"{K.RES}/G-REC.json"); K.dump(gp, f"{K.RES}/G-PLAUS.json"); K.dump(kt, f"{K.RES}/kernel_tail.json")
    print(json.dumps({"G-REC": [gr["pass"], {p: v["inside"] for p, v in gr["params"].items()}], "G-PLAUS": [gp["pass"], {p: v["inside"] for p, v in gp["params"].items()}],
                      "n": {k: Ps[k]["n_tiles_used"] for k in K.KEYS}, "errors": {k: Ps[k]["n_tiles_error"] for k in K.KEYS}}, default=float))
