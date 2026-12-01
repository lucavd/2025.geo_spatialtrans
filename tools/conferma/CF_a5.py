"""tools/conferma/CF_a5.py - conferma, A5 (REGOLA_CF «Esiti», 4; REGOLA_C5 regola 1; REGOLA_S8): codice congelato invariato con le radici del modo.
  te <Ysub|B> <cartella>   verita' Te/Tr/Ti/Tx: tools/sonda/C5_A5.run_unit con C3, S3, S8, PAR, OUT sovrascritti (CF_common.patch_C5A5)
  s8 <B|X1> <cartella>     ENACT (4 regole) e b2c: tools/sonda/S8_A5.run_unit con units() e S3_common.ROOT sovrascritti (CF_common.patch_S8);
                           prima va eseguito tools/sonda/S8_b2c.py <area> <CF_ROOT>/S8/<arm>/<cartella>
  summary [--x1 R] [--te R] [--s8b R] [--out D]
                           riepilogo come C5_A5.summary (C5_A5.py:120-172): X1' da unit.json di S8 (non da results/sonda/S8/per_unit.csv),
                           a5_core di S9_A (B = 2000, default_rng(20261201)) sul guadagno; esito di REGOLA_CF:63; G-ORACLE; CP-BANALE;
                           T5 +- 2 se di X1' come sensibilita' (scelta 7: «non misurabile» di S8/S9 non si applica);
                           CP-shuf come S8_A5.summary (:173-196), coseno con la verita' permutata, B = B' (S8)
Uso: .venv-enact/bin/python -B tools/conferma/CF_a5.py te|s8 ... ; .venv/bin/python -B tools/conferma/CF_a5.py summary [..]"""
import os, sys, json, itertools, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
import numpy as np, pandas as pd
METHODS = ["E-naive", "E-area", "E-gene", "E-cluster", "b2c"]; TRUTHS = ("Tr", "Te", "Ti", "Tx"); SEED8 = 20261201

def x1_rows(x1_root):
    rows = []
    for i, (t, k) in enumerate(CF.UNITS):
        u = CF.dirname("X1", i); j = json.load(open(f"{x1_root}/{u}/unit.json"))
        for m in METHODS: rows.append(dict(arm="X1", unit=u, i=i, s=0, tissue=t, method=m, score=j["score"][m], score_shuf=j["score_shuf"][m], n_kept=j["n_kept"]))
    return pd.DataFrame(rows)

def s8_cp_shuf(x1_root, s8b_root):
    """copia di S8_A5.summary (:173-196): T5, S5c, A5, T5_shuf sul coseno, stesse divisioni e stesso bootstrap."""
    rows = [r for r in x1_rows(x1_root).to_dict("records")]
    for i, (t, k) in enumerate(CF.UNITS):
        for s in (0, 1):
            u = CF.dirname("B", i, s); j = json.load(open(f"{s8b_root}/{u}/unit.json"))
            for m in METHODS: rows.append(dict(arm="B", unit=u, i=i, s=s, tissue=t, method=m, score=j["score"][m], score_shuf=j["score_shuf"][m]))
    pa_ = pd.DataFrame(rows); taub = _taub()
    S = {arm: pa_[pa_.arm == arm].groupby(["i", "method"]).score.mean().unstack()[METHODS].sort_index().to_numpy() for arm in ("B", "X1")}
    Sh = pa_[pa_.arm == "X1"].groupby(["i", "method"]).score_shuf.mean().unstack()[METHODS].sort_index().to_numpy()
    TU, ST = list(range(5)), list(range(5, 10)); splits = [(list(a) + list(b), [x for x in TU if x not in a] + [x for x in ST if x not in b]) for a in itertools.combinations(TU, 3) for b in itertools.combinations(ST, 2)]
    def stats(h1, h2):
        m = lambda Z, h: Z[h].mean(axis=0)
        t5 = taub(m(S["X1"], h1), m(S["X1"], h2)); s5 = 0.5 * (taub(m(S["B"], h1), m(S["X1"], h2)) + taub(m(S["B"], h2), m(S["X1"], h1)))
        return t5, s5, s5 - t5, taub(m(Sh, h1), m(Sh, h2))
    P = np.array([stats(h1, h2) for h1, h2 in splits]); est = P.mean(axis=0)
    rng = np.random.default_rng(SEED8); BS = []
    for _ in range(2000):
        h1, h2 = splits[rng.integers(len(splits))]
        r = lambda h: [int(v) for t in (TU, ST) for v in rng.choice([x for x in h if x in t], size=len([x for x in h if x in t]), replace=True)]
        BS.append(stats(r(h1), r(h2)))
    se = np.array(BS).std(axis=0, ddof=1); names = ["T5", "S5c", "A5", "T5_shuf"]
    out = {n: float(est[k]) for k, n in enumerate(names)}; out.update({f"{n}_se": float(se[k]) for k, n in enumerate(names)})
    out["cp_shuf_contains_0"] = bool(out["T5_shuf"] - 2 * out["T5_shuf_se"] <= 0 <= out["T5_shuf"] + 2 * out["T5_shuf_se"]); return out

def _taub():
    from scipy.stats import kendalltau
    def taub(a, b):
        t = kendalltau(a, b).statistic; return float(t) if np.isfinite(t) else 0.0
    return taub

def summary(x1_root, te_root, s8b_root, out_dir=None):
    os.chdir(CF.REPO); import S9_A as S9
    X1 = x1_rows(x1_root); res = {"rule": "docs/conferma/REGOLA_CF.md (A5)", "methods": METHODS, "x1_root": x1_root, "te_root": te_root, "arms": {}}
    BS = {}; orc = []; units_ok = []; per = []
    for arm in ("Ysub", "B"):
        J = {CF.dirname(arm, i, s): json.load(open(f"{te_root}/{arm}/{CF.dirname(arm, i, s)}/unit.json")) for i in range(10) for s in CF.seeds(arm)}
        units_ok += [dict(arm=arm, unit=k, ok=v["gates"]["ok"]) for k, v in J.items()]
        for tn in TRUTHS:
            rows = [dict(arm="B", unit=k, i=v["i"], s=v["s"], tissue=v["tissue"], method=m, score=v["score"][tn][m], score_shuf=v["score_shuf"][tn][m], n_kept=v["n_kept"])
                    for k, v in J.items() for m in METHODS]
            pn = pd.DataFrame(rows); per.append(pn.assign(arm=arm, truth=tn))
            pa_ = pd.concat([X1, pn], ignore_index=True); pa_["gain"] = pa_.score - pa_.score_shuf
            o, S, bs = S9.a5_core(pa_, "gain", METHODS); v, s_ = o["A5"], o["A5_se"]
            o.update(esito="regge" if v - 2 * s_ >= -0.2 else ("non regge" if v + 2 * s_ < -0.2 else "incerta"),
                     gain_arm=dict(zip(METHODS, S["B"].mean(axis=0).tolist())), gain_X1=dict(zip(METHODS, S["X1"].mean(axis=0).tolist())))
            res["arms"][f"{arm}|{tn}"] = o; BS[f"{arm}|{tn}"] = bs
            for k, vv in J.items():
                gn = [vv["score"][tn][m] - vv["score_shuf"][tn][m] for m in METHODS]
                if tn != "Tr":
                    go = vv["score"][tn]["oracle"] - vv["score_shuf"][tn]["oracle"]; orc.append(dict(arm=arm, truth=tn, unit=k, gain_oracle=go, gain_best=max(gn), ok=go > max(gn)))
    def diff(x, y):
        dd = BS[x][:, 2] - BS[y][:, 2]; d = res["arms"][x]["A5"] - res["arms"][y]["A5"]; se = float(dd.std(ddof=1))
        return dict(a=x, b=y, delta=float(d), se=se, lo=float(d - 2 * se), hi=float(d + 2 * se))
    pairs = [("Ysub|Te", "Ysub|Tr"), ("Ysub|Ti", "Ysub|Tr"), ("Ysub|Tx", "Ysub|Tr"), ("Ysub|Te", "Ysub|Tx"), ("Ysub|Te", "B|Te"), ("Ysub|Tx", "B|Tx"), ("Ysub|Ti", "B|Ti"), ("B|Te", "B|Tr")]
    res["diff"] = {f"{x} - {y}": diff(x, y) for x, y in pairs}
    O = pd.DataFrame(orc); U = pd.DataFrame(units_ok); te = res["arms"]["Ysub|Te"]
    res["A5"] = {"valore": te["A5"], "se": te["A5_se"], "esito": te["esito"], "verita": "Te", "simulatore": "Ysub"}
    res["sensibilita"] = {tn: {"A5": res["arms"][f"Ysub|{tn}"]["A5"], "se": res["arms"][f"Ysub|{tn}"]["A5_se"], "esito": res["arms"][f"Ysub|{tn}"]["esito"]} for tn in ("Tx", "Ti")}
    res["T5_X1_sens"] = {"T5": te["T5"], "T5_se": te["T5_se"], "lo": te["T5"] - 2 * te["T5_se"], "hi": te["T5"] + 2 * te["T5_se"],
                         "nota": "scelta 7: la regola di S8 «non misurabile» non si applica; solo sensibilita'"}
    cb = res["diff"]["Ysub|Te - B|Te"]; bte = res["arms"]["B|Te"]
    res["CP-BANALE"] = {"diff": cb, "A5_B_Te": bte["A5"], "A5_B_Te_se": bte["A5_se"], "B_Te_esito": bte["esito"],
                        "dichiarare": bool(bte["esito"] == "regge"), "nota": "se A5 regge anche per B' la classifica non e' un merito dei pezzi del simulatore"}
    res["G-ORACLE"] = {"pass": bool(O.ok.all()), "n_ok": f"{int(O.ok.sum())}/{len(O)}"}
    res["G-REPRO_units_gates"] = {"pass": bool(U.ok.all()), "n": int(len(U))}
    if s8b_root: res["CP-shuf"] = s8_cp_shuf(x1_root, s8b_root)
    if out_dir:
        CF.dump(res, f"{out_dir}/A5.json"); pd.concat(per).to_csv(CF.out(f"{out_dir}/A5_per_unit.csv"), index=False); O.to_csv(CF.out(f"{out_dir}/A5_oracle.csv"), index=False)
        X1.to_csv(CF.out(f"{out_dir}/A5_per_unit_X1.csv"), index=False)
    return res

if __name__ == "__main__":
    a = sys.argv[1:]; CF.check_layout()
    if a[0] == "te":
        X = CF.patch_C5A5(); CF.out(f"{X.OUT}/{a[1]}/{a[2]}/x"); print(X.run_unit(a[1], a[2]))
    elif a[0] == "s8":
        A = CF.patch_S8(); od = CF.out(f"{A.OUT}/{a[1]}/{a[2]}/x")[:-2]
        assert os.path.exists(f"{od}/exp_b2c.npy"), "prima tools/sonda/S8_b2c.py"
        print(A.run_unit(a[1], a[2], A.OUT))
    elif a[0] == "summary":
        ap = argparse.ArgumentParser(); ap.add_argument("--x1", default=f"{CF.RT['S8OUT']}/X1"); ap.add_argument("--te", default=CF.RT["A5C5"])
        ap.add_argument("--s8b", default=f"{CF.RT['S8OUT']}/B"); ap.add_argument("--out", default=f"{CF.RES}/A5"); o = ap.parse_args(a[1:])
        r = summary(o.x1, o.te, o.s8b, o.out)
        print(json.dumps({"A5": r["A5"], "sens": r["sensibilita"], "T5": r["T5_X1_sens"], "CP-BANALE": r["CP-BANALE"]["diff"], "G-ORACLE": r["G-ORACLE"],
                          "CP-shuf": {k: r.get("CP-shuf", {}).get(k) for k in ("T5_shuf", "T5_shuf_se", "cp_shuf_contains_0")}}, default=float))
    else:
        raise SystemExit(a[0])
