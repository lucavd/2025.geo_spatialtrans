"""tools/sonda/C5_A5.py - costruzione 5 (docs/costruzione/REGOLA_C5.md), parte 1: A5 con la verita' simulata indipendente dai conteggi assegnati.
Per ogni area di Ysub (C3, 10 aree) e del banale B (S8, 10 aree x 2 semi): stesse cellule tenute, stesse assegnazioni dei 5 metodi (uscite salvate
di ENACT e di bin2cell), stessa permutazione di S8; cambia solo la verita' della cellula sui 284 geni di G_p:
  Tr = UMI realizzati nel territorio della cellula (la verita' di oggi, cancello G-REPRO)
  Te = profilo atteso della cellula (sottotipo di C3, o tipo se il tipo non e' diviso; banale: profilo del tipo) (braccio principale)
  Ti = Multinomiale(UMI di G_p di Tr, Te normalizzato), seme default_rng([20261205, 1, i, s])          (sensibilita', profondita' 1x)
  Tx = Multinomiale(round(k_t x UMI di G_p di Tr), Te normalizzato), seme default_rng([20261205, 2, i, s]),
       k_t = profondita' relativa di X1 / profondita' relativa del braccio (REGOLA_C5, tabella)        (sensibilita', profondita' di X1)
Oracolo (G-ORACLE): Tr usato come assegnazione. G-PROF: Tr coerente con Te (chi quadrato per gruppo di profilo, mutante = profilo di un altro tipo).
Uso: .venv-enact/bin/python -B tools/sonda/C5_A5.py unit <Ysub|B> <unit> | list <arm> ; .venv/bin/python -B tools/sonda/C5_A5.py summary"""
import sys, os, json, time, numpy as np, pandas as pd
from scipy.stats import chi2, kendalltau
M = "/mnt/micron/geo_spatialtrans"; REPO = os.path.expanduser("~/2025.geo_spatialtrans")
OUT = os.environ.get("C5_OUT", f"{M}/C5_costr/A5"); RES = os.environ.get("C5_RES", f"{REPO}/results/costruzione/C5")
C3 = f"{M}/C3_costr"; S3 = f"{M}/S3_sonda"; S8 = f"{M}/S8_sonda"; PAR = f"{S3}/B"
SEED8 = 20261201; SEED5 = 20261205; TRUTHS = ("Tr", "Te", "Ti", "Tx")
METHODS = ["E-naive", "E-area", "E-gene", "E-cluster", "b2c"]
EM = {"E-naive": "naive", "E-area": "weighted_by_area", "E-gene": "weighted_by_gene", "E-cluster": "weighted_by_cluster"}
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
K_DEPTH = {"Ysub": {"tumour": 6.40 / 1.36, "stroma": 4.55 / 1.29}, "B": {"tumour": 6.40 / 1.54, "stroma": 4.55 / 1.53}}
ALPHA_PROF = 1e-3

def my(arm):
    if arm == "Ysub":
        return [dict(arm=arm, unit=f"H2_{t}_{k}_k0", d=f"{C3}/runs/Ysub/H2_{t}_{k}_k0", a5=f"{C3}/A5/Ysub/H2_{t}_{k}_k0", i=i, s=0, tissue=t)
                for i, (t, k) in enumerate(UNITS)]
    assert arm == "B"
    return [dict(arm=arm, unit=f"H2_{t}_{k}_k{s}", d=f"{S3}/runs/B/H2_{t}_{k}_k{s}", a5=f"{S8}/B/H2_{t}_{k}_k{s}", i=i, s=s, tissue=t)
            for i, (t, k) in enumerate(UNITS) for s in (0, 1)]

def expected_profiles(u, labels, genes):
    """profilo atteso (tutti i geni, somma 1) per ogni cellula di labels, e chiave del gruppo di profilo (tipo, sottotipo)."""
    z = np.load(f"{PAR}/params_{u['tissue']}.npz"); types = list(z["types"]); P = z["profiles"]; assert list(z["genes"]) == list(genes)
    cc = pd.read_parquet(f"{u['d']}/cells.parquet").set_index("label").cell_type.reindex(labels).to_numpy()
    j = np.array([types.index(t) for t in cc]); sub = np.zeros(len(labels), np.int64)
    if u["arm"] == "Ysub":
        zs = np.load(f"{C3}/params/sub_{u['i']}.npz"); K, off = zs["K"], zs["off"]; assert list(zs["types"]) == types
        st = np.load(f"{u['d']}/cell_truth.npz")["sub"]; assert len(st) == len(labels); sub = st[labels - 1]
        prof = np.vstack([zs["prof"][off[jj] + sub[n]] if K[jj] > 1 else P[jj] for n, jj in enumerate(j)])
        sub = np.where(K[j] > 1, sub, 0)
    else:
        prof = P[j]
    return prof, j, sub, types, P

def chisq_group(obs, exp_p):
    """chi quadrato di Pearson: conteggi osservati (geni) contro Multinomiale(somma, exp_p); geni con atteso < 5 riuniti in una classe."""
    n = obs.sum(); e = n * exp_p / exp_p.sum(); big = e >= 5
    o2 = np.r_[obs[big], obs[~big].sum()]; e2 = np.r_[e[big], e[~big].sum()]
    if e2[-1] < 5: o2, e2 = o2[:-1], e2[:-1]
    stat = float(((o2 - e2) ** 2 / e2).sum()); df = len(o2) - 1
    return stat, df, float(chi2.sf(stat, df))

def run_unit(arm, unit):
    sys.path.insert(0, f"{REPO}/tools/sonda"); import S8_A5 as A, S5_common as S5
    u = [v for v in my(arm) if v["unit"] == unit][0]; od = f"{OUT}/{arm}/{unit}"; os.makedirs(od, exist_ok=True)
    if os.path.exists(f"{od}/unit.json"): return "present"
    t0 = time.time(); bins, genes, X = A.load(u["d"]); tb = np.flatnonzero(bins.in_tissue.to_numpy()); gp_ids = S5.gp()
    gix = pd.Series(np.arange(len(genes)), index=genes); gpi = gix.reindex(gp_ids).to_numpy().astype(np.int64)
    if arm == "Ysub":
        terr = np.load(f"{u['d']}/territory.npy"); n = int(terr.max()); labels = np.arange(1, n + 1); Tr = A.group_sum(terr[tb], X[tb][:, gpi], labels)
    else:
        labels, Tr, _g = A.truth_B(u, bins, X, tb, gpi); assert _g["ok"]
    # assegnazioni salvate
    Aa = {}
    for m, em in EM.items():
        cnt = pd.read_csv(f"{u['a5']}/enact/{em}/assign/patch_0_0.csv", index_col=0); lk = pd.read_csv(f"{u['a5']}/enact/{em}/lookup/patch_0_0.csv", index_col=0)
        assert len(cnt) == len(lk); cnt.index = lk["id"].astype(str).str[1:].astype(np.int64).to_numpy()
        Aa[m] = cnt.reindex(index=labels, columns=list(gp_ids)).fillna(0.0).to_numpy()
    exp = np.load(f"{u['a5']}/exp_b2c.npy"); Aa["b2c"] = A.group_sum(exp, X[:, gpi], labels)
    # cellule tenute: ricalcolate come S8 e confrontate con quelle salvate
    lab = bins.label.to_numpy(); reg = bins.in_reg.to_numpy(); L, inv = np.unique(lab[lab > 0], return_inverse=True)
    nb = np.bincount(inv, minlength=len(L)); nr = np.bincount(inv, weights=reg[lab > 0].astype(float), minlength=len(L)); inreg = set(L[nr >= 0.5 * nb])
    keep = np.array([l in inreg for l in labels]) & (Tr.sum(axis=1) > 0)
    for m in METHODS: keep &= Aa[m].sum(axis=1) > 0
    old = pd.read_parquet(f"{u['a5']}/cells.parquet"); nk = int(keep.sum())
    rng = np.random.default_rng([SEED8, u["i"]]); perm = rng.permutation(nk)
    g = dict(keep_equal=bool(np.array_equal(labels[keep], old.label.to_numpy())))
    # verita'
    prof, jt, sub, types, P = expected_profiles(u, labels, genes); pe = prof[:, gpi]; pe = pe / pe.sum(axis=1, keepdims=True)
    nTr = Tr.sum(axis=1).astype(np.int64); kd = K_DEPTH[arm][u["tissue"]]
    r1 = np.random.default_rng([SEED5, 1, u["i"], u["s"]]); r2 = np.random.default_rng([SEED5, 2, u["i"], u["s"]])
    Ti = np.vstack([r1.multinomial(int(nn), p) for nn, p in zip(nTr, pe)]).astype(float)
    Tx = np.vstack([r2.multinomial(int(round(kd * nn)), p) for nn, p in zip(nTr, pe)]).astype(float)
    TT = {"Tr": Tr, "Te": pe, "Ti": Ti, "Tx": Tx}
    df = pd.DataFrame({"label": labels[keep], "truth_panel": Tr[keep].sum(axis=1), "group_type": jt[keep], "group_sub": sub[keep]})
    for m in METHODS: df[f"panel_{m}"] = Aa[m][keep].sum(axis=1)
    score = {}; score_shuf = {}
    for tn, T in TT.items():
        Tk = T[keep]; score[tn] = {}; score_shuf[tn] = {}
        for m in METHODS + ["oracle"]:
            Am = Tr[keep] if m == "oracle" else Aa[m][keep]
            df[f"cos_{tn}_{m}"] = A.cosine(Am, Tk); df[f"cosshuf_{tn}_{m}"] = A.cosine(Am, Tk[perm])
            score[tn][m] = float(np.nanmean(df[f"cos_{tn}_{m}"])); score_shuf[tn][m] = float(np.nanmean(df[f"cosshuf_{tn}_{m}"]))
    g["repro_cos_equal"] = bool(all(np.array_equal(df[f"cos_Tr_{m}"].to_numpy(), old[f"cos_{m}"].to_numpy()) and
                                    np.array_equal(df[f"cosshuf_Tr_{m}"].to_numpy(), old[f"cosshuf_{m}"].to_numpy()) for m in METHODS))
    g["no_nan"] = bool(not df[[c for c in df.columns if c.startswith("cos") and not c.endswith("_oracle")]].isna().any().any())
    # G-PROF: per gruppo di profilo, somma di Tr (tutte le cellule) contro Multinomiale(somma, profilo); mutante: profilo di un altro tipo
    rows = []; keys = pd.DataFrame({"j": jt, "s": sub})
    for (jj, ss), idx in keys.groupby(["j", "s"]).groups.items():
        idx = np.asarray(idx); obs = Tr[idx].sum(axis=0)
        if obs.sum() < 500: continue
        st, dfree, p = chisq_group(obs, pe[idx[0]]); jm = (jj + 1) % len(types)
        pm = P[jm][gpi] / P[jm][gpi].sum(); stm, dfm, pmut = chisq_group(obs, pm)
        rows.append(dict(type=types[jj], sub=int(ss), n_cells=int(len(idx)), umi=int(obs.sum()), chi2=st, df=dfree, p=p, p_mutant=pmut))
    gp = pd.DataFrame(rows); thr = ALPHA_PROF / max(len(gp), 1)
    g["prof_groups"] = int(len(gp)); g["prof_rejected"] = int((gp.p < thr).sum()); g["prof_mutant_detected"] = int((gp.p_mutant < thr).sum()); g["prof_p_min"] = float(gp.p.min())
    g["ok"] = bool(g["keep_equal"] and g["repro_cos_equal"] and g["no_nan"] and g["prof_rejected"] == 0 and g["prof_mutant_detected"] == len(gp))
    gp.to_csv(f"{od}/prof_groups.csv", index=False); df.to_parquet(f"{od}/cells.parquet", index=False)
    depth = {tn: float(np.median(T[keep].sum(axis=1))) for tn, T in TT.items() if tn != "Te"}
    info = dict(u, n_kept=nk, k_depth=kd, score=score, score_shuf=score_shuf, gates=g, depth_median=depth,
                assigned_median={m: float(df[f"panel_{m}"].median()) for m in METHODS}, sec=round(time.time() - t0, 1))
    json.dump(info, open(f"{od}/unit.json", "w"), indent=1, default=str)
    return f"{arm} {unit} kept {nk} gates_ok {g['ok']} {info['sec']} s"

if __name__ == "__main__" and sys.argv[1] == "list":
    print("\n".join(u["unit"] for u in my(sys.argv[2])))
if __name__ == "__main__" and sys.argv[1] == "unit":
    print(run_unit(sys.argv[2], sys.argv[3]))

def summary():
    os.chdir(REPO); sys.path.insert(0, "tools/sonda"); import S9_A as S9
    ref = json.load(open("results/sonda/S8/A5.json")); assert ref["methods"] == METHODS
    p8 = pd.read_csv("results/sonda/S8/per_unit.csv"); X1 = p8[p8.arm == "X1"].copy()
    c3 = json.load(open("results/costruzione/C3/A5_Ysub.json")); s9 = json.load(open("results/sonda/S9/A5_gain.json"))
    os.makedirs(RES, exist_ok=True); res = {"rule": "docs/costruzione/REGOLA_C5.md", "methods": METHODS, "arms": {}}; BS = {}; units_ok = []; orc = []; taus = []; wins = []
    pan_x1 = {}
    for u in sorted(X1.unit.unique()):
        cx = pd.read_parquet(f"{S8}/X1/{u}/cells.parquet"); pan_x1[u] = [cx[f"panel_{m}"].mean() for m in METHODS]
    gx = X1.assign(gain=X1.score - X1.score_shuf).pivot_table(index="unit", columns="method", values="gain")[METHODS]
    for u, row in gx.iterrows(): taus.append(dict(arm="X1", truth="Xenium", unit=u, tau=S9.taub(pan_x1[u], row.to_numpy())))
    for arm in ("Ysub", "B"):
        J = {u["unit"]: json.load(open(f"{OUT}/{arm}/{u['unit']}/unit.json")) for u in my(arm)}
        units_ok += [dict(arm=arm, unit=k, ok=v["gates"]["ok"]) for k, v in J.items()]
        pan = {k: [pd.read_parquet(f"{OUT}/{arm}/{k}/cells.parquet")[f"panel_{m}"].mean() for m in METHODS] for k in J}
        for tn in TRUTHS:
            rows = [dict(arm="B", unit=k, i=v["i"], s=v["s"], tissue=v["tissue"], method=m, score=v["score"][tn][m], score_shuf=v["score_shuf"][tn][m], n_kept=v["n_kept"])
                    for k, v in J.items() for m in METHODS]
            pn = pd.DataFrame(rows); pn.assign(arm=arm, truth=tn).to_csv(f"{RES}/A5_per_unit_{arm}_{tn}.csv", index=False)
            pa_ = pd.concat([X1, pn], ignore_index=True); pa_["gain"] = pa_.score - pa_.score_shuf
            out, S, bs = S9.a5_core(pa_, "gain", METHODS); A5v, A5s = out["A5"], out["A5_se"]
            out.update(esito="regge" if A5v - 2 * A5s >= -0.2 else ("non regge" if A5v + 2 * A5s < -0.2 else "incerta"),
                       gain_arm=dict(zip(METHODS, S["B"].mean(axis=0).tolist())), gain_X1=dict(zip(METHODS, S["X1"].mean(axis=0).tolist())),
                       tau_full_arm_X1=S9.taub(S["B"].mean(axis=0), S["X1"].mean(axis=0)))
            res["arms"][f"{arm}|{tn}"] = out; BS[f"{arm}|{tn}"] = bs
            for k, v in J.items():
                gn = [v["score"][tn][m] - v["score_shuf"][tn][m] for m in METHODS]; gm = dict(zip(METHODS, gn))
                taus.append(dict(arm=arm, truth=tn, unit=k, tau=S9.taub(pan[k], gn)))
                wins.append(dict(arm=arm, truth=tn, unit=k, cluster_gt_area=gm["E-cluster"] > gm["E-area"], b2c_gt_naive=gm["b2c"] > gm["E-naive"], b2c_gt_gene=gm["b2c"] > gm["E-gene"]))
                if tn != "Tr":
                    go = v["score"][tn]["oracle"] - v["score_shuf"][tn]["oracle"]; orc.append(dict(arm=arm, truth=tn, unit=k, gain_oracle=go, gain_best=max(gn), ok=go > max(gn)))
    for u, row in gx.iterrows():
        wins.append(dict(arm="X1", truth="Xenium", unit=u, cluster_gt_area=row["E-cluster"] > row["E-area"], b2c_gt_naive=row["b2c"] > row["E-naive"], b2c_gt_gene=row["b2c"] > row["E-gene"]))
    T = pd.DataFrame(taus); T.to_csv(f"{RES}/tau_counts_gain.csv", index=False); W = pd.DataFrame(wins); W.to_csv(f"{RES}/pair_wins.csv", index=False)
    O = pd.DataFrame(orc); O.to_csv(f"{RES}/oracle.csv", index=False); U = pd.DataFrame(units_ok); U.to_csv(f"{RES}/gates_units.csv", index=False)
    def diff(x, y):
        dd = BS[x][:, 2] - BS[y][:, 2]; d = res["arms"][x]["A5"] - res["arms"][y]["A5"]; se = float(dd.std(ddof=1))
        return dict(a=x, b=y, delta=float(d), se=se, lo=float(d - 2 * se), hi=float(d + 2 * se))
    pairs = [("Ysub|Te", "Ysub|Tr"), ("Ysub|Ti", "Ysub|Tr"), ("Ysub|Tx", "Ysub|Tr"), ("Ysub|Te", "Ysub|Tx"), ("Ysub|Te", "B|Te"), ("Ysub|Tx", "B|Tx"), ("Ysub|Ti", "B|Ti"), ("B|Te", "B|Tr")]
    res["diff"] = {f"{x} - {y}": diff(x, y) for x, y in pairs}
    g = {"G-REPRO_units": bool(U.ok.all()), "n_units": int(len(U)),
         "G-REPRO_Ysub_Tr_equals_C3": bool(max(abs(res["arms"]["Ysub|Tr"][k] - c3[k]) for k in ("T5", "S5c", "A5", "T5_se", "S5c_se", "A5_se")) < 1e-12),
         "G-REPRO_B_Tr_equals_S9": bool(max(abs(res["arms"]["B|Tr"][k] - s9[k]) for k in ("T5", "S5c", "A5", "T5_se", "S5c_se", "A5_se")) < 1e-12),
         "G-PAIR": bool(all(np.array_equal(BS[x][:, 0], BS["Ysub|Tr"][:, 0]) for x in BS)),
         "G-ORACLE": bool(O.ok.all()), "oracle_ok": f"{int(O.ok.sum())}/{len(O)}"}
    res["gates"] = g
    res["tau_counts_gain"] = {f"{a}|{t}": dict(mean=float(d.tau.mean()), n_ge_08=int((d.tau >= 0.8).sum()), n=int(len(d))) for (a, t), d in T.groupby(["arm", "truth"])}
    res["pair_wins"] = {f"{a}|{t}": {c: int(d[c].sum()) for c in ("cluster_gt_area", "b2c_gt_naive", "b2c_gt_gene")} | {"n": int(len(d))} for (a, t), d in W.groupby(["arm", "truth"])}
    json.dump(res, open(f"{RES}/A5.json", "w"), indent=1, default=float)
    pd.DataFrame({f"{n}_{c}": BS[n][:, j] for n in BS for j, c in enumerate(("T5", "S5c", "A5"))}).to_csv(f"{RES}/A5_boot.csv", index=False)
    print(json.dumps({"A5": {k: (round(v["A5"], 4), round(v["A5_se"], 4), v["esito"]) for k, v in res["arms"].items()},
                      "diff": {k: (round(v["delta"], 4), round(v["lo"], 4), round(v["hi"], 4)) for k, v in res["diff"].items()}, "gates": g}, indent=1))
    return all(v for k, v in g.items() if k.startswith("G-"))

if __name__ == "__main__" and sys.argv[1] == "summary":
    sys.exit(0 if summary() else 1)
