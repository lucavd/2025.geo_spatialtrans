"""tools/sonda/C4_A5.py - costruzione 4 (docs/costruzione/REGOLA_C4.md): A5 sui bracci Y0, Ygeo, Ypos con il codice di tools/sonda/C3_A5.py
(S8_A5.py invariato, verita' per cellula = territorio salvato). Riepilogo con a5_core di S9 per ogni braccio e differenze appaiate: a5_core estrae
divisioni e aree ricampionate con default_rng(20261201) in un ordine che non dipende dai dati, quindi la replica b e' la stessa per tutti i bracci
(cancello G-PAIR: colonna T5 delle repliche identica). Delta = A5(a) - A5(b); se = deviazione standard delle differenze replica per replica.
Uso: .venv-enact/bin/python -B tools/sonda/C4_A5.py unit <arm> <unit> | list <arm> ; .venv/bin/python -B tools/sonda/C4_A5.py summary"""
import sys, os, json, numpy as np, pandas as pd
M = "/mnt/micron/geo_spatialtrans"; ROOT = os.environ.get("C4_ROOT", f"{M}/C4_costr"); OUT = f"{ROOT}/A5"
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); RES = f"{REPO}/results/costruzione/C4"
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]; ARMS = ("Y0", "Ygeo", "Ypos")
my = lambda arm: [dict(arm=arm, unit=f"H2_{t}_{k}_k0", d=f"{ROOT}/runs/{arm}/H2_{t}_{k}_k0", i=i, s=0, tissue=t) for i, (t, k) in enumerate(UNITS)]

if __name__ == "__main__" and sys.argv[1] in ("unit", "list"):
    ARM = sys.argv[2]; assert ARM in ARMS; MY = my(ARM)
    sys.path.insert(0, f"{REPO}/tools/sonda"); import S8_A5 as A
    _units, _tx = A.units, A.truth_X1
    A.units = lambda: _units() + MY
    def truth_dispatch(u, bins, gp_ids):
        if u["arm"] != ARM: return _tx(u, bins, gp_ids)
        _, genes, X = A.load(u["d"]); tb = np.flatnonzero(bins.in_tissue.to_numpy()); gix = pd.Series(np.arange(len(genes)), index=genes)
        gpi = gix.reindex(gp_ids).to_numpy().astype(np.int64); terr = np.load(f"{u['d']}/territory.npy"); n = int(terr.max())
        labels = np.arange(1, n + 1); Tt = A.group_sum(terr[tb], X[tb][:, gpi], labels); lab = bins.label.to_numpy()
        g = dict(n_cells=n, terr_covers_tissue=bool((terr[tb] > 0).all()), nuclei_in_own_territory=bool((lab[lab > 0] == terr[lab > 0]).all()),
                 umi_out=float(X[np.flatnonzero(~bins.in_tissue.to_numpy().astype(bool))].sum()))
        g["ok"] = g["terr_covers_tissue"] and g["nuclei_in_own_territory"] and g["umi_out"] == 0; return labels, Tt, g
    A.truth_X1 = truth_dispatch
    if sys.argv[1] == "list": print("\n".join(u["unit"] for u in MY)); sys.exit(0)
    print(A.run_unit(ARM, sys.argv[3], OUT))

if __name__ == "__main__" and sys.argv[1] == "summary":
    os.chdir(REPO); sys.path.insert(0, "tools/sonda"); import S9_A as S9
    ref = json.load(open("results/sonda/S8/A5.json")); METHODS = ref["methods"]; p8 = pd.read_csv("results/sonda/S8/per_unit.csv")
    X1 = p8[p8.arm == "X1"].copy(); ps = pd.read_csv("results/costruzione/C3/A5_per_unit_Ysub.csv").assign(arm="B"); c3 = json.load(open("results/costruzione/C3/A5_Ysub.json"))
    os.makedirs(RES, exist_ok=True); res = {"rule": "docs/costruzione/REGOLA_C4.md", "methods": METHODS, "arms": {}}; BS = {}; tabs = {}
    def run_arm(name, pn):
        pa_ = pd.concat([X1, pn], ignore_index=True); pa_["gain"] = pa_.score - pa_.score_shuf
        out, S, bs = S9.a5_core(pa_, "gain", METHODS); A5, A5s = out["A5"], out["A5_se"]
        out.update(esito="regge" if A5 - 2 * A5s >= -0.2 else ("non regge" if A5 + 2 * A5s < -0.2 else "incerta"),
                   gain_arm=dict(zip(METHODS, S["B"].mean(axis=0).tolist())), gain_X1=dict(zip(METHODS, S["X1"].mean(axis=0).tolist())),
                   tau_full_arm_X1=S9.taub(S["B"].mean(axis=0), S["X1"].mean(axis=0)))
        BS[name] = bs; res["arms"][name] = out; return out
    run_arm("Ysub", ps); gates = {}
    for arm in ARMS:
        rows = []; gt = []
        for u in my(arm):
            j = json.load(open(f"{OUT}/{arm}/{u['unit']}/unit.json")); gt.append(bool(j["g_truth"]["ok"]))
            for m in METHODS: rows.append(dict(arm="B", unit=u["unit"], i=u["i"], s=0, tissue=u["tissue"], method=m, score=j["score"][m], score_shuf=j["score_shuf"][m], n_kept=j["n_kept"]))
        pn = pd.DataFrame(rows); pn.assign(arm=arm).to_csv(f"{RES}/A5_per_unit_{arm}.csv", index=False); tabs[arm] = pn; run_arm(arm, pn); gates[f"G_TRUTH_{arm}"] = bool(all(gt))
    a = tabs["Y0"].sort_values(["unit", "method"]).reset_index(drop=True); b = ps.sort_values(["unit", "method"]).reset_index(drop=True)
    gates["G-A5ID_Y0_equals_Ysub"] = bool(np.array_equal(a[["score", "score_shuf", "n_kept"]].to_numpy(), b[["score", "score_shuf", "n_kept"]].to_numpy()))
    gates["G-A5ID_Ysub_equals_C3"] = bool(max(abs(res["arms"]["Ysub"][k] - c3[k]) for k in ("T5", "S5c", "A5", "T5_se", "S5c_se", "A5_se")) < 1e-12)
    gates["G-PAIR"] = bool(all(np.array_equal(BS[x][:, 0], BS["Ysub"][:, 0]) for x in BS))
    def diff(x, y):
        dd = BS[x][:, 2] - BS[y][:, 2]; d = res["arms"][x]["A5"] - res["arms"][y]["A5"]; se = float(dd.std(ddof=1))
        return dict(a=x, b=y, delta=float(d), se=se, lo=float(d - 2 * se), hi=float(d + 2 * se), share_boot_pos=float(np.mean(dd > 0)))
    res["diff"] = {f"{x}-{y}": diff(x, y) for x, y in (("Ygeo", "Ysub"), ("Ygeo", "Ypos"), ("Ypos", "Ysub"))}
    res["gates"] = gates; res["piece_rule_A5"] = bool(res["diff"]["Ygeo-Ysub"]["lo"] > 0); res["CP-SHAPE_pass"] = bool(res["diff"]["Ygeo-Ypos"]["lo"] > 0)
    json.dump(res, open(f"{RES}/A5.json", "w"), indent=1)
    pd.DataFrame({f"{n}_{c}": BS[n][:, j] for n in BS for j, c in enumerate(("T5", "S5c", "A5"))}).to_csv(f"{RES}/A5_boot.csv", index=False)
    print(json.dumps({"A5": {k: (v["A5"], v["A5_se"], v["esito"]) for k, v in res["arms"].items()}, "diff": res["diff"], "gates": gates}, indent=1))
