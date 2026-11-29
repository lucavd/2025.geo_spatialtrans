"""tools/sonda/C2_A5.py - costruzione 2 (docs/costruzione/REGOLA_C2.md): A5 su un braccio di C2 (Ymix, Ycp) con il codice di
tools/sonda/C1_A5.py (S8_A5.py invariato, verita' per cellula = territorio salvato), uscite per braccio. Riepilogo con a5_core di S9.
Uso: .venv-enact/bin/python -B tools/sonda/C2_A5.py unit <arm> <unit> | list <arm> ; .venv/bin/python -B tools/sonda/C2_A5.py summary <arm>"""
import sys, os, json, numpy as np, pandas as pd
M = "/mnt/micron/geo_spatialtrans"; ROOT = os.environ.get("C2_ROOT", f"{M}/C2_costr"); OUT = f"{ROOT}/A5"
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); RES = f"{REPO}/results/costruzione/C2"
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
ARM = sys.argv[2] if sys.argv[1] in ("list", "summary") else sys.argv[2]; assert ARM in ("Ymix", "Ycp")
MY = [dict(arm=ARM, unit=f"H2_{t}_{k}_k0", d=f"{ROOT}/runs/{ARM}/H2_{t}_{k}_k0", i=i, s=0, tissue=t) for i, (t, k) in enumerate(UNITS)]

if __name__ == "__main__" and sys.argv[1] in ("unit", "list"):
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
    ref = json.load(open("results/sonda/S8/A5.json")); METHODS = ref["methods"]; p8 = pd.read_csv("results/sonda/S8/per_unit.csv"); p8["gain"] = p8.score - p8.score_shuf
    chk, _, _ = S9.a5_core(p8, "gain", METHODS); r9 = json.load(open("results/sonda/S9/A5_gain.json")); c1 = json.load(open("results/costruzione/C1/A5.json"))
    gid = max(abs(chk[k] - r9[k]) for k in ("T5", "S5c", "A5", "T5_se", "S5c_se", "A5_se"))
    rows = []; gates = []; genact = []
    for u in MY:
        j = json.load(open(f"{OUT}/{ARM}/{u['unit']}/unit.json")); gates.append(bool(j["g_truth"]["ok"])); genact.append(j["g_enact"])
        for m in METHODS: rows.append(dict(arm="B", unit=u["unit"], i=u["i"], s=0, tissue=u["tissue"], method=m, score=j["score"][m], score_shuf=j["score_shuf"][m], n_kept=j["n_kept"]))
    pn = pd.DataFrame(rows); os.makedirs(RES, exist_ok=True); pn.assign(arm=ARM).to_csv(f"{RES}/A5_per_unit_{ARM}.csv", index=False)
    pa_ = pd.concat([p8[p8.arm == "X1"], pn], ignore_index=True); pa_["gain"] = pa_.score - pa_.score_shuf
    out, S, BS = S9.a5_core(pa_, "gain", METHODS); A5, A5s = out["A5"], out["A5_se"]
    es = "regge" if A5 - 2 * A5s >= -0.2 else ("non regge" if A5 + 2 * A5s < -0.2 else "incerta")
    out.update(arm=ARM, esito=es, methods=METHODS, gain_arm=dict(zip(METHODS, S["B"].mean(axis=0).tolist())), gain_X1=dict(zip(METHODS, S["X1"].mean(axis=0).tolist())),
               gain_Ynuc_C1=c1["gain_Ynuc"], tau_full_arm_X1=S9.taub(S["B"].mean(axis=0), S["X1"].mean(axis=0)), G_A5ID_maxdiff=float(gid), G_A5ID_pass=bool(gid < 1e-12),
               G_TRUTH_pass=bool(all(gates)), g_enact_units=genact, n_units=len(MY))
    json.dump(out, open(f"{RES}/A5_{ARM}.json", "w"), indent=1); print(json.dumps({k: out[k] for k in ("arm", "A5", "A5_se", "esito", "S5c", "T5", "G_A5ID_pass", "G_TRUTH_pass")}))
