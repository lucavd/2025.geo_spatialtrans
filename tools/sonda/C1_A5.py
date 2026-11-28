"""tools/sonda/C1_A5.py - costruzione 1 (docs/costruzione/REGOLA_C1.md): A5 sul braccio Ynuc con il codice di tools/sonda/S8_A5.py
invariato (ENACT 0.2.5, quattro regole, piu' bin2cell da S8_b2c.py), un seme (k0); verita' per cellula = somma dei conteggi sul territorio
salvato dalla simulazione (territory.npy), che contiene tutti gli UMI della cellula. Lato X1: per unita' di S8 senza ricalcolo.
Riepilogo con a5_core di tools/sonda/S9_A.py (guadagno sulla verita' permutata), Ynuc al posto di B; cancello G-A5ID: a5_core sulla tabella
di S8 ritrova results/sonda/S9/A5_gain.json (1e-12).
Uso: .venv-enact/bin/python -B tools/sonda/C1_A5.py unit <unit> | list ; .venv/bin/python -B tools/sonda/C1_A5.py summary"""
import sys, os, json, numpy as np, pandas as pd
M = "/mnt/micron/geo_spatialtrans"; ROOT = os.environ.get("C1_ROOT", f"{M}/C1_costr"); OUT = f"{ROOT}/A5"
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); RES = f"{REPO}/results/costruzione/C1"
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
MY = [dict(arm="Ynuc", unit=f"H2_{t}_{k}_k0", d=f"{ROOT}/runs/Ynuc/H2_{t}_{k}_k0", i=i, s=0, tissue=t) for i, (t, k) in enumerate(UNITS)]

if __name__ == "__main__" and sys.argv[1] in ("unit", "list"):
    sys.path.insert(0, f"{REPO}/tools/sonda"); import S8_A5 as A
    _units, _tx = A.units, A.truth_X1
    A.units = lambda: _units() + MY
    def truth_dispatch(u, bins, gp_ids):
        if u["arm"] != "Ynuc": return _tx(u, bins, gp_ids)
        _, genes, X = A.load(u["d"]); tb = np.flatnonzero(bins.in_tissue.to_numpy()); gix = pd.Series(np.arange(len(genes)), index=genes)
        gpi = gix.reindex(gp_ids).to_numpy().astype(np.int64); terr = np.load(f"{u['d']}/territory.npy"); n = int(terr.max())
        labels = np.arange(1, n + 1); Tt = A.group_sum(terr[tb], X[tb][:, gpi], labels); lab = bins.label.to_numpy()
        g = dict(n_cells=n, terr_covers_tissue=bool((terr[tb] > 0).all()), nuclei_in_own_territory=bool((lab[lab > 0] == terr[lab > 0]).all()),
                 umi_out=float(X[np.flatnonzero(~bins.in_tissue.to_numpy().astype(bool))].sum()))
        g["ok"] = g["terr_covers_tissue"] and g["nuclei_in_own_territory"] and g["umi_out"] == 0; return labels, Tt, g
    A.truth_X1 = truth_dispatch
    if sys.argv[1] == "list": print("\n".join(u["unit"] for u in MY)); sys.exit(0)
    print(A.run_unit("Ynuc", sys.argv[2], OUT))

if __name__ == "__main__" and sys.argv[1] == "summary":
    os.chdir(REPO); sys.path.insert(0, "tools/sonda"); import S9_A as S9
    ref = json.load(open("results/sonda/S8/A5.json")); METHODS = ref["methods"]; p8 = pd.read_csv("results/sonda/S8/per_unit.csv"); p8["gain"] = p8.score - p8.score_shuf
    chk, _, _ = S9.a5_core(p8, "gain", METHODS); r9 = json.load(open("results/sonda/S9/A5_gain.json"))
    gid = max(abs(chk[k] - r9[k]) for k in ("T5", "S5c", "A5", "T5_se", "S5c_se", "A5_se"))
    rows = []; gates = []; genact = []
    for u in MY:
        j = json.load(open(f"{OUT}/Ynuc/{u['unit']}/unit.json")); gates.append(bool(j["g_truth"]["ok"])); genact.append(j["g_enact"])
        for m in METHODS: rows.append(dict(arm="B", unit=u["unit"], i=u["i"], s=0, tissue=u["tissue"], method=m, score=j["score"][m], score_shuf=j["score_shuf"][m], n_kept=j["n_kept"]))
    pn = pd.DataFrame(rows); pn.assign(arm="Ynuc").to_csv(f"{RES}/A5_per_unit.csv", index=False)
    pa_ = pd.concat([p8[p8.arm == "X1"], pn], ignore_index=True); pa_["gain"] = pa_.score - pa_.score_shuf
    out, S, BS = S9.a5_core(pa_, "gain", METHODS); T5, T5s, A5, A5s = out["T5"], out["T5_se"], out["A5"], out["A5_se"]
    es = "regge" if A5 - 2 * A5s >= -0.2 else ("non regge" if A5 + 2 * A5s < -0.2 else "incerta")
    out.update(esito=es, methods=METHODS, gain_Ynuc=dict(zip(METHODS, S["B"].mean(axis=0).tolist())), gain_X1=dict(zip(METHODS, S["X1"].mean(axis=0).tolist())),
               gain_B_S9=r9["gain_B"], tau_full_Ynuc_X1=S9.taub(S["B"].mean(axis=0), S["X1"].mean(axis=0)), G_A5ID_maxdiff=float(gid), G_A5ID_pass=bool(gid < 1e-12),
               G_TRUTH_pass=bool(all(gates)), g_enact_units=genact, n_units=len(MY))
    json.dump(out, open(f"{RES}/A5.json", "w"), indent=1); print(json.dumps(out, indent=1))
