"""tools/generalita/CK_test.py - prova sigillata su rene e fegato: controlli dei wrapper che non leggono dati sigillati (etichette, cartelle,
liste della catena, registro delle sovrascritture, sostituzioni contate, controllo dei percorsi di scrittura, formula dello sfasamento contro
tools/costruzione/C8_common.py su valori noti, lettura dei cancelli, tabella degli esiti). Ogni tessuto gira in un processo a parte (i moduli
congelati si importano con le radici del tessuto). Nessun file scritto nel repository (file temporanei in una cartella di sistema).
Stampa PASS/FAIL per asserzione e RESULT n/m PASS. Uso: .venv/bin/python -B tools/generalita/CK_test.py"""
import os, sys, json, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); M = "/mnt/micron/geo_spatialtrans"

def part(tissue):
    sys.path.insert(0, HERE); import CK_common as CK
    R = []
    def check(name, ok): R.append((f"{tissue}: {name}", bool(ok)))
    if tissue in ("kidney", "liver"):
        V, T, S = CK.KEYS[tissue]["V"], CK.KEYS[tissue]["T"], CK.KEYS[tissue]["S"]; base = f"{M}/CK_run/{tissue}"
        check("chiavi", (V, T, S) == (("KV", "KT", "KS") if tissue == "kidney" else ("LV", "LT", "LS")))
        check("radici", CK.ROOT == base and CK.RES.endswith(f"results/generalita/CK/{tissue}") and CK.RT["REF"] == f"{base}/ref" and CK.RT["V"] == base)
        check("etichette V, T, B, Ysub, Yreg", CK.label("V", 0) == f"{V}_tumour_1" and CK.label("T", 4) == f"{T}_tumour_5" and CK.label("B", 2, 1) == f"{V}_tumour_3_k1"
              and CK.label("Ysub", 1) == f"{V}_tumour_2" and CK.label("Yreg", 3) == f"{V}_tumour_4")
        check("cartelle", CK.run_dir("V", 0) == f"{base}/runs/V/{V}_tumour_1" and CK.run_dir("P", 1) == f"{base}/runs/P/{V}_tumour_2"
              and CK.run_dir("T", 2) == f"{base}/runs/T/{T}_tumour_3" and CK.run_dir("S", 3) == f"{base}/runs/S/{S}_tumour_4"
              and CK.run_dir("B", 4, 1) == f"{base}/runs/B/{V}_tumour_5_k1" and CK.run_dir("Ysub", 0) == f"{base}/runs/Ysub/H2_tumour_1_k0"
              and CK.run_dir("Yreg", 4) == f"{base}/runs/Yreg/H2_tumour_5_k0" and CK.alias_dir(2) == f"{base}/runs/V/H2_tumour_3")
        J = {a: CK.jobs(a) for a in ("V", "T", "P", "B", "Ysub", "Yreg")}
        check("liste: righe per braccio (5, 5, 5, 10, 5, 5)", [len(J[a]) for a in J] == [5, 5, 5, 10, 5, 5])
        check("liste: lato e insieme", all(r[4] == "real" for a in "VTP" for r in J[a]) and all(r[4] == "simr" for a in ("B", "Ysub", "Yreg") for r in J[a])
              and {r[5] for r in J["T"]} == {T} and [r[6] for r in J["B"]] == ["0", "1"] * 5 and all(r[3] == "tumour" for a in J for r in J[a]))
        import re, pandas as pd
        units = [r[1] for a in J for r in J[a]]; un = [u.rsplit("_k", 1)[0] if u.endswith(("_k0", "_k1")) else u for u in units]
        ar = pd.Series(un).str.extract(r"_(tumour|stroma)_(\d+)$")
        check("tabelle: area k dall'etichetta (S3_table, S3c_D.load)", ar.notna().all().all() and sorted(set(ar[1].astype(int))) == [1, 2, 3, 4, 5]
              and len(set(r[1] for r in J["B"])) == 10)
        C = CK.patch_S3_common()
        check("S3_common.SEC: tre chiavi sulla stessa cartella", all(C.SEC[k] == CK.SECDIR[tissue] for k in (V, T, S)))
        check("S3_common.bdir delle chiavi nuove e del polmone", C.bdir(T, "002") == f"{CK.SECDIR[tissue]}/binned_outputs_x/binned_outputs/square_002um"
              and C.bdir("H2", "008") == f"{M}/data_lung/H2/visium/binned/binned_outputs/square_008um")
        check("S3_common.image: un solo .btf della cartella", C.image(V).startswith(CK.SECDIR[tissue] + "/") and C.image(V).endswith("_tissue_image.btf"))
        check("S3_common.guard senza meta' tenuta da parte", getattr(C.guard, "ck", None) == "none" and C.guard([1.0, 5.0], 0.0) == 5.0)
        C3S = CK.patch_C3()
        check("C3_sim_sub: radici", C3S.S.S3 == base and C3S.S.PAR == f"{base}/B" and C3S.C1.ROOT == f"{base}/C1" and C3S.ROOT == base and C3S.PARD == f"{base}/params"
              and C3S.S.ROOT == base)
        check("registro OVR: tipi e scritture sotto CK_ROOT", CK.writes_ok() and CK.OVR["C3_sim_sub.PARD"][0] == "write" and CK.OVR["S4_sim_arms.S3"][0] == "data"
              and all(k in CK.OVR for k in ("S3_common.SEC", "S3_common.bdir", "S3_common.image", "S3_common.guard", "C1_sim_nuc.ROOT")))
        check("unita' 0..4 = tumour 1..5 della conferma (semi)", [C3S.S.UNITS[i] for i in range(5)] == CK.UNITS)
        for p in (CK.P_EXPORT, CK.P_BPARAMS, CK.P_H):
            src = CK.subst_source(p); compile(src, p, "exec")
            check(f"sostituzioni contate in {os.path.basename(p)}", all(v == 1 for v in CK.SUBST[os.path.relpath(p, CK.REPO)].values())
                  and len(CK.SUBST[os.path.relpath(p, CK.REPO)]) == len(CK.REPL[p]))
        bad = []
        for p in (f"{M}/CF_run/x", f"{M}/C8_run/lung/x", f"{M}/data_holdout/x", f"{CK.REPO}/results/conferma/x", f"{CK.REPO}/results/generalita/areas/x",
                  f"{CK.REPO}/results/generalita/CK/areas_x.csv", f"{M}/CK_run/frozen_check/x" if tissue == "kidney" else f"{M}/CK_run/kidney/x"):
            try: CK.out(p); bad.append(p)
            except AssertionError: pass
        check("percorsi di scrittura: rifiutati fuori radice", not bad)
        try: CK.gate_path("x.json"); gp = False
        except AssertionError: gp = True
        check("percorsi di scrittura: ammessi CK_ROOT, CK_RES e file di cancello", gp and CK.out(f"{base}/runs/x") and CK.out(f"{CK.RES}/x.json")
              and CK.out(CK.gate_path(f"G-TILE_{tissue}.json")).endswith(f"results/generalita/CK/G-TILE_{tissue}.json"))
        C8 = CK.import_C8()
        check("C8_common importato con C7_ROOT = CK_ROOT", C8.C7.ROOT == base and C8.C7.RES == f"{base}/c7_res")
        ok = all(CK.shift_bins(*C8.loo(t)[i]) == C8.shift_bins(t, "Yreg", i) and CK.shift_bins(*C8.loo(t)[i], frac=0.5) == C8.shift_bins(t, "Yreg_half", i)
                 for t in ("lung",) for i in range(10)) and all(CK.shift_bins(*C8.loo("colon")[i]) == C8.shift_bins("colon", "Yreg", i) for i in range(10))
        check("sfasamento: (dr, dc) = C8_common.shift_bins sulle 20 aree di C8 (Yreg e Yreg_half)", ok)
        known = {-8.0: 4, 3.0: -2, -3.0: 1, 1.0: -1, 0.99: 0, -1.0: 0, -1.01: 1, 9.0: -5, -9.0: 4}
        check("sfasamento: valori noti (-floor(s / 2 + 0,5))", all(CK.shift_bins(s, s) == (v, v) and -C8.rnd(s / 2) == v for s, v in known.items()))
        check("sfasamento: lung unita' 0 = dr 4, dc 2 di C8_run", CK.shift_bins(*C8.loo("lung")[0]) == (4, 2))
        ff = CK.frozen_files()
        check("file congelati", all(f in ff for f in ("tools/sonda/C1_params.py", "tools/sonda/S3_export.py", "tools/costruzione/C8_common.py", "tools/costruzione/C8_shiftest.py",
                                                    "tools/costruzione/C7_common.py", "tools/generalita/CG_common.py", "tools/generalita/CG_run.sh", "tools/F3.1_rctd.R"))
              and not any(os.path.basename(f).startswith("CK_") for f in ff))
        with tempfile.TemporaryDirectory() as td:
            def w(n, o): p = f"{td}/{n}"; json.dump(o, open(p, "w")); return p
            a1, a2, a3, a4 = w("a.json", {"pass": True}), w("b.json", {"pass": {"hlca": True, "kidney": True, "liver": False}}), w("c.json", {"G-AREAS": {"pass": True}}), w("d.json", {"pass": "yes"})
            check("lettura dei cancelli", CK.gate_ok(a1, tissue) and CK.gate_ok(a2, "kidney") and not CK.gate_ok(a2, "liver") and CK.gate_ok(a3, tissue)
                  and not CK.gate_ok(a4, tissue) and not CK.gate_ok(f"{td}/none.json", tissue))
        import CK_D
        SC = CK_D.patch_SC(); import numpy as np
        check("metro: SC.TIS e SC.GROUPS del compartimento unico", SC.TIS == ("tumour",) and SC.GROUPS == {"tumour+stroma": ("tumour",)}
              and list(SC.boot_idx(np.random.default_rng(SC.SEED), 3)) == ["tumour"])
        check("esiti: regola 1", CK_D.esito_int(0.1, 0.9, 1.0) == "regge" and CK_D.esito_int(1.1, 2.0, 1.0) == "non regge" and CK_D.esito_int(0.5, 1.5, 1.0) == "incerta")
        check("esiti: tabella A/B/C", [CK_D.esito_of(r1, r2) for r1, r2 in (("regge", True), ("incerta", True), ("non regge", True), ("regge", False), ("incerta", False))]
              == ["A", "B", "B", "C", "C"])
    else:   # lung: radici di G-FROZEN
        check("radici della conferma in sola lettura", CK.RT["V"] == f"{M}/CF_run" and CK.RT["BPAR"] == f"{M}/CF_run/B" and CK.RT["PARD"] == f"{M}/CF_run/params"
              and CK.RT["REF"] == f"{M}/S3_sonda/ref" and CK.ROOT == f"{M}/CK_run/frozen_check")
        check("etichette e cartelle della conferma e di C8", CK.label("Ysub", 0) == "H2c_tumour_1" and CK.run_dir("V", 0) == f"{M}/CF_run/runs/V/H2_tumour_1"
              and CK.run_dir("Ysub", 0) == f"{M}/CK_run/frozen_check/runs/Ysub/H2_tumour_1_k0" and CK.run_dir("Yreg", 0) == f"{M}/CK_run/frozen_check/runs/Yreg/H2_tumour_1_k0")
        j = CK.jobs("Ysub", [0])[0] + CK.jobs("Yreg", [0])[0]
        check("liste della catena come CF e C8", j == ("Ysub", "H2c_tumour_1", f"{M}/CK_run/frozen_check/runs/Ysub/H2_tumour_1_k0", "tumour", "simr", "Ysub", "0",
                                                       "Yreg", "H2c_tumour_1", f"{M}/CK_run/frozen_check/runs/Yreg/H2_tumour_1_k0", "tumour", "simr", "Yreg", "0"))
        C3S = CK.patch_C3()
        check("C3_sim_sub: PARD della conferma come dato", CK.OVR["C3_sim_sub.PARD"] == ("data", f"{M}/CF_run/params") and CK.writes_ok())
        C = CK.patch_S3_common()
        check("S3_common: funzioni e guardia originali", C.guard is C._ck_orig["guard"] and C.bdir is C._ck_orig["bdir"])
    return R

if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--part":
        print("CKTEST " + json.dumps(part(sys.argv[2]))); sys.exit(0)
    res = []
    for t in ("kidney", "liver", "lung"):
        env = {k: v for k, v in os.environ.items() if k not in ("CK_ROOT", "CK_RES", "C7_ROOT", "C7_RES", "S3_BPAR", "C1_ROOT", "C3_ROOT", "S3_ROOT")}
        env["CK_TISSUE"] = t
        p = subprocess.run([sys.executable, "-B", os.path.abspath(__file__), "--part", t], capture_output=True, text=True, env=env)
        ln = [l for l in p.stdout.splitlines() if l.startswith("CKTEST ")]
        if p.returncode != 0 or not ln: res.append((f"{t}: processo di prova", False)); print(p.stderr[-800:]); continue
        res += [tuple(x) for x in json.loads(ln[-1][7:])]
    for n, ok in res: print(("PASS " if ok else "FAIL ") + n)
    print(f"RESULT {sum(ok for _, ok in res)}/{len(res)} PASS"); sys.exit(0 if all(ok for _, ok in res) else 1)
