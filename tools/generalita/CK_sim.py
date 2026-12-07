"""tools/generalita/CK_sim.py - prova sigillata su rene e fegato (docs/costruzione/REGOLA_C11.md, «Bracci» Yreg e Ysub, «Cancelli» G-STAB,
G-REC): profilo intorno al nucleo, sottotipi, simulatore congelato (tools/sonda/C1_params.py, C3_sim_sub.py, S4_sim_arms.py, S6_sim_types.py,
C1_sim_nuc.py invariati, con CK_common.patch_C3), sfasamento della sezione (tools/costruzione/C8_shiftest.py invariato) e spostamento delle
etichette dei nuclei (tools/costruzione/C8_common.apply invariata).
  nucprof [dir]  C1_params.profile sulle 5 aree V (compartimento tumour): <dir|radice C1>/params/nuc_profile_tumour.json (JSON come CG_sim.py
                 nucprof; in lung le aree V della conferma, controllo positivo contro CF_run/C1)
  fit            sottotipi: C3_sim_sub.fit_unit sulle 5 aree (i = 0..4; sorgente = area V successiva, k -> k mod 5 + 1), Pool(5), in <CK_ROOT>/params
  sim <W> [i,..] Ysub: C3_sim_sub._one(("Ysub", i, 0)) -> <CK_ROOT>/runs/Ysub/H2_tumour_<k>_k0 (semi della conferma: dipendono solo da i)
  shift [W]      C8_shiftest.areas sulle 5 aree S (cartelle runs/S/<KS>_tumour_<k>, bootstrap 200 come in C8): <CK_RES>/shift_S.csv; sfasamento
                 della sezione = mediana per asse delle stime puntuali; (dr, dc) = -floor(s / 2 + 0,5) (CK_common.shift_bins, segno -1, frazione 1);
                 G-STAB: |mediana(S 1-3) - mediana(S 3-5)| <= 2 um per asse (aree 11-13 e 13-15). Uscite <CK_RES>/shift.json, G-STAB.json (esce 1 se fallisce)
  shiftpos       lung: lo stesso percorso dello stimatore su CF_run/runs/V/H2_tumour_1 (stima puntuale) contro la revisione di C7 (grev_area_shifts.csv)
  yreg [i,..]    Yreg: copia di Ysub con le etichette dei nuclei spostate di (dr, dc) (C8_common.apply, tipo sim; cartella .tmp poi rinomina, come
                 C8_run.sh). kidney/liver: (dr, dc) da <CK_RES>/shift.json; lung: s = C8_common.loo("lung")[i] (stessa ricetta di C8)
  grec [W]       G-REC come tools/costruzione/C8_grec.py: stima puntuale (nboot = 0) sulle 5 aree Yreg, atteso (-2 dr, -2 dc); passa se
                 |mediana(stima) - mediana(atteso)| <= 1 um su righe e colonne. Uscite <CK_RES>/grec.csv, G-REC.json (esce 1 se fallisce)
Uso: .venv/bin/python -B tools/generalita/CK_sim.py <nucprof|fit|sim|shift|shiftpos|yreg|grec> [..]"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CK_common as CK
from multiprocessing import Pool
CK.check_layout(); a = sys.argv[1:]
G_STAB_UM, G_REC_UM = 2.0, 1.0

def se_one(d):
    import C8_shiftest as SE
    L, U, _ = SE.load(d); e = SE.analyse(L, U, nboot=0)[0]; return dict(area=d, s_row=float(e["s_row"]), s_col=float(e["s_col"]))
def section_shift(rows):
    import numpy as np
    return float(np.median([r["s_row"] for r in rows])), float(np.median([r["s_col"] for r in rows]))

if a[0] == "nucprof":
    d = a[1] if len(a) > 1 else CK.RT["C1"]
    if not CK.LUNG: assert d == CK.RT["C1"]
    CK.out(f"{d}/x"); os.environ["C1_ROOT"] = d; import C1_params as C1P      # import: os.chdir(REPO) e makedirs sotto C1_ROOT (C1_params.py:11-14)
    pat = CK.RT["V"] + "/runs/V/" + CK.DPFX + "_{t}_{k}"; src = f"V ({CK.DPFX}), 5 areas, in_reg"
    pV = C1P.profile(pat, CK.COMP)
    json.dump(dict(pV, tissue=CK.COMP, source=src), open(CK.out(f"{d}/params/nuc_profile_{CK.COMP}.json"), "w"), indent=1)
    print(json.dumps({"nuc_profile": f"{d}/params/nuc_profile_{CK.COMP}.json"}), flush=True); sys.exit(0)

if a[0] in ("fit", "sim"):
    C3S = CK.patch_C3(); CK.writes_ok()
    print(json.dumps({"tissue": CK.TISSUE, "S4.S3": C3S.S.S3, "S4.PAR": C3S.S.PAR, "C1.ROOT": C3S.C1.ROOT, "C3.ROOT": C3S.ROOT, "C3.PARD": C3S.PARD}), flush=True)
    CK.out(f"{C3S.ROOT}/runs/Ysub/x")
    if a[0] == "fit":
        assert not CK.LUNG; CK.out(f"{C3S.PARD}/x")
        with Pool(5) as p:
            for r in p.imap_unordered(C3S.fit_unit, range(len(CK.UNITS))): print(r.split(" K=")[0], flush=True)
    else:
        W = int(a[1]); ii = list(range(len(CK.UNITS))) if len(a) < 3 else [int(v) for v in a[2].split(",")]
        for i in ii: assert os.path.exists(f"{C3S.PARD}/sub_{i}.npz"), f"sottotipi mancanti: {C3S.PARD}/sub_{i}.npz"
        with Pool(max(1, min(W, len(ii)))) as p:
            for r in p.imap_unordered(C3S._one, [("Ysub", i, 0) for i in ii]): print(r.split(" cells")[0], flush=True)
    sys.exit(0)

if a[0] == "shift":
    assert not CK.LUNG; import pandas as pd
    sys.path.insert(0, CK.COSTR); import C8_shiftest as SE
    dirs = [CK.run_dir("S", i) for i in range(len(CK.UNITS))]
    for d in dirs: assert os.path.exists(f"{d}/bins.parquet") and os.path.exists(f"{d}/X.parquet"), d
    outp = CK.out(f"{CK.RES}/shift_S.csv")
    if not os.path.exists(outp): SE.areas(dirs, outp)                          # stampa s_row, s_col per area (log del driver)
    D = pd.read_csv(outp); assert list(D.area) == dirs, list(D.area)
    rows = D[["area", "s_row", "s_col"]].to_dict("records"); sr, sc = section_shift(rows); dr, dc = CK.shift_bins(sr, sc)
    a13, a35 = section_shift(rows[0:3]), section_shift(rows[2:5])
    g = {"rule": "docs/costruzione/REGOLA_C11.md «Cancelli» G-STAB", "median_S1_3": a13, "median_S3_5": a35,
         "dev_row_um": abs(a13[0] - a35[0]), "dev_col_um": abs(a13[1] - a35[1]), "limit_um": G_STAB_UM}
    g["pass"] = bool(g["dev_row_um"] <= G_STAB_UM and g["dev_col_um"] <= G_STAB_UM)
    sh = {"rule": "docs/costruzione/REGOLA_C11.md «Bracci» Yreg", "estimator": "tools/costruzione/C8_shiftest.py areas (stime puntuali s_row, s_col)",
          "areas": dirs, "s_row_um": sr, "s_col_um": sc, "sign": CK.SHIFT_SIGN, "fraction": CK.SHIFT_FRAC, "dr": dr, "dc": dc,
          "imposed_row_um": -2.0 * dr, "imposed_col_um": -2.0 * dc, "G_STAB_pass": g["pass"]}
    CK.dump(sh, f"{CK.RES}/shift.json"); CK.dump(g, f"{CK.RES}/G-STAB.json")
    print(json.dumps({"G-STAB": g["pass"], "dr": dr, "dc": dc}), flush=True); sys.exit(0 if g["pass"] else 1)

if a[0] == "shiftpos":
    assert CK.LUNG; import pandas as pd
    sys.path.insert(0, CK.COSTR)
    d = f"{CK.CF}/runs/V/H2_tumour_1"; r = se_one(d)
    G = pd.read_csv(f"{CK.REPO}/results/costruzione/C7/grev/grev_area_shifts.csv").set_index("area").loc["CF_run/runs/V/H2_tumour_1"]
    g = dict(area=d, s_row=r["s_row"], s_col=r["s_col"], grev_s_row=float(G.s_row), grev_s_col=float(G.s_col),
             max_abs_dev=float(max(abs(r["s_row"] - G.s_row), abs(r["s_col"] - G.s_col))))
    g["pass"] = bool(g["max_abs_dev"] <= 1e-9); CK.dump(g, f"{CK.ROOT}/shiftpos/shiftpos.json"); print(json.dumps({"shiftpos": g["pass"], "dev": g["max_abs_dev"]})); sys.exit(0)

if a[0] == "yreg":
    import shutil
    C8 = CK.import_C8(); ii = list(range(len(CK.UNITS))) if len(a) < 2 else [int(v) for v in a[1].split(",")]
    if CK.LUNG:
        L = C8.loo("lung"); sh = {i: CK.shift_bins(*L[i]) for i in ii}
        for i in ii: assert sh[i] == C8.shift_bins("lung", "Yreg", i), (i, sh[i], C8.shift_bins("lung", "Yreg", i))
    else:
        S = json.load(open(f"{CK.RES}/shift.json")); assert S["G_STAB_pass"], "G-STAB fallito: Yreg non si simula"
        assert (S["dr"], S["dc"]) == CK.shift_bins(S["s_row_um"], S["s_col_um"]); sh = {i: (S["dr"], S["dc"]) for i in ii}
    for i in ii:
        src, dst = CK.run_dir("Ysub", i), CK.run_dir("Yreg", i); CK.out(dst)
        if os.path.isdir(dst): print("present", os.path.basename(dst)); continue
        for p in (f"{dst}.tmp", f"{dst}.tmp.apply.json"):
            if os.path.isdir(p): shutil.rmtree(p)
            elif os.path.exists(p): os.remove(p)
        rec = C8.apply(src, f"{dst}.tmp", sh[i][0], sh[i][1], "sim"); os.replace(f"{dst}.tmp", dst); os.replace(f"{dst}.tmp.apply.json", f"{dst}.apply.json")
        print(json.dumps({"yreg": os.path.basename(dst), "dr": rec["dr"], "dc": rec["dc"]}), flush=True)
    sys.exit(0)

if a[0] == "grec":
    import pandas as pd
    sys.path.insert(0, CK.COSTR); W = int(a[1]) if len(a) > 1 else 5
    if CK.LUNG: raise SystemExit("grec: solo kidney/liver")
    S = json.load(open(f"{CK.RES}/shift.json")); dirs = [CK.run_dir("Yreg", i) for i in range(len(CK.UNITS))]
    with Pool(max(1, min(W, len(dirs)))) as p: est = p.map(se_one, dirs)
    D = pd.DataFrame([dict(e, dr=S["dr"], dc=S["dc"], exp_row=-2.0 * S["dr"], exp_col=-2.0 * S["dc"]) for e in est]); D.to_csv(CK.out(f"{CK.RES}/grec.csv"), index=False)
    dr_, dc_ = float(D.s_row.median() - D.exp_row.median()), float(D.s_col.median() - D.exp_col.median())
    g = {"rule": "docs/costruzione/REGOLA_C11.md «Cancelli» G-REC (come C8_grec.py)", "n": int(len(D)), "est_row": float(D.s_row.median()), "exp_row": float(D.exp_row.median()),
         "est_col": float(D.s_col.median()), "exp_col": float(D.exp_col.median()), "dev_row": dr_, "dev_col": dc_, "limit_um": G_REC_UM}
    g["pass"] = bool(abs(dr_) <= G_REC_UM and abs(dc_) <= G_REC_UM); CK.dump(g, f"{CK.RES}/G-REC.json")
    print(json.dumps({"G-REC": g["pass"]})); sys.exit(0 if g["pass"] else 1)
raise SystemExit(a[0])
