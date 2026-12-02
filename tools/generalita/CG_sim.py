"""tools/generalita/CG_sim.py - prova sul colon (docs/generalita/REGOLA_CG.md, «Bracci»): profilo intorno al nucleo, sottotipi e simulatore
congelato (tools/sonda/C1_params.py, C3_sim_sub.py, S4_sim_arms.py, S6_sim_types.py, C1_sim_nuc.py invariati) con CG_common.patch_C3.
  nucprof      C1_params.profile sulle 5 aree di V per tessuto (runs/V/P2_<t>_<k>): <radice C1>/params/nuc_profile_<t>.json (JSON come
               tools/conferma/CF_sim.py nucprof; in CG_MODE=lung il percorso di V della conferma e la sorgente scritta come allora)
  fit          sottotipi: C3_sim_sub.fit_unit su 10 aree, Pool(5) (come il __main__ di C3_sim_sub.py:181-184), in <CG_ROOT>/params
  sim <W> [i]  Ysub: C3_sim_sub._one(("Ysub", i, 0)) -> <CG_ROOT>/runs/Ysub/H2_<t>_<k>_k0
  ylung <W>    Ylung: come sim, profilo intorno al nucleo del polmone (<CF_run>/C1/params), stessi sottotipi, uscita <CG_ROOT>/Ylung/runs/Ysub/
Semi invariati: dipendono solo dall'indice i dell'unita' (C3_sim_sub.py:70, :115; S4_sim_arms.py:155).
Uso: .venv/bin/python -B tools/generalita/CG_sim.py <nucprof|fit|sim|ylung> [..]"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CG_common as CG
from multiprocessing import Pool
CG.check_layout(); a = sys.argv[1:]
if a[0] == "nucprof":
    d = a[1] if len(a) > 1 else CG.RT["C1"]
    if CG.MODE == "colon": assert d == CG.RT["C1"]
    else: CG.out(f"{d}/x")
    os.environ["C1_ROOT"] = d; import C1_params as C1P
    pat = CG.RT["V"] + ("/runs/V/P2_{t}_{k}" if CG.MODE == "colon" else "/runs/V/H2_{t}_{k}")
    srcs = "V (P2), 5 areas, in_reg" if CG.MODE == "colon" else "V (H2), 5 areas, in_reg"
    for t in ("tumour", "stroma"):
        pV = C1P.profile(pat, t)
        json.dump(dict(pV, tissue=t, source=srcs), open(CG.out(f"{d}/params/nuc_profile_{t}.json"), "w"), indent=1)
        print(t, "w", [round(v, 4) for v in pV["w"]], flush=True)
    sys.exit(0)
yl = a[0] == "ylung"
C3S = CG.patch_C3(ylung=yl); CG.writes_ok()
print(json.dumps({"mode": CG.MODE, "arm": "Ylung" if yl else "Ysub", "S4.S3": C3S.S.S3, "S4.PAR": C3S.S.PAR, "C1.ROOT": C3S.C1.ROOT, "C3.ROOT": C3S.ROOT,
                  "C3.PARD": C3S.PARD}), flush=True)
CG.out(f"{C3S.ROOT}/runs/Ysub/x")
if a[0] == "fit":
    assert CG.MODE == "colon"; CG.out(f"{C3S.PARD}/x")
    with Pool(5) as p:
        for r in p.imap_unordered(C3S.fit_unit, range(10)): print(r, flush=True)
elif a[0] in ("sim", "ylung"):
    W = int(a[1]); ii = list(range(10)) if len(a) < 3 else [int(v) for v in a[2].split(",")]
    for i in range(10): assert os.path.exists(f"{C3S.PARD}/sub_{i}.npz"), f"sottotipi mancanti: {C3S.PARD}/sub_{i}.npz"
    with Pool(min(W, len(ii))) as p:
        for r in p.imap_unordered(C3S._one, [("Ysub", i, 0) for i in ii]): print(r, flush=True)
else:
    raise SystemExit(a[0])
