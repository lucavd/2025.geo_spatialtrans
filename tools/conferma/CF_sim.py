"""tools/conferma/CF_sim.py - conferma (docs/conferma/REGOLA_CF.md, «Bracci»: Ysub'): simulatore Ysub congelato (tools/sonda/C3_sim_sub.py,
S4_sim_arms.py, S6_sim_types.py, C1_sim_nuc.py invariati) sulle aree del modo, con le sovrascritture di CF_common.patch_C3.
  codecheck       C3_patch_sim gia' applicata (cell_scale presente in S4_sim_arms.py, senza eseguire C3_patch_sim.py) e md5 di S4_sim_arms.py
  nucprof [dir]   profilo degli UMI intorno al nucleo con C1_params.profile (invariata) sulle 5 aree di V del modo per tessuto; JSON come
                  C1_params.py:52 in <dir>/params/nuc_profile_<t>.json (predefinito: RT['C1'] in hold; in dev una cartella di controllo sotto CF_ROOT)
  fit             sottotipi: C3_sim_sub.fit_unit su tutte le 10 aree, Pool(5), come il __main__ di C3_sim_sub.py:181-184
  sim <W>         Ysub sulle unita' CF_UNITS: C3_sim_sub._one(("Ysub", i, 0)), come C3_sim_sub.py:185-188
Semi invariati: dipendono solo dall'indice i dell'unita' (C3_sim_sub.py:70, :115; S4_sim_arms.py:155).
Uso: .venv/bin/python -B tools/conferma/CF_sim.py <codecheck|nucprof|fit|sim> [..]"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
from multiprocessing import Pool
CF.check_layout()
a = sys.argv[1:]
if a[0] == "codecheck":
    p = f"{CF.SONDA}/S4_sim_arms.py"; s = open(p).read()
    ok = "cell_scale" in s; print(json.dumps({"cell_scale_present": ok, "md5_S4_sim_arms": CF.md5(p)})); sys.exit(0 if ok else 1)
if a[0] == "nucprof":
    d = a[1] if len(a) > 1 else (CF.RT["C1"] if CF.MODE == "hold" else f"{CF.ROOT}/C1check")
    os.environ["C1_ROOT"] = d; import C1_params as C1P                      # import: solo os.chdir(REPO) e makedirs (C1_params.py:11-14)
    for t in ("tumour", "stroma"):
        pV = C1P.profile(CF.RT["V"] + "/runs/V/H2_{t}_{k}", t)               # stesso schema di C1_params.py:51 con la radice del modo
        json.dump(dict(pV, tissue=t, source="V (H2), 5 areas, in_reg"), open(CF.out(f"{d}/params/nuc_profile_{t}.json"), "w"), indent=1)
        print(t, "w", [round(v, 4) for v in pV["w"]], flush=True)
    sys.exit(0)
C3S = CF.patch_C3()
print(json.dumps({"mode": CF.MODE, "S4.S3": C3S.S.S3, "S4.PAR": C3S.S.PAR, "C1.ROOT": C3S.C1.ROOT, "C3.ROOT": C3S.ROOT, "C3.PARD": C3S.PARD}), flush=True)
CF.out(f"{C3S.PARD}/x"); CF.out(f"{C3S.ROOT}/runs/Ysub/x")
if a[0] == "fit":
    with Pool(5) as p:
        for r in p.imap_unordered(C3S.fit_unit, range(10)): print(r, flush=True)
elif a[0] == "sim":
    W = min(int(a[1]), len(CF.IDX))
    with Pool(W) as p:
        for r in p.imap_unordered(C3S._one, [("Ysub", i, 0) for i in CF.IDX]): print(r, flush=True)
else:
    raise SystemExit(f"modo sconosciuto {a[0]}")
