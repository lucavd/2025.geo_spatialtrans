"""tools/generalita/CG_export.py - prova sul colon (docs/generalita/REGOLA_CG.md, «Aree», «Bracci»): esportazioni e banale con il codice congelato
invariato, dopo le sovrascritture di CG_common.patch_S3_common.
  s3 <crop|export|perm> <P2|P1|P5|H2>  tools/sonda/S3_export.py con exec, ARM esteso (P2 -> V, P1 e P5 -> T; sostituzione contata, come
                                       CF_export.py xv); S3_ROOT e S3_AREAS_<sec> dall'ambiente; S3_ROOT sotto CG_ROOT. H2 solo in CG_MODE=lung
                                       (controllo positivo su un'area di sviluppo contro S3_sonda)
  alias                                runs/V/H2_<t>_<k> -> P2_<t>_<k> (collegamenti relativi) per i lettori congelati con prefisso H2_ fisso
  bparams                              tools/sonda/S3_Bparams.py (runpy) con S3_common.REPO -> <CG_ROOT>/repo_redirect (la copia di B_params.json)
  simB <W>                             tools/sonda/S3_sim_B.sim(i, k, src, dst) invariata, semi [20261125, i, k], k = 0, 1; src = runs/V/P2_..,
                                       dst = runs/B/P2_.._k<k>; parametri da S3_BPAR = <radice>/B
Uso: .venv/bin/python -B tools/generalita/CG_export.py <s3|alias|bparams|simB> ..."""
import os, sys, runpy, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CG_common as CG
CG.check_layout(); a = sys.argv[1:]
P_EXPORT = f"{CG.SONDA}/S3_export.py"
def need_root(var):
    v = os.environ.get(var); assert v, f"{var} non impostata"; CG.out(f"{v}/x"); return v
if a[0] == "s3":
    need_root("S3_ROOT"); sec = a[2]; assert (sec in CG.COLON_DIR) == (CG.MODE == "colon"), (sec, CG.MODE)
    C = CG.patch_S3_common()
    if CG.MODE == "lung": C.guard = C._cg_orig["guard"]                                   # controllo positivo: guardia originale
    print({"mode": CG.MODE, "S3_ROOT": os.environ["S3_ROOT"], f"S3_AREAS_{sec}": os.environ.get(f"S3_AREAS_{sec}"), "bdir002": C.bdir(sec, "002"),
           "image": C.image(sec), "guard": getattr(C.guard, "cg", "orig")}, flush=True)
    src = open(P_EXPORT).read(); old = 'ARM = {"H2": "V", "H1": "T"}'; assert src.count(old) == 1
    src = src.replace(old, 'ARM = {"H2": "V", "H1": "T", "P2": "V", "P1": "T", "P5": "T"}')
    sys.argv = [P_EXPORT, a[1], sec]; exec(compile(src, P_EXPORT, "exec"), {"__name__": "__main__", "__file__": P_EXPORT})
elif a[0] == "alias":
    assert CG.MODE == "colon"; n = 0
    for t, k in CG.UNITS:
        dst = CG.out(f"{CG.ROOT}/runs/V/H2_{t}_{k}"); tgt = f"P2_{t}_{k}"; assert os.path.isdir(f"{CG.ROOT}/runs/V/{tgt}"), tgt
        if os.path.islink(dst): assert os.readlink(dst) == tgt, (dst, os.readlink(dst)); continue
        assert not os.path.exists(dst), dst; os.symlink(tgt, dst); n += 1
    print(json.dumps({"alias_new": n}))
elif a[0] == "bparams":
    need_root("S3_ROOT"); C = CG.patch_S3_common(); C.REPO = CG.out(f"{CG.ROOT}/repo_redirect/x")[:-2]; CG._set(C, "REPO", C.REPO, "write"); CG.writes_ok()
    p = f"{CG.SONDA}/S3_Bparams.py"; sys.argv = [p]; runpy.run_path(p, run_name="__main__")
elif a[0] == "simB":
    os.environ["S3_BPAR"] = CG.RT["BPAR"]; C = CG.patch_S3_common(); import S3_sim_B as SB
    assert SB.PAR == CG.RT["BPAR"], SB.PAR; W = int(a[1])
    jobs = [(i, k, CG.run_dir("V", i), CG.run_dir("B", i, k)) for i in range(10) for k in (0, 1)]
    for j in jobs: CG.out(f"{j[3]}/x")
    from multiprocessing import Pool
    with Pool(min(W, len(jobs))) as p:
        for r in p.starmap(SB.sim, jobs): print(r, flush=True)
else:
    raise SystemExit(a[0])
