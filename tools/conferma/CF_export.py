"""tools/conferma/CF_export.py - conferma (docs/conferma/REGOLA_CF.md, «Aree», «Bracci»): esportazioni e preparazioni con il codice
congelato invariato, eseguito dopo le sovrascritture di CF_common (guardia della meta' nel verso del modo, radici della conferma).
  s3 <crop|export|perm> <H2|H1>  tools/sonda/S3_export.py (runpy, stesso modulo S3_common gia' sovrascritto: guardia a S3_export.py:30);
                                 S3_ROOT, S3_AREAS_<sec>, S3_NOGUARD dall'ambiente (CF_run.sh); S3_ROOT deve stare sotto CF_ROOT
  bparams                        tools/sonda/S3_Bparams.py (runpy) con S3_common.REPO -> <CF_ROOT>/repo_redirect: la copia di B_params.json
                                 (S3_Bparams.py:39) non va in results/sonda/S3; S3_ROOT deve stare sotto CF_ROOT
  x1 <prep|reg|export> [W]       tools/sonda/S5_xenium.py (prep, reg_one, export_one invariati) con S5_common e dev_ok_col sovrascritti;
                                 nessun diradamento (scelta 6); unita' da S5_UNITS come S5_xenium.py:191
  xv <crop|export>               Visium HD di X1 con i nuclei StarDist (XVfull): exec di S3_export.py con ARM esteso a X1, come
                                 tools/sonda/S5_xv.py:14-17, S3_ROOT = <radice X1>, S3_AREAS_X1 = aree X1' della conferma
Uso: .venv/bin/python -B tools/conferma/CF_export.py <s3|bparams|x1|xv> ..."""
import os, sys, runpy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
CF.check_layout(); a = sys.argv[1:]
P_EXPORT = f"{CF.SONDA}/S3_export.py"
def need_root(var):
    v = os.environ.get(var); assert v, f"{var} non impostata"; CF.out(f"{v}/x"); return v
if a[0] == "s3":
    need_root("S3_ROOT"); C = CF.patch_S3_common()
    print({"mode": CF.MODE, "guard": getattr(C.guard, "cf_mode", "orig"), "S3_ROOT": os.environ["S3_ROOT"],
           f"S3_AREAS_{a[2]}": os.environ.get(f"S3_AREAS_{a[2]}"), "S3_NOGUARD": os.environ.get("S3_NOGUARD", "")}, flush=True)
    if CF.MODE == "hold" and a[2] == "H2": assert C.guard_on("H2"), "S3_NOGUARD non puo' contenere H2"
    sys.argv = [P_EXPORT, a[1], a[2]]; runpy.run_path(P_EXPORT, run_name="__main__")
elif a[0] == "bparams":
    need_root("S3_ROOT"); C = CF.patch_S3_common(); C.REPO = CF.out(f"{CF.ROOT}/repo_redirect/x")[:-2]
    CF._set(C, "REPO", C.REPO, "write")
    p = f"{CF.SONDA}/S3_Bparams.py"; sys.argv = [p]; runpy.run_path(p, run_name="__main__")
elif a[0] == "x1":
    CF.patch_S5()
    p = f"{CF.SONDA}/S5_xenium.py"; sys.argv = [p] + a[1:]
    import S5_xenium as X                                                    # all'import legge sys.argv[1:3] (S5_xenium.py:21)
    CF.patch_S5_xenium(X); S = X.S; CF.out(f"{S.ROOT}/xen/x")
    print({"mode": CF.MODE, "S5.ROOT": S.ROOT, "AREAS_X1": S.AREAS_X1, "limit_um": S.xmax_dev(), "m_x1": S.m_x1()}, flush=True)
    A = S.areas_x1(); sel = os.environ.get("S5_UNITS"); A = [u for u in A if sel is None or u["unit"] in sel.split(",")]
    os.makedirs(f"{S.ROOT}/xen", exist_ok=True); mode = a[1]; W = int(a[2]) if len(a) > 2 else 1
    if mode == "prep": X.prep()
    elif mode in ("reg", "export"):                                         # come S5_xenium.py:193-199
        fn = X.reg_one if mode == "reg" else X.export_one
        todo = [u for u in A if not os.path.exists(f"{X.xdir(u)}/reg.json" if mode == "reg" else f"{X.xdir(u)}/raw/export.json")]
        if W > 1 and len(todo) > 1:
            from multiprocessing import Pool
            with Pool(min(W, len(todo))) as pp: pp.map(fn, todo)
        else:
            for u in todo: fn(u)
    else: raise SystemExit(f"x1: modo {mode} non previsto (nessun diradamento)")
elif a[0] == "xv":
    S5 = CF.patch_S5()                                                       # imposta S3_common.SEC["X1"] (S5_common.py:8) e la guardia
    os.environ["S3_ROOT"] = S5.ROOT; os.environ["S3_AREAS_X1"] = S5.AREAS_X1; need_root("S3_ROOT")
    src = open(P_EXPORT).read(); old = 'ARM = {"H2": "V", "H1": "T"}'; assert src.count(old) == 1
    src = src.replace(old, 'ARM = {"H2": "V", "H1": "T", "X1": "XVfull"}')
    sys.argv = [P_EXPORT, a[1], "X1"]; exec(compile(src, P_EXPORT, "exec"), {"__name__": "__main__", "__file__": P_EXPORT})
else:
    raise SystemExit(f"modo sconosciuto {a[0]}")
