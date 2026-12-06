"""tools/costruzione/C9_recipe.py - costruzione 9, ricetta dei bordi del polmone a sfasamento fissato (docs/costruzione/REGOLA_C9.md).
Codice di C7 invariato (C7_recipe.py: K2 -> PH-5 -> C2 -> PH-6) sulle stesse 24 tessere di H2 (collegamenti simbolici alle .npz di C7_run).
Unico cambiamento: lo scarto (dr, dc) ha limiti uguali a FIX in K1 e K2 (R5_common._bounds, ereditato da PH-5 perche' il modulo PH-5 lo
cattura al caricamento, dopo questa sostituzione) e in C0, C2 (S2_0_common.bounds, usato da C2 e PH-6). FIX = (-8, -4) um: posizione
dell'RNA meno H&E (R5_common.shift_ft: f(x - d)), lo sfasamento di Yreg (REGOLA_C8). C9_FIX="dr,dc" solo per i test di G-CODE.
Uscite: C7R_ROOT (predefinito /mnt/micron/geo_spatialtrans/C9_run/recipe), C7R_RES (predefinito results/costruzione/C9/recipe).
  .venv/bin/python -B tools/costruzione/C9_recipe.py prep | chain <nproc> | merge | summary | md5 <before|after>"""
import os, sys, json, glob
M = "/mnt/micron/geo_spatialtrans"; REPO = os.path.expanduser("~/2025.geo_spatialtrans")
os.environ.setdefault("C7R_ROOT", f"{M}/C9_run/recipe"); os.environ.setdefault("C7R_RES", "results/costruzione/C9/recipe")
for p in (f"{REPO}/tools/costruzione", f"{REPO}/tools"):
    if p not in sys.path: sys.path.insert(0, p)
import numpy as np
import C7_recipe_common as K
K.KEYS = ("H2",)
FIX = tuple(float(x) for x in os.environ.get("C9_FIX", "-8,-4").split(","))
C7ROOT = f"{M}/C7_run/recipe"
import R5_common as C, S2_0_common as S
_R5_ORIG, _S20_ORIG = C._bounds, S.bounds

def r5_bounds(model):
    b = list(_R5_ORIG(model)); b[-2] = (FIX[0], FIX[0]); b[-1] = (FIX[1], FIX[1]); return b

def s20_bounds(rule):
    b = list(_S20_ORIG(rule)); b[-2] = (FIX[0], FIX[0]); b[-1] = (FIX[1], FIX[1]); return b

C._bounds = r5_bounds; S.bounds = s20_bounds           # prima di R.init(): PH-5 cattura C._bounds al caricamento
import C7_recipe as R

def prep():
    """Cartella di lavoro: collegamenti a links/, section/ e alle tessere di H2 di C7 (sola lettura); uscite nuove."""
    os.makedirs(f"{K.ROOT}/tiles/H2", exist_ok=True)
    for d in ("links", "section"):
        if not os.path.lexists(f"{K.ROOT}/{d}"): os.symlink(f"{C7ROOT}/{d}", f"{K.ROOT}/{d}")
    for f in ("H2_background.json", "H2_exclusion.json", "H2_exclusion.csv", "H2_candidates.csv"):
        if not os.path.lexists(f"{K.ROOT}/tiles/{f}"): os.symlink(f"{C7ROOT}/tiles/{f}", f"{K.ROOT}/tiles/{f}")
    src = sorted(glob.glob(f"{C7ROOT}/tiles/H2/t*.npz"))
    for p in src:
        q = f"{K.ROOT}/tiles/H2/{os.path.basename(p)}"
        if not os.path.lexists(q): os.symlink(p, q)
    print(json.dumps({"root": K.ROOT, "n_tiles": len(src), "fix": FIX}))

def read_files():
    return sorted(set(K.data_files()) | set(glob.glob(f"{C7ROOT}/tiles/H2/t*.npz")) | {f"{C7ROOT}/tiles/H2_background.json"})

def summary():
    """Come C7_recipe_summary sulla sola H2: tabella per tessera, mediane e bootstrap, G-PLAUS, coda oltre 10 um, confronto con C7."""
    import importlib.util, pandas as pd
    spec = importlib.util.spec_from_file_location("c7sum_c9", f"{REPO}/tools/costruzione/C7_recipe_summary.py")
    SM = importlib.util.module_from_spec(spec); spec.loader.exec_module(SM)
    T = SM.tiles_table(); T.to_csv(K.out(f"{K.RES}/tiles_recipe.csv"), index=False)
    R = SM.s20(); Ph = SM.section_params(T, "H2"); K.dump(Ph, f"{K.RES}/params_H2.json")
    gp = SM.g_plaus(Ph, R); gp["c9_fix_um"] = FIX; K.dump(gp, f"{K.RES}/G-PLAUS.json")
    p = Ph["params"]; tail = {"tail10_median_params": float(SM.tail10(p["w"]["median"], p["ell"]["median"]))}
    T7 = pd.read_csv(f"{REPO}/results/costruzione/C7/recipe/tiles_recipe.csv"); T7 = T7[T7.key == "H2"][["tile", "C2_nll", "C2_dr", "C2_dc"]]
    J = T[["tile", "C2_nll", "C2_dr", "C2_dc"]].merge(T7, on="tile", suffixes=("_c9", "_c7"))
    J["dnll_c9_minus_c7"] = J.C2_nll_c9 - J.C2_nll_c7; J.to_csv(K.out(f"{K.RES}/nll_vs_C7.csv"), index=False)
    off = {"n_tiles": int(len(J)), "dr_all_fixed": bool(np.allclose(J.C2_dr_c9, FIX[0], atol=1e-9)), "dc_all_fixed": bool(np.allclose(J.C2_dc_c9, FIX[1], atol=1e-9)),
           "sum_dnll": float(J.dnll_c9_minus_c7.sum()), "n_tiles_c9_better": int((J.dnll_c9_minus_c7 < 0).sum()), "median_dnll": float(J.dnll_c9_minus_c7.median())}
    K.dump({"tail": tail, "offset_vs_C7": off}, f"{K.RES}/descriptive.json")
    print(json.dumps({"G-PLAUS": [gp["pass"], {k: [round(v["H2"]["median"], 4), [round(x, 4) for x in v["envelope"]], v["inside"]] for k, v in gp["params"].items()}],
                      "n": Ph["n_tiles_used"], "errors": Ph["n_tiles_error"], "tail10": round(tail["tail10_median_params"], 4), "offset_vs_C7": off}, default=float))

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "prep": prep()
    elif a[0] == "md5":
        res = {p: K.md5(p) for p in read_files()}; K.dump(res, f"{K.RES}/md5_{a[1]}.json"); print(len(res), "files")
    elif a[0] == "chain":
        sys.argv = ["C7_recipe.py", "chain", a[1]]; R.K = K
        from multiprocessing import Pool
        import time
        nw = int(a[1]); J = R.jobs(); t0 = time.time(); print(f"tiles {len(J)} workers {nw} fix {FIX}", flush=True)
        with Pool(nw) as pool:
            for i, tm in enumerate(pool.imap_unordered(R.chain_tile, J, chunksize=1), 1):
                print(f"{i}/{len(J)} {time.time() - t0:.0f}s {tm['tile']} k2 {tm['k2_s']} ph5 {tm['ph5_s']} c2 {tm['c2_s']} wfix {tm['wfix_s']}", flush=True)
        print("chain done", flush=True)
    elif a[0] == "one":                                   # una tessera (test di G-CODE)
        bfar = json.load(open(f"{K.ROOT}/tiles/H2_background.json"))["b_far"]
        print(json.dumps(R.chain_tile(("H2", f"{K.ROOT}/tiles/H2/{a[1]}.npz", bfar))), flush=True)
    elif a[0] == "merge": R.merge()
    elif a[0] == "summary": summary()
    else: raise SystemExit(a[0])
