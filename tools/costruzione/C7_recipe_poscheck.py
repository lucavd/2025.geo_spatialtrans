"""tools/costruzione/C7_recipe_poscheck.py - costruzione 7, binario Ricetta, controprova dei wrapper: con le stesse funzioni di C7_recipe.py
(run_main, k2_tile, PH-5, c2_tile) e i percorsi ORIGINALI di R5 (data_real, A23 = P2 Space Ranger 4.0.1) si rifanno la sezione, le tessere e una
tessera completa; si confrontano con le uscite congelate di R5 run3 (section/A23.npz, tiles/A23_candidates.csv, tiles/A23/<t>.npz e .json,
ph5_s0.7) e di S2.0 run1 (edges/A23_<t>.json, regola C2 prima di PH-6). Radice: <C7R_ROOT>/poscheck_A23 (variabile impostata qui).
Uso: .venv/bin/python -B tools/costruzione/C7_recipe_poscheck.py [tile]"""
import os, sys, json
M = "/mnt/micron/geo_spatialtrans"
os.environ["C7R_ROOT"] = f"{M}/C7_run/recipe/poscheck_A23"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import C7_recipe_common as K, C7_recipe as R
import numpy as np, pandas as pd
R5 = f"{M}/R5/run3"; S20 = f"{M}/S2.0/run1"
DSO = {"A23": "Visium_HD_Human_Colon_Cancer"}; DO = f"{M}/data_real"
def eq_npz(a, b):
    za, zb = np.load(a), np.load(b); ks = sorted(za.files)
    return {k: bool(np.array_equal(za[k], zb[k])) for k in ks} if sorted(zb.files) == ks else {"files_differ": [ks, sorted(zb.files)]}
def num_eq(a, b, keys):
    return {k: [a.get(k), b.get(k), (abs(a[k] - b[k]) if isinstance(a.get(k), (int, float)) and isinstance(b.get(k), (int, float)) else None)] for k in keys}
if __name__ == "__main__":
    out = {"root": K.ROOT}
    if not os.path.exists(f"{K.ROOT}/section/A23.npz"):
        K.out(f"{K.ROOT}/section/x"); K.run_main(f"{R.T}/R5_section.py", ["R5_section.py", "A23", K.ROOT], {"D": DO, "DS": DSO})
    out["section_npz_equal"] = eq_npz(f"{K.ROOT}/section/A23.npz", f"{R5}/section/A23.npz")
    if not os.path.exists(f"{K.ROOT}/tiles/A23_candidates.csv"):
        K.out(f"{K.ROOT}/tiles/x"); K.run_main(f"{R.T}/R5_tiles.py", ["R5_tiles.py", "A23", K.ROOT], {"D": DO, "DS": DSO})
    a, b = pd.read_csv(f"{K.ROOT}/tiles/A23_candidates.csv"), pd.read_csv(f"{R5}/tiles/A23_candidates.csv")
    out["candidates_equal"] = bool(a.equals(b)); out["candidates_md5"] = [K.md5(f"{K.ROOT}/tiles/A23_candidates.csv"), K.md5(f"{R5}/tiles/A23_candidates.csv")]
    out["background_equal"] = json.load(open(f"{K.ROOT}/tiles/A23_background.json")) == json.load(open(f"{R5}/tiles/A23_background.json"))
    tile = sys.argv[1] if len(sys.argv) > 1 else sorted(a[a.status == "admitted"].tile)[0]; out["tile"] = tile
    p = f"{K.ROOT}/tiles/A23/{tile}.npz"; out["tile_npz_equal"] = eq_npz(p, f"{R5}/tiles/A23/{tile}.npz")
    R.init(); bfar = json.load(open(f"{K.ROOT}/tiles/A23_background.json"))["b_far"]
    tm = R.chain_tile(("A23", p, bfar)); out["timing"] = tm
    mine = json.load(open(p.replace(".npz", ".json")))["K2"]; ref = json.load(open(f"{R5}/tiles/A23/{tile}.json"))["K2"]
    KK = ["sigma", "w", "ell", "dr", "dc", "a", "b", "nll"]
    out["K2"] = num_eq(mine, ref, KK); out["K2_identical"] = all(mine[k] == ref[k] for k in KK)
    mp = json.load(open(f"{K.ROOT}/ph5_s0.7/A23_{tile}.json"))["fit"]; rp = json.load(open(f"{R5}/ph5_s0.7/A23_{tile}.json"))["fit"]
    out["PH5"] = num_eq(mp, rp, KK); out["PH5_identical"] = all(mp[k] == rp[k] for k in KK)
    mc = json.load(open(f"{K.ROOT}/s20/edges/A23_{tile}.json"))["C2"]; rc = json.load(open(f"{S20}/edges/A23_{tile}.json"))["C2"]
    KC = ["sigma_e", "D", "w", "ell", "dr", "dc", "a", "b", "nll"]
    out["C2"] = num_eq(mc, rc, KC); out["C2_identical"] = all(mc[k] == rc[k] for k in KC)
    out["pass"] = bool(all(v is True for v in out["section_npz_equal"].values()) and out["candidates_equal"] and out["background_equal"]
                       and all(v is True for v in out["tile_npz_equal"].values()) and out["K2_identical"] and out["PH5_identical"] and out["C2_identical"])
    K.dump(out, f"{K.RES}/poscheck_A23.json"); print(json.dumps(out, default=float))
