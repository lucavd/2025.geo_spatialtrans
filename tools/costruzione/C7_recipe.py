"""tools/costruzione/C7_recipe.py - costruzione 7, binario Ricetta: sezioni, tessere di bordo, esclusione per le aree di D, adattamenti (K2 di R5,
PH-5 di R5, regola C2 di S2.0, PH-6 sulla C2), unione. Codice di calcolo invariato (tools/R5_section.py, R5_tiles.py, R5_fit.py,
R5_ph5_narrowcore.py, S2.0_edges.py, S2_0_common.py); scelte di PREREG_recipe.md. Uscite sotto C7R_ROOT.
Uso (dalla radice del repo, con OMP_NUM_THREADS=1 ecc.):
  .venv/bin/python -B tools/costruzione/C7_recipe.py links
  .venv/bin/python -B tools/costruzione/C7_recipe.py md5 before|after
  .venv/bin/python -B tools/costruzione/C7_recipe.py section H2|P2       (R5_section.py invariato, percorsi nuovi)
  .venv/bin/python -B tools/costruzione/C7_recipe.py tiles H2|P2         (R5_tiles.py invariato, percorsi nuovi; poi esclusione per le aree)
  .venv/bin/python -B tools/costruzione/C7_recipe.py time1               (una tessera per sezione, una alla volta, tempi per tappa)
  .venv/bin/python -B tools/costruzione/C7_recipe.py chain <nproc>       (tutte le tessere ammesse e non escluse; rilanciabile)
  .venv/bin/python -B tools/costruzione/C7_recipe.py merge               (PH-6: <ROOT>/s20_wfix/edges)"""
import os, sys, json, glob, time, shutil, traceback, importlib.util
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C7_recipe_common as K
import numpy as np, pandas as pd
os.chdir(K.REPO)
T = f"{K.REPO}/tools"
DS = {k: k for k in K.KEYS}

def load(name, path, argv):
    old = sys.argv; sys.argv = list(argv)
    try:
        sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    finally:
        sys.argv = old
    return m

def section(key):
    K.out(f"{K.ROOT}/section/x")
    K.run_main(f"{T}/R5_section.py", ["R5_section.py", key, K.ROOT], {"D": K.LINKS, "DS": DS})

def tiles(key):
    K.out(f"{K.ROOT}/tiles/x")
    K.run_main(f"{T}/R5_tiles.py", ["R5_tiles.py", key, K.ROOT], {"D": K.LINKS, "DS": DS})
    exclude(key)

def exclude(key):
    """PREREG punto 1: una tessera ammessa si esclude se la sua regione (tessera + margine) interseca un'area del metro D; le escluse si spostano
    in tiles/<KEY>_excluded/ (non si adattano)."""
    C = pd.read_csv(f"{K.ROOT}/tiles/{key}_candidates.csv"); A = pd.read_csv(K.AREAS[key]).to_dict("records")
    assert len(A) == 10, len(A)
    dev = pd.read_csv(K.DEV_AREAS_H2).to_dict("records") if key == "H2" else []
    rows = []
    for r in C.itertuples():
        reg = K.region_um(r.R0 - K.MB, r.C0 - K.MB, K.TB + 2 * K.MB); til = K.region_um(r.R0, r.C0, K.TB)
        hit_r = [a.get("label", f"{a['tissue']}_{a['k']}") for a in A if K.overlap(reg, a)]
        hit_t = [a.get("label", f"{a['tissue']}_{a['k']}") for a in A if K.overlap(til, a)]
        hit_d = [f"S3dev_{a['tissue']}_{a['k']}" for a in dev if K.overlap(reg, a)]
        rows.append({"tile": r.tile, "R0": r.R0, "C0": r.C0, "status_R5": r.status, "areas_region": ";".join(hit_r), "areas_tile": ";".join(hit_t),
                     "dev_areas_region": ";".join(hit_d), "excluded_areas": bool(r.status == "admitted" and len(hit_r) > 0),
                     "used": bool(r.status == "admitted" and len(hit_r) == 0)})
    X = pd.DataFrame(rows); X.to_csv(K.out(f"{K.ROOT}/tiles/{key}_exclusion.csv"), index=False)
    ex = X[X.excluded_areas]
    if len(ex):
        os.makedirs(K.out(f"{K.ROOT}/tiles/{key}_excluded/x").rsplit("/", 1)[0], exist_ok=True)
        for t in ex.tile:
            s = f"{K.ROOT}/tiles/{key}/{t}.npz"
            if os.path.exists(s): shutil.move(s, f"{K.ROOT}/tiles/{key}_excluded/{t}.npz")
    adm = X[X.status_R5 == "admitted"]
    info = {"key": key, "n_candidates": int(len(X)), "n_admitted_R5": int(len(adm)), "n_excluded_areas_region": int(adm.excluded_areas.sum()),
            "n_admitted_touching_areas_tile_only": int((adm.areas_tile != "").sum()), "n_used": int(adm.used.sum()),
            "n_admitted_touching_S3_dev_areas_region": int((adm.dev_areas_region != "").sum()) if key == "H2" else None,
            "n_npz_left": len(glob.glob(f"{K.ROOT}/tiles/{key}/t*.npz"))}
    K.dump(info, f"{K.ROOT}/tiles/{key}_exclusion.json"); print(json.dumps(info), flush=True)
    assert info["n_npz_left"] == info["n_used"], info
    return info

# ------------------------------------------------------------------ catena per tessera (K2 -> PH-5 -> C2 -> PH-6)
F = PH = ED = S = C = None
def init():
    global F, PH, ED, S, C
    if F is not None: return
    F = load("r5fit_c7", f"{T}/R5_fit.py", ["R5_fit.py", K.ROOT] + list(K.KEYS))
    PH = load("r5ph5_c7", f"{T}/R5_ph5_narrowcore.py", ["R5_ph5_narrowcore.py", K.ROOT, "1"])
    ED = load("s20ed_c7", f"{T}/S2.0_edges.py", ["S2.0_edges.py"])
    import S2_0_common as S_, R5_common as C_
    S, C = S_, C_
    ED.R5RUN = f"{K.ROOT}"; ED.OUT = f"{K.ROOT}/s20"; ED.KEYS = K.KEYS
    assert PH.ODIR == f"{K.ROOT}/ph5_s0.7" and PH.SIG == 0.7, PH.ODIR
    assert S.SIG_IN == 0.7 and S.DT is np.float32
    os.makedirs(K.out(f"{PH.ODIR}/x").rsplit("/", 1)[0], exist_ok=True)

def k2_tile(key, path, bfar):
    """R5_fit.run_tile, sola parte primaria (K2 e la K1 che fit_k2_screened restituisce): stesse righe, stesse funzioni."""
    fout = path.replace(".npz", ".json")
    if os.path.exists(fout): return fout
    t0 = time.time()
    try:
        z = np.load(path)
        y = z["U"].astype(float); f = z["f_sub"].astype(float)
        R0, C0 = int(z["R0"]), int(z["C0"])
        rows, cols = np.indices(y.shape); rows = rows + R0; cols = cols + C0
        valid = z["inarr_bin"] & z["inimg_bin"] & ~z["bubble_bin"]
        P = F.region_P(y, f, rows, cols, valid)
        sel = C.likelihood_mask(P["occ"], P["dist"], F.TILE) & valid
        res = {"key": key, "tile": os.path.basename(path)[:-4], "b_far": bfar, "pf": P["pf"].tolist()}
        k2, k1 = C.fit_k2_screened(P["Tft"], P["kr"], P["kc"], P["pshape"], P["region_bins"], y, P["c"], sel, None)
        res.update({"K2": k2, "K1": k1, "c7_primary_only": True})
        res["sec"] = round(time.time() - t0, 1)
    except Exception:
        res = {"key": key, "tile": os.path.basename(path)[:-4], "error": traceback.format_exc()}
    tmp = fout + ".tmp"; json.dump(res, open(tmp, "w")); os.replace(tmp, fout)
    return fout

def c2_tile(path):
    """S2.0_edges.one_real con la sola regola C2 (C0 ricalcolato come la' per il controllo della NLL)."""
    key = path.split("/")[-2]; tile = os.path.basename(path)[:-4]; fo = f"{ED.OUT}/edges/{key}_{tile}.json"
    if os.path.exists(fo): return fo
    t0 = time.time()
    try:
        d, p5 = ED.r5_fits(key, tile)
        if "error" in d: raise RuntimeError("R5 tile error")
        y, f, rows, cols, valid = ED.load_tile(path)
        P, X, sel = ED.setup(y, f, rows, cols, valid)
        k2 = d["K2"]
        a, b, nll0 = S.nll_at("C0", {"sigma": k2["sigma"], "w": k2["w"], "ell": k2["ell"], "dr": k2["dr"], "dc": k2["dc"]}, P, X, y, sel)
        res = {"key": key, "tile": tile, "n_bins": int(sel.sum()), "C0": {**{k: k2[k] for k in ("sigma", "w", "ell", "dr", "dc", "a", "b", "nll")},
               "aic": 2 * S.K_AIC["C0"] + 2 * k2["nll"], "nll_recomputed": nll0}, "PH5": p5}
        for rule in ("C2",):
            t1 = time.time()
            res[rule] = S.fit_rule(rule, P, X, y, sel, S.starts_for(rule, k2, p5)); res[rule]["sec"] = round(time.time() - t1, 1)
        res["sec"] = round(time.time() - t0, 1)
    except Exception:
        res = {"key": key, "tile": tile, "error": traceback.format_exc()}
    os.makedirs(os.path.dirname(fo), exist_ok=True)
    json.dump(res, open(fo + ".tmp", "w")); os.replace(fo + ".tmp", fo)
    return fo

PK_C2 = ("sigma_e", "D")                                  # S2.0_wfix.PK["C2"]
def wfix_tile(key, tile):
    """S2.0_wfix.job sulla sola regola C2: se w < 1e-6, partenza salvata tenuta e 9 partenze a coda accesa, stesso ottimizzatore."""
    f = f"{ED.OUT}/edges/{key}_{tile}.json"; d = json.load(open(f))
    if "error" in d or d["C2"]["w"] >= 1e-6: return None
    fo = f"{ED.OUT}/edges_wfix/{key}_{tile}.json"
    if os.path.exists(fo): return fo
    t0 = time.time(); out = {"key": key, "tile": tile}
    try:
        y, fsub, rows, cols, valid = ED.load_tile(f"{ED.R5RUN}/tiles/{key}/{tile}.npz")
        P, X, sel = ED.setup(y, fsub, rows, cols, valid)
        rl = "C2"; s = d[rl]
        base = {k: float(s[k]) for k in PK_C2 + ("w", "ell", "dr", "dc")}
        starts = [dict(base, keep=True)] + [dict(base, w=w, ell=l) for w in (0.01, 0.03, 0.06) for l in (50.0, 100.0, 200.0)]
        fit = S.fit_rule(rl, P, X, y, sel, starts)
        out[rl] = {"saved_nll": float(s["nll"]), "new": fit, "improvement": float(s["nll"] - fit["nll"])}
    except Exception:
        out["error"] = traceback.format_exc()
    out["sec"] = round(time.time() - t0, 1)
    os.makedirs(os.path.dirname(fo), exist_ok=True)
    json.dump(out, open(fo + ".tmp", "w")); os.replace(fo + ".tmp", fo); return fo

def chain_tile(job):
    key, path, bfar = job; init(); tile = os.path.basename(path)[:-4]; tm = {"key": key, "tile": tile}
    t = time.time(); k2_tile(key, path, bfar); tm["k2_s"] = round(time.time() - t, 1)
    t = time.time()
    try:
        PH.one(path)
    except Exception:
        tm["ph5_error"] = traceback.format_exc()
    finally:
        C._bounds = PH._orig_bounds                          # la sigma fissata di PH-5 non deve restare nel processo
    tm["ph5_s"] = round(time.time() - t, 1)
    t = time.time(); c2_tile(path); tm["c2_s"] = round(time.time() - t, 1)
    t = time.time(); w = wfix_tile(key, tile); tm["wfix_s"] = round(time.time() - t, 1); tm["wfix_run"] = w is not None
    tm["ph5_present"] = os.path.exists(f"{K.ROOT}/ph5_s0.7/{key}_{tile}.json")
    fo = f"{K.ROOT}/timing/{key}_{tile}.json"
    if not os.path.exists(fo): K.dump(tm, fo)
    return tm

def jobs():
    J = []
    for key in K.KEYS:
        bfar = json.load(open(f"{K.ROOT}/tiles/{key}_background.json"))["b_far"]
        J += [(key, p, bfar) for p in sorted(glob.glob(f"{K.ROOT}/tiles/{key}/t*.npz"))]
    return J

def merge():
    """S2.0_wfix.merge sulla sola C2: <ROOT>/s20_wfix/edges/ con le finestre unite."""
    od = f"{K.ROOT}/s20_wfix/edges"; os.makedirs(K.out(f"{od}/x").rsplit("/", 1)[0], exist_ok=True); n = 0; nf = 0
    for f in sorted(glob.glob(f"{K.ROOT}/s20/edges/*.json")):
        d = json.load(open(f)); g = f"{K.ROOT}/s20/edges_wfix/{os.path.basename(f)}"; nf += 1
        if os.path.exists(g) and "error" not in d:
            w = json.load(open(g))
            if "C2" in w and w["C2"]["improvement"] > 1e-6:
                keep = {k: v for k, v in d["C2"].items() if k in ("nll_recomputed",)}
                d["C2"] = {**w["C2"]["new"], **keep, "wfix_improvement": w["C2"]["improvement"]}; n += 1
        json.dump(d, open(f"{od}/{os.path.basename(f)}", "w"))
    print("merged", nf, "windows; C2 replaced:", n, flush=True); return n

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "links": print(json.dumps(K.make_links()))
    elif a[0] == "md5":
        res = {p: K.md5(p) for p in K.data_files()}; K.dump(res, f"{K.RES}/md5_{a[1]}.json"); print(len(res), "files")
    elif a[0] == "section": section(a[1])
    elif a[0] == "tiles": tiles(a[1])
    elif a[0] == "exclude": exclude(a[1])
    elif a[0] == "time1":
        J = jobs(); pick = [next(j for j in J if j[0] == k) for k in K.KEYS]
        for j in pick: print(json.dumps(chain_tile(j)), flush=True)
    elif a[0] == "chain":
        from multiprocessing import Pool
        nw = int(a[1]); J = jobs(); t0 = time.time(); print(f"tiles {len(J)} workers {nw}", flush=True)
        with Pool(nw) as pool:
            for i, tm in enumerate(pool.imap_unordered(chain_tile, J, chunksize=1), 1):
                print(f"{i}/{len(J)} {time.time() - t0:.0f}s {tm['key']} {tm['tile']} k2 {tm['k2_s']} ph5 {tm['ph5_s']} c2 {tm['c2_s']} wfix {tm['wfix_s']}", flush=True)
        print("chain done", flush=True)
    elif a[0] == "merge": merge()
    else: raise SystemExit(a[0])
