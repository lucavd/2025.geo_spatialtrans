"""tools/costruzione/C9_test.py - G-CODE della ricetta di costruzione 9 (docs/costruzione/REGOLA_C9.md, «Cancelli»).
T1 limiti: in K1, K2 (R5) e C0, C2 (S2.0) lo scarto ha limiti uguali a FIX, gli altri limiti sono quelli originali.
T2 catena intera sulla tessera t1050_900 di H2: K2, PH-5 e C2 restituiscono (dr, dc) = (-8, -4) esatti.
T3 identita': con FIX = ottimo libero di C7 su t1800_2700 (interno ai limiti) e le K2, PH-5 di C7 come partenze, NLL di C2 entro 1 da C7.
Mutanti (copie modificate di C9_recipe.py, catena intera su t1050_900): M1 segno invertito, M2 limiti di R5 non sostituiti (K2 e PH-5 liberi); rilevati da T2.
Uscite in /mnt/micron/geo_spatialtrans/C9_run/gcode (fuori da git). Stampa PASS o FAIL per asserzione e RESULT n/m PASS.
  .venv/bin/python -B tools/costruzione/C9_test.py"""
import os, sys, json, subprocess, shutil
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"; G = f"{M}/C9_run/gcode"; C7ROOT = f"{M}/C7_run/recipe"
PY = [f"{REPO}/.venv/bin/python", "-B"]; SRC = f"{REPO}/tools/costruzione/C9_recipe.py"
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
res = []
def check(name, ok, info=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (f"  {info}" if info else ""), flush=True)

def run(script, root, fix=None, args=("one", "t1050_900"), seed_c7=None):
    env = dict(ENV, C7R_ROOT=root, C7R_RES=f"{root}/res")
    if fix: env["C9_FIX"] = fix
    os.makedirs(f"{root}/res", exist_ok=True)
    subprocess.run(PY + [script, "prep"], env=env, check=True, capture_output=True, cwd=REPO)
    if seed_c7:                                          # partenze di C7 (K2 e PH-5) per T3
        os.makedirs(f"{root}/ph5_s0.7", exist_ok=True)
        shutil.copy(f"{C7ROOT}/tiles/H2/{seed_c7}.json", f"{root}/tiles/H2/{seed_c7}.json")
        shutil.copy(f"{C7ROOT}/ph5_s0.7/H2_{seed_c7}.json", f"{root}/ph5_s0.7/H2_{seed_c7}.json")
    return subprocess.Popen(PY + [script] + list(args), env=env, cwd=REPO, stdout=open(f"{root}/run.log", "w"), stderr=subprocess.STDOUT)

def offsets(root, tile):
    k2 = json.load(open(f"{root}/tiles/H2/{tile}.json"))["K2"]; p5 = json.load(open(f"{root}/ph5_s0.7/H2_{tile}.json"))["fit"]
    c2 = json.load(open(f"{root}/s20/edges/H2_{tile}.json"))["C2"]
    return {"K2": (k2["dr"], k2["dc"]), "PH5": (p5["dr"], p5["dc"]), "C2": (c2["dr"], c2["dc"])}

def mutant(name, old, new):
    s = open(SRC).read(); assert s.count(old) == 1, name; p = f"{G}/mut_{name}.py"; open(p, "w").write(s.replace(old, new)); return p

if __name__ == "__main__":
    if os.path.exists(G): shutil.rmtree(G)
    os.makedirs(G)
    # T1 nello stesso processo
    sys.argv = ["C9_recipe.py"]; os.environ["C7R_ROOT"] = f"{G}/t1"; os.environ["C7R_RES"] = f"{G}/t1/res"
    sys.path.insert(0, f"{REPO}/tools/costruzione"); import C9_recipe as Q
    for m in ("K1", "K2"):
        b, o = Q.C._bounds(m), Q._R5_ORIG(m)
        check(f"T1 R5 {m} scarto fissato", b[-2] == (-8.0, -8.0) and b[-1] == (-4.0, -4.0), str(b[-2:]))
        check(f"T1 R5 {m} altri limiti invariati", b[:-2] == list(o[:-2]))
    for r in ("C0", "C2"):
        b, o = Q.S.bounds(r), Q._S20_ORIG(r)
        check(f"T1 S2.0 {r} scarto fissato", tuple(b[-2]) == (-8.0, -8.0) and tuple(b[-1]) == (-4.0, -4.0), str(b[-2:]))
        check(f"T1 S2.0 {r} altri limiti invariati", b[:-2] == list(o[:-2]))
    c7 = json.load(open(f"{C7ROOT}/s20/edges/H2_t1800_2700.json"))["C2"]
    P = {"T2": run(SRC, f"{G}/t2"),
         "T3": run(SRC, f"{G}/t3", fix=f"{c7['dr']!r},{c7['dc']!r}", args=("one", "t1800_2700"), seed_c7="t1800_2700"),
         "M1": run(mutant("M1", 'FIX = tuple(float(x) for x', 'FIX = tuple(-float(x) for x'), f"{G}/m1"),
         "M2": run(mutant("M2", "C._bounds = r5_bounds; S.bounds = s20_bounds", "S.bounds = s20_bounds"), f"{G}/m2")}
    for k, p in P.items(): p.wait(); check(f"{k} corsa conclusa", p.returncode == 0, f"rc {p.returncode}")
    o = offsets(f"{G}/t2", "t1050_900")
    for st, v in o.items(): check(f"T2 {st} scarto = (-8, -4)", v == (-8.0, -4.0), str(v))
    c3 = json.load(open(f"{G}/t3/s20/edges/H2_t1800_2700.json"))["C2"]
    check("T3 scarto fissato all'ottimo di C7", (c3["dr"], c3["dc"]) == (c7["dr"], c7["dc"]), str((c3["dr"], c3["dc"])))
    check("T3 NLL di C2 entro 1 da C7", abs(c3["nll"] - c7["nll"]) <= 1.0, f"C9 {c3['nll']:.4f} C7 {c7['nll']:.4f}")
    for m in ("M1", "M2"):
        try: om = offsets(f"{G}/{m.lower()}", "t1050_900"); hit = any(v != (-8.0, -4.0) for v in om.values())
        except Exception as e: om, hit = repr(e)[:80], True
        check(f"mutante {m} rilevato", hit, str(om))
    print(f"RESULT {sum(res)}/{len(res)} PASS")
