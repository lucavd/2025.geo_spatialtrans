"""tools/costruzione/C8_test.py - costruzione 8, cancello G-CODE (docs/costruzione/REGOLA_C8.md, «Cancelli»): batteria di test dello
spostamento delle etichette, del parametro senza l'area stessa, dell'arrotondamento e del segno, con 4 mutanti che devono essere rilevati.
Scrive solo sotto $M/C8_run/test. Stampa PASS/FAIL per asserzione; codice d'uscita 0 solo se tutto passa.
Uso: .venv/bin/python -B tools/costruzione/C8_test.py"""
import os, sys, json, math, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import C8_common as C8, C7_common as C7, C8_shiftest as SE
import numpy as np, pandas as pd
T = C7.out(f"{C8.ROOT}/test/x").rsplit("/", 1)[0]; shutil.rmtree(T, ignore_errors=True); os.makedirs(T)
R = []
def ok(name, cond, info=""): R.append((name, bool(cond))); print(("PASS " if cond else "FAIL ") + name + (f"  [{info}]" if info else ""), flush=True)

# --- griglia sintetica ---
rows, cols = np.meshgrid(np.arange(20), np.arange(30), indexing="ij")
b = pd.DataFrame(dict(bin_id=np.arange(600), row=rows.ravel() + 100, col=cols.ravel() + 200, label=0))
b.loc[(b.row == 105) & (b.col == 205), "label"] = 7; b.loc[(b.row == 110) & (b.col == 220), "label"] = 9
s = C8.shift_label_col(b, 4, 2)
ok("T1 label moved (r,c)->(r+4,c+2)", s.loc[(s.row == 109) & (s.col == 207), "label"].item() == 7 and s.loc[(s.row == 114) & (s.col == 222), "label"].item() == 9)
ok("T1 vacated bin = 0, only two labels", s.loc[(s.row == 105) & (s.col == 205), "label"].item() == 0 and (s.label > 0).sum() == 2)
ok("T1 other columns unchanged", s.drop(columns="label").equals(b.drop(columns="label")) and s.label.dtype == b.label.dtype)
b2 = b.copy(); b2["label"] = np.arange(600) + 1; back = C8.shift_label_col(C8.shift_label_col(b2, 4, 2), -4, -2)
inner = (back.row >= 104) & (back.row < 116) & (back.col >= 202) & (back.col < 228)
ok("T2 +n then -n = identity in the interior", (back.label[inner] == b2.label[inner]).all())
e = C8.shift_label_col(b2, -3, 5); ok("T2 edge bins without source = 0", (e.label[(e.col < 205)] == 0).all())

# --- aree vere: identita' a (0, 0), solo label cambia, equivalenza con lo spostamento della revisione ---
srcY = C7.src_dir("lung", 5); srcV = f"{C8.VDIR['lung']}/{C8.vname('lung', 5)}"
for kind, src in (("sim", srcY), ("real", srcV)):
    d0 = f"{T}/{kind}_00"; C8.apply(src, d0, 0, 0, kind, force=True)
    files = C7.SIM_FILES if kind == "sim" else C8.V_FILES
    ok(f"T3 {kind}: (0,0) forced rewrite -> every file bit-identical", all(C7.md5(f"{src}/{f}") == C7.md5(f"{d0}/{f}") for f in files))
    d1 = f"{T}/{kind}_42"; C8.apply(src, d1, 4, 2, kind)
    a0, a1 = pd.read_parquet(f"{src}/bins.parquet"), pd.read_parquet(f"{d1}/bins.parquet")
    ok(f"T4 {kind}: only label column differs", a1.drop(columns="label").equals(a0.drop(columns="label")) and not a1.label.equals(a0.label))
    ok(f"T4 {kind}: other files bit-identical", all(C7.md5(f"{src}/{f}") == C7.md5(f"{d1}/{f}") for f in files if f != "bins.parquet"))
    ok(f"T4 {kind}: labels are a subset, lost share < 3 %", set(a1.label.unique()) <= set(a0.label.unique()) and (a1.label > 0).sum() / (a0.label > 0).sum() > 0.97,
       f"{(a1.label > 0).sum() / (a0.label > 0).sum():.4f}")
    L0, U0, _ = SE.load(src); L1, U1, _ = SE.load(d1)
    ok(f"T5 {kind}: equals grev shift_labels(L, 4, 2) on the grid", np.array_equal(L1, SE.shift_labels(L0, 4, 2)) and np.array_equal(U1, U0))

# --- parametro senza l'area stessa, arrotondamento ---
G = pd.read_csv(C8.GREV); fake = G.copy(); m = fake.area == "CF_run/runs/V/H2_stroma_1"; fake.loc[m, ["s_row", "s_col"]] = [40.0, -40.0]
fp = f"{T}/grev_fake.csv"; fake.to_csv(fp, index=False)
Lr, Lf = C8.loo("lung"), C8.loo("lung", fp); i_s1 = 5
ok("T6 own area excluded: outlier in area i does not change s_i", Lf[i_s1] == Lr[i_s1])
ok("T6 the outlier does reach the other areas' medians", any(Lf[i] != Lr[i] for i in range(10) if i != i_s1))
ok("T7 rounding floor(x+0.5)", [C8.rnd(x) for x in (-4.105, 1.5, -0.5, 0.315, -0.95, -2.19)] == [-4, 2, 0, 0, -1, -2])
ok("T7 lung/colon parameters", C8.shift_bins("lung", "Yreg", 0) == (4, 2) and C8.shift_bins("lung", "Vreg", 0) == (-4, -2) and
   C8.shift_bins("lung", "Yreg_half", 0) == (2, 1) and C8.shift_bins("colon", "Yreg", 0) == (1, 0) and C8.shift_bins("colon", "Vreg", 0) == (-1, 0))

# --- segno: lo stimatore ritrova lo sfasamento imposto su un'area Ysub (s circa 0) ---
L0, U0, _ = SE.load(srcY); base = SE.analyse(L0, U0, nboot=0)[0]; est = SE.analyse(SE.shift_labels(L0, 4, 2), U0, nboot=0)[0]
dr_um, dc_um = est["s_row"] - base["s_row"], est["s_col"] - base["s_col"]
ok("T8 Ysub stroma 1 baseline |s| < 1 um", abs(base["s_row"]) < 1 and abs(base["s_col"]) < 1, f"{base['s_row']:.2f},{base['s_col']:.2f}")
ok("T8 labels +4,+2 -> s = -8,-4 um within 1 um", abs(est["s_row"] + 8) < 1 and abs(est["s_col"] + 4) < 1, f"{est['s_row']:.2f},{est['s_col']:.2f}")
# porting dello stimatore: stime puntuali della revisione su 2 aree vere
for nm in ("H2_stroma_1", "H2_tumour_1"):
    L, U, _ = SE.load(f"{C8.VDIR['lung']}/{nm}"); r = SE.analyse(L, U, nboot=0)[0]; g = G[G.area == f"CF_run/runs/V/{nm}"].iloc[0]
    ok(f"T9 port of grev estimator reproduces {nm} (1e-6 um)", abs(r["s_row"] - g.s_row) < 1e-6 and abs(r["s_col"] - g.s_col) < 1e-6, f"{r['s_row']:.4f} vs {g.s_row:.4f}")

# --- mutanti: ciascuno deve far fallire almeno un controllo ---
def mut_sign(b, dr, dc): return C8.shift_label_col(b, -dr, -dc)
def mut_swap(b, dr, dc): return C8.shift_label_col(b, dc, dr)
mu = {}
x = mut_sign(b, 4, 2); mu["sign inverted"] = not (x.loc[(x.row == 109) & (x.col == 207), "label"].item() == 7)
x = mut_swap(b, 4, 2); mu["axes swapped"] = not (x.loc[(x.row == 109) & (x.col == 207), "label"].item() == 7)
mu["own area not excluded"] = C8.loo("lung", fp, exclude_self=False)[i_s1] != Lr[i_s1]
mu["truncation instead of rounding"] = [int(x) for x in (-4.105, 1.5, -0.5, 0.315, -0.95, -2.19)] != [-4, 2, 0, 0, -1, -2]
for k, v in mu.items(): ok(f"M mutant detected: {k}", v)
n_ok = sum(v for _, v in R); print(f"C8_TEST {'PASS' if n_ok == len(R) else 'FAIL'} {n_ok}/{len(R)}")
json.dump({"n": len(R), "pass": n_ok, "results": R}, open(f"{T}/C8_test.json", "w"), indent=1)
sys.exit(0 if n_ok == len(R) else 1)
