"""tools/sonda/C5_full_post.py - costruzione 5, parte 2 (docs/costruzione/REGOLA_C5.md, cancello G-FULL): controlli per unita' dopo ogni passo.
  f1   sottotipi (params/sub_i.npz, tutte le 10 aree: array uguali, md5; sub_i.json) e file di Ysub (X.parquet, bins.parquet, cells.parquet,
       territory.npy, cell_truth.npz) contro C3_costr: md5 (regola) e, per i .npz, anche array uguali (descrittivo).
  f2u  catena HLCA per unita': misure (measures/Ysub/<u>.json) contro C3 (campi di tempo esclusi), md5 delle uscite di bin2cell e RCTD, json senza sec.
  f3u  A5 per unita': ENACT/bin2cell (C3_A5.py) contro C3_costr/A5 (unit.json senza sec e percorsi, cells.parquet, exp_b2c.npy, assegnazioni ENACT md5)
       e C5_A5.py contro la parte 1 (C5_costr/A5/Ysub/<u>/unit.json senza sec e percorsi, cells.parquet, prof_groups.csv).
  f4u  catena U: uscite di bin2cell identiche a quelle della catena HLCA (regola di tools/sonda/S9_U_post.py: md5 di exp_labels_expanded.npy, blocks.csv,
       blocks_counts.mtx; campi e colonne indipendenti dal riferimento di b2c_label.json e cells_label.parquet); catena C: righe presenti, senza NaN;
       CellTypist rieseguito su un'unita' di S9 identico (file e json, tempi esclusi).
  table   F2: tools/sonda/S3_table.py sulle misure HLCA -> $C5F_RES/area_values.csv, confronto con le righe Ysub di C3 (rctd_sec escluso);
          F4: S3_table.py sulle misure U -> area_values_U_Ysub.csv; C5_full_ct.py table -> area_values_C_Ysub.csv (solo con le 10 unita').
  gates   riepilogo $C5F_RES/gates_full.json da tutti i file gate_*.json.
Ogni comando scrive $C5F_RES/gate_<comando>.json e stampa solo esiti. Uso: .venv/bin/python -B tools/sonda/C5_full_post.py <comando> [arm run]"""
import os, sys, json, glob, subprocess, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C5_full_common as F
R, RES, C3 = F.ROOT, F.RES, F.C3; os.chdir(F.REPO)
SIMF = ["X.parquet", "bins.parquet", "cells.parquet", "territory.npy", "cell_truth.npz"]
def npz_eq(a, b):
    za, zb = np.load(a), np.load(b)                     # NaN = NaN sui float (dens, dens_t hanno NaN per i tipi senza cellule)
    eq = lambda x, y: x.dtype == y.dtype and x.shape == y.shape and np.array_equal(x, y, equal_nan=x.dtype.kind in "fc")
    return bool(set(za.files) == set(zb.files) and all(eq(za[k], zb[k]) for k in za.files))
def jload(p): return json.load(open(p))
def out(name, g):
    F.dump(g, f"{RES}/gate_{name}.json"); print(json.dumps({k: v for k, v in g.items() if not isinstance(v, (list, dict))} | {"failing": g.get("failing", [])}))

def f1():
    par = []
    for i in range(10):
        a, b = f"{R}/params/sub_{i}.npz", f"{C3}/params/sub_{i}.npz"; ja, jb = jload(f"{R}/params/sub_{i}.json"), jload(f"{C3}/params/sub_{i}.json")
        md, bad = F.maxdiff(ja, jb)
        par.append(dict(i=i, arrays_equal=npz_eq(a, b), md5_npz=F.md5(a) == F.md5(b), json_equal=bool(md == 0 and not bad), md5_json=F.md5(f"{R}/params/sub_{i}.json") == F.md5(f"{C3}/params/sub_{i}.json")))
    runs = []
    for i in F.IDX:
        u = f"{F.unit(i)}_k0"; r = dict(unit=u)
        for f in SIMF:
            a, b = f"{R}/runs/Ysub/{u}/{f}", f"{C3}/runs/Ysub/{u}/{f}"; r[f"md5_{f}"] = F.md5(a) == F.md5(b)
            if f.endswith(".npz"): r[f"arrays_{f}"] = npz_eq(a, b)
        r["md5_all"] = all(r[f"md5_{f}"] for f in SIMF); runs.append(r)
    g = {"params_arrays_equal": f"{sum(p['arrays_equal'] for p in par)}/10", "params_md5_npz_equal": f"{sum(p['md5_npz'] for p in par)}/10",
         "params_json_equal": f"{sum(p['json_equal'] for p in par)}/10", "runs_md5_all_equal": f"{sum(r['md5_all'] for r in runs)}/{len(runs)}",
         "runs_cell_truth_arrays_equal": f"{sum(r['arrays_cell_truth.npz'] for r in runs)}/{len(runs)}",
         "pass_params": all(p["arrays_equal"] for p in par), "pass_runs_md5": all(r["md5_all"] for r in runs),
         "failing": [r["unit"] for r in runs if not r["md5_all"]], "params": par, "runs": runs}
    g["pass"] = bool(g["pass_params"] and g["pass_runs_md5"]); out("f1", g)

CHAIN_MD5 = ["exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx", "rctd_blocks.csv", "labels_transferred.parquet", "cells_label.parquet"]
def f2u():
    rows = []
    for i in F.IDX:
        u = F.unit(i); d, o = f"{R}/runs/Ysub/{u}_k0", f"{C3}/runs/Ysub/{u}_k0"; r = dict(unit=u)
        md, bad = F.maxdiff(jload(f"{R}/measures/Ysub/{u}.json"), jload(f"{C3}/measures/Ysub/{u}.json"), skip=("b2c_sec", "rctd_sec", "measures_sec"))
        r.update(measures_maxdiff=md, measures_other=bad, measures_equal=bool(md <= 1e-12 and not bad))
        for f in CHAIN_MD5: r[f"md5_{f}"] = F.md5(f"{d}/{f}") == F.md5(f"{o}/{f}")
        for f in ("b2c_label.json", "rctd.json"):
            m2, b2 = F.maxdiff(jload(f"{d}/{f}"), jload(f"{o}/{f}"), skip=("sec",)); r[f"{f}_equal_wo_sec"] = bool(m2 == 0 and not b2)
        r["ok"] = bool(r["measures_equal"] and all(r[f"md5_{f}"] for f in CHAIN_MD5) and r["b2c_label.json_equal_wo_sec"] and r["rctd.json_equal_wo_sec"])
        rows.append(r)
    out("f2u", {"n": len(rows), "n_ok": sum(r["ok"] for r in rows), "pass": all(r["ok"] for r in rows), "failing": [r["unit"] for r in rows if not r["ok"]], "units": rows})

EMS = ["naive", "weighted_by_area", "weighted_by_gene", "weighted_by_cluster"]
def f3u():
    rows = []
    for i in F.IDX:
        u = f"{F.unit(i)}_k0"; a, b = f"{R}/A5/Ysub/{u}", f"{C3}/A5/Ysub/{u}"; r = dict(unit=u)
        md, bad = F.maxdiff(jload(f"{a}/unit.json"), jload(f"{b}/unit.json"), skip=("sec", "d")); r.update(c3_unit_maxdiff=md, c3_unit_other=bad)
        r["c3_cells_equal"] = bool(pd.read_parquet(f"{a}/cells.parquet").equals(pd.read_parquet(f"{b}/cells.parquet")))
        r["c3_exp_b2c_md5"] = F.md5(f"{a}/exp_b2c.npy") == F.md5(f"{b}/exp_b2c.npy")
        r["c3_enact_assign_md5"] = all(F.md5(f"{a}/enact/{m}/{s}/patch_0_0.csv") == F.md5(f"{b}/enact/{m}/{s}/patch_0_0.csv") for m in EMS for s in ("assign", "lookup"))
        c, p = f"{R}/A5c5/Ysub/{u}", f"{F.C5P1}/Ysub/{u}"
        md5_, bad5 = F.maxdiff(jload(f"{c}/unit.json"), jload(f"{p}/unit.json"), skip=("sec", "d", "a5")); r.update(c5_unit_maxdiff=md5_, c5_unit_other=bad5)
        r["c5_cells_equal"] = bool(pd.read_parquet(f"{c}/cells.parquet").equals(pd.read_parquet(f"{p}/cells.parquet")))
        r["c5_prof_equal"] = bool(pd.read_csv(f"{c}/prof_groups.csv").equals(pd.read_csv(f"{p}/prof_groups.csv")))
        r["c5_gates_ok"] = bool(jload(f"{c}/unit.json")["gates"]["ok"])
        r["ok_c3"] = bool(md <= 1e-12 and not bad and r["c3_cells_equal"] and r["c3_exp_b2c_md5"] and r["c3_enact_assign_md5"])
        r["ok_part1"] = bool(md5_ <= 1e-12 and not bad5 and r["c5_cells_equal"] and r["c5_prof_equal"])
        r["ok"] = bool(r["ok_c3"] and r["ok_part1"]); rows.append(r)
    out("f3u", {"n": len(rows), "n_ok_scores_equal_part1": sum(r["ok_part1"] for r in rows), "n_ok_enact_equal_C3": sum(r["ok_c3"] for r in rows),
                "pass": all(r["ok_part1"] for r in rows), "pass_with_C3_enact": all(r["ok"] for r in rows), "failing": [r["unit"] for r in rows if not r["ok"]], "units": rows})

REFDEP = lambda k: k in ("types", "sec") or k.startswith("foreign_") or k.startswith("n_typed_")
def b2c_same(d, o):
    r = {}
    for f in ("exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx"): r[f"md5eq_{f}"] = bool(os.path.exists(f"{d}/{f}") and F.md5(f"{d}/{f}") == F.md5(f"{o}/{f}"))
    ja, jb = jload(f"{d}/b2c_label.json"), jload(f"{o}/b2c_label.json"); ka = {k for k in ja if not REFDEP(k)}; kb = {k for k in jb if not REFDEP(k)}
    r["b2c_json_refindep_eq"] = bool(ka == kb and all(ja[k] == jb[k] for k in ka))
    ta, tb = pd.read_parquet(f"{d}/cells_label.parquet"), pd.read_parquet(f"{o}/cells_label.parquet")
    ca = [c for c in ta.columns if not c.startswith("foreign_")]; cb = [c for c in tb.columns if not c.startswith("foreign_")]
    r["cells_label_refindep_eq"] = bool(ca == cb and ta[ca].equals(tb[cb])); r["b2c_identical"] = all(r.values()); return r

def f4u(arm="V", run="H2_tumour_1"):
    rows = []
    for i in F.IDX:
        u = F.unit(i); r = dict(unit=u, **b2c_same(f"{R}/U/runs/Ysub/{u}_k0", f"{R}/runs/Ysub/{u}_k0"))
        r["U_measures_present"] = os.path.getsize(f"{R}/U/measures/Ysub/{u}.json") > 0
        jc = jload(f"{R}/C/Ysub/{u}.json"); r["C_row_present_no_nan"] = bool(all(np.isfinite(float(jc[m])) for m in ("M1", "M2", "M3", "M4", "M5", "M6")))
        rows.append(r)
    a, b = f"{R}/C_rerun/{arm}/{run}", f"{F.S9}/C/{arm}/{run}"
    md, bad = F.maxdiff(jload(f"{a}.json"), jload(f"{b}.json"), skip=("rctd_sec", "sec_total"))
    rr = {"unit": f"{arm}/{run}", "json_maxdiff_wo_time": md, "json_other": bad}
    for s in ("cells", "blocks"):
        rr[f"{s}_parquet_equal"] = bool(pd.read_parquet(f"{a}_{s}.parquet").equals(pd.read_parquet(f"{b}_{s}.parquet"))); rr[f"{s}_parquet_md5"] = F.md5(f"{a}_{s}.parquet") == F.md5(f"{b}_{s}.parquet")
        rr[f"{s}_prob_equal"] = bool(np.array_equal(np.load(f"{a}_{s}_prob.npy"), np.load(f"{b}_{s}_prob.npy"))); rr[f"{s}_prob_md5"] = F.md5(f"{a}_{s}_prob.npy") == F.md5(f"{b}_{s}_prob.npy")
    rr["identical"] = bool(md == 0 and not bad and all(v for k, v in rr.items() if k.endswith(("_equal", "_md5"))))
    out("f4u", {"n": len(rows), "n_b2c_identical": sum(r["b2c_identical"] for r in rows), "n_C_present": sum(r["C_row_present_no_nan"] for r in rows),
                "celltypist_rerun_identical": rr["identical"], "pass": bool(all(r["b2c_identical"] and r["U_measures_present"] and r["C_row_present_no_nan"] for r in rows) and rr["identical"]),
                "failing": [r["unit"] for r in rows if not r["b2c_identical"]], "units": rows, "celltypist_rerun": rr})

def table():
    assert F.ALL, "table solo con le 10 unita'"
    subprocess.run(["python3", "tools/sonda/S3_table.py", f"{R}/measures", f"{RES}/area_values.csv"], check=True)
    subprocess.run(["python3", "tools/sonda/S3_table.py", f"{R}/U/measures", f"{RES}/area_values_U_Ysub.csv"], check=True)
    subprocess.run([".venv-enact/bin/python", "-B", "tools/sonda/C5_full_ct.py", "table", f"{RES}/area_values_C_Ysub.csv"], check=True)
    new = pd.read_csv(f"{RES}/area_values.csv"); old = pd.read_csv("results/costruzione/C3/area_values.csv"); old = old[old.arm == "Ysub"].reset_index(drop=True)
    cols = [c for c in old.columns if c != "rctd_sec"]
    g = {"rows": [len(new), len(old)], "same_columns": list(new.columns) == list(old.columns),
         "equal_wo_rctd_sec": bool(new[cols].reset_index(drop=True).equals(old[cols])), "M_maxabsdiff": float((new[["M1", "M2", "M3", "M4", "M5", "M6"]] - old[["M1", "M2", "M3", "M4", "M5", "M6"]]).abs().max().max()),
         "U_rows": int(len(pd.read_csv(f"{RES}/area_values_U_Ysub.csv"))), "C_rows": int(len(pd.read_csv(f"{RES}/area_values_C_Ysub.csv")))}
    g["pass"] = bool(g["same_columns"] and g["equal_wo_rctd_sec"] and g["U_rows"] == 10 and g["C_rows"] == 10); out("table", g)

def gates():
    G = {}
    for f in sorted(glob.glob(f"{RES}/gate_*.json")):
        j = jload(f); G[os.path.basename(f)[5:-5]] = {k: v for k, v in j.items() if not isinstance(v, (list, dict)) or k in ("failing",)}
    d = {}
    for k, f in (("F2_D", "D.json"), ("F4_U", "A4_U.json"), ("F4_C", "A4_C.json")):
        if os.path.exists(f"{RES}/{f}"): d[k] = jload(f"{RES}/{f}").get("G-FULL")
    md5 = None
    if os.path.exists(f"{RES}/md5_before.txt") and os.path.exists(f"{RES}/md5_after.txt"):
        md5 = open(f"{RES}/md5_before.txt").read() == open(f"{RES}/md5_after.txt").read()
    gf = {"F1": G.get("f1", {}).get("pass"), "F2_units": G.get("f2u", {}).get("pass"), "F2_table": G.get("table", {}).get("pass"),
          "F2_D_A2": (d.get("F2_D") or {}).get("pass"), "F3": G.get("f3u", {}).get("pass"), "F4_units": G.get("f4u", {}).get("pass"),
          "F4_U_tetto_pavimento": (d.get("F4_U") or {}).get("pass"), "F4_C_tetto_pavimento": (d.get("F4_C") or {}).get("pass"), "G-MD5": md5}
    res = {"rule": "docs/costruzione/REGOLA_C5.md", "root": R, "units": F.IDX, "G-FULL": gf, "G-FULL_pass": bool(all(v is True for v in gf.values())), "steps": G, "D_gates": d}
    F.dump(res, f"{RES}/gates_full.json"); print(json.dumps(gf))

if __name__ == "__main__":
    c = sys.argv[1]; {"f1": f1, "f2u": f2u, "f3u": f3u, "f4u": lambda: f4u(*sys.argv[2:4]), "table": table, "gates": gates}[c]()
