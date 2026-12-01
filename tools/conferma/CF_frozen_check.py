"""tools/conferma/CF_frozen_check.py - conferma, cancello G-FROZEN, seconda parte (REGOLA_CF:82): il driver in CF_MODE=dev, con le aree e le
radici di sviluppo, rigenera un'unita' di C5 (Ysub, misure HLCA e U, CellTypist, A5) identica a /mnt/micron/geo_spatialtrans/C5_full
(md5 identici, oppure scarto numerico <= 1e-12 sui JSON senza i campi di tempo e di percorso). Regole di confronto come
tools/sonda/C5_full_post.py (f1 :26-44, f2u :46-58, f3u :60-78, f4u :80-106). Controlli in piu' sui passi di hold rifatti in dev su una sola
area (esportazione di V, P, parametri e simulazione di B, profilo intorno al nucleo), contro S3_sonda e C1_costr.
Uscita: <CF_RES>/G-FROZEN.json e G-FROZEN.csv. Uso: .venv/bin/python -B tools/conferma/CF_frozen_check.py"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
import numpy as np, pandas as pd
assert CF.MODE == "dev", "G-FROZEN si verifica in dev"
sys.path.insert(0, CF.SONDA); import C5_full_common as F5
REF = f"{CF.M}/C5_full"; S3 = f"{CF.M}/S3_sonda"; Rt = CF.ROOT; rows = []
def rec(group, name, kind, ok, value=""):
    rows.append(dict(group=group, item=name, kind=kind, ok=bool(ok), value=str(value)))
def md5eq(group, a, b, name=None):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, name or os.path.basename(a), "md5", False, f"mancante: {a if not os.path.exists(a) else b}"); return
    ma, mb = CF.md5(a), CF.md5(b); rec(group, name or os.path.basename(a), "md5", ma == mb, ma)
def jsoneq(group, a, b, skip=(), name=None):
    if not (os.path.exists(a) and os.path.exists(b)): rec(group, name or os.path.basename(a), "json", False, "mancante"); return
    md, bad = F5.maxdiff(json.load(open(a)), json.load(open(b)), skip=skip); rec(group, name or os.path.basename(a), f"json max|diff| (senza {','.join(skip)})", md <= 1e-12 and not bad, f"{md:.3g} {bad[:3]}")
def npzeq(group, a, b):
    za, zb = np.load(a), np.load(b); ok = set(za.files) == set(zb.files) and all(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind in "fc") for k in za.files)
    rec(group, os.path.basename(a), "npz arrays", ok)
def pqeq(group, a, b, name=None):
    ok = pd.read_parquet(a).equals(pd.read_parquet(b)); rec(group, name or os.path.basename(a), "parquet equals", ok)
TIME = ("sec", "b2c_sec", "rctd_sec", "measures_sec", "sec_export", "sec_total")
for i in CF.IDX:
    u = CF.dirname("Ysub", i); lab = CF.label("Ysub", i)
    # F1: sottotipi (tutte le 10 aree: C3_sim_sub fit) e file del simulato
    if i == CF.IDX[0]:
        for j in range(10):
            md5eq("F1 sottotipi", f"{Rt}/params/sub_{j}.npz", f"{REF}/params/sub_{j}.npz"); npzeq("F1 sottotipi", f"{Rt}/params/sub_{j}.npz", f"{REF}/params/sub_{j}.npz")
            md5eq("F1 sottotipi", f"{Rt}/params/sub_{j}.json", f"{REF}/params/sub_{j}.json")
    a, b = f"{Rt}/runs/Ysub/{u}", f"{REF}/runs/Ysub/{u}"
    for fn in ("X.parquet", "bins.parquet", "cells.parquet", "territory.npy", "cell_truth.npz", "genes.tsv", "cells_src.parquet"): md5eq(f"F1 Ysub {u}", f"{a}/{fn}", f"{b}/{fn}")
    jsoneq(f"F1 Ysub {u}", f"{a}/S4_check.json", f"{b}/S4_check.json", skip=("sec",)); jsoneq(f"F1 Ysub {u}", f"{a}/export.json", f"{b}/export.json", skip=("sec",))
    jsoneq(f"F1 Ysub {u}", f"{a}/C3_check.json", f"{b}/C3_check.json", skip=("sub_params",))
    # F2: catena HLCA
    jsoneq(f"F2 HLCA {lab}", f"{Rt}/measures/Ysub/{lab}.json", f"{REF}/measures/Ysub/{lab}.json", skip=("b2c_sec", "rctd_sec", "measures_sec"))
    for fn in ("exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx", "rctd_blocks.csv", "labels_transferred.parquet", "cells_label.parquet"): md5eq(f"F2 HLCA {lab}", f"{a}/{fn}", f"{b}/{fn}")
    for fn in ("b2c_label.json", "rctd.json"): jsoneq(f"F2 HLCA {lab}", f"{a}/{fn}", f"{b}/{fn}", skip=("sec",))
    # F4: catena U (LuCA) e catena C (CellTypist)
    au, bu = f"{Rt}/U/runs/Ysub/{u}", f"{REF}/U/runs/Ysub/{u}"
    jsoneq(f"F4 U {lab}", f"{Rt}/U/measures/Ysub/{lab}.json", f"{REF}/U/measures/Ysub/{lab}.json", skip=("b2c_sec", "rctd_sec", "measures_sec"))
    for fn in ("exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx", "rctd_blocks.csv", "labels_transferred.parquet", "cells_label.parquet"): md5eq(f"F4 U {lab}", f"{au}/{fn}", f"{bu}/{fn}")
    for fn in ("b2c_label.json", "rctd.json"): jsoneq(f"F4 U {lab}", f"{au}/{fn}", f"{bu}/{fn}", skip=("sec",))
    for fn in ("exp_labels_expanded.npy", "blocks.csv", "blocks_counts.mtx"): md5eq(f"F4 U = HLCA {lab}", f"{au}/{fn}", f"{a}/{fn}", name=f"{fn} (U = HLCA)")
    jc, jr = f"{Rt}/C/Ysub/{lab}.json", f"{REF}/C/Ysub/{lab}.json"
    if os.path.exists(jc):
        A_, B_ = json.load(open(jc)), json.load(open(jr)); A_["diag"].pop("sec_total", None); B_["diag"].pop("sec_total", None)
        md, bad = F5.maxdiff(A_, B_, skip=("rctd_sec",)); rec(f"F4 C {lab}", f"{lab}.json", "json max|diff| (senza rctd_sec, sec_total)", md <= 1e-12 and not bad, f"{md:.3g} {bad[:3]}")
    else: rec(f"F4 C {lab}", f"{lab}.json", "json", False, "mancante")
    for s in ("cells", "blocks"):
        md5eq(f"F4 C {lab}", f"{Rt}/C/Ysub/{lab}_{s}.parquet", f"{REF}/C/Ysub/{lab}_{s}.parquet"); md5eq(f"F4 C {lab}", f"{Rt}/C/Ysub/{lab}_{s}_prob.npy", f"{REF}/C/Ysub/{lab}_{s}_prob.npy")
    # F3: A5 (bin2cell + ENACT di C3_A5, verita' di C5_A5)
    a5, b5 = f"{Rt}/A5/Ysub/{u}", f"{REF}/A5/Ysub/{u}"
    jsoneq(f"F3 A5 {u}", f"{a5}/unit.json", f"{b5}/unit.json", skip=("sec", "d")); pqeq(f"F3 A5 {u}", f"{a5}/cells.parquet", f"{b5}/cells.parquet"); md5eq(f"F3 A5 {u}", f"{a5}/exp_b2c.npy", f"{b5}/exp_b2c.npy")
    for mth in ("naive", "weighted_by_area", "weighted_by_gene", "weighted_by_cluster"):
        for sub in ("assign", "lookup"): md5eq(f"F3 A5 {u}", f"{a5}/enact/{mth}/{sub}/patch_0_0.csv", f"{b5}/enact/{mth}/{sub}/patch_0_0.csv", name=f"enact {mth} {sub}")
    c5a, c5b = f"{Rt}/A5c5/Ysub/{u}", f"{REF}/A5c5/Ysub/{u}"
    jsoneq(f"F3 Te {u}", f"{c5a}/unit.json", f"{c5b}/unit.json", skip=("sec", "d", "a5")); pqeq(f"F3 Te {u}", f"{c5a}/cells.parquet", f"{c5b}/cells.parquet")
    rec(f"F3 Te {u}", "prof_groups.csv", "csv equals", pd.read_csv(f"{c5a}/prof_groups.csv").equals(pd.read_csv(f"{c5b}/prof_groups.csv")))
# CellTypist rieseguito su un'unita' di S9 (come C5_full_post.f4u :97-103)
a, b = f"{Rt}/C_rerun/V/H2_tumour_1", f"{CF.M}/S9_sonda/C/V/H2_tumour_1"
if os.path.exists(f"{a}.json"):
    A_, B_ = json.load(open(f"{a}.json")), json.load(open(f"{b}.json")); md, bad = F5.maxdiff(A_, B_, skip=("rctd_sec", "sec_total")); rec("G-CT rerun S9 V H2_tumour_1", "json", "max|diff|", md == 0 and not bad, md)
    for s in ("cells", "blocks"): pqeq("G-CT rerun S9 V H2_tumour_1", f"{a}_{s}.parquet", f"{b}_{s}.parquet", name=f"{s}.parquet"); md5eq("G-CT rerun S9 V H2_tumour_1", f"{a}_{s}_prob.npy", f"{b}_{s}_prob.npy")
# passi di hold rifatti in dev su una sola area
x = f"{Rt}/xchk"
if os.path.isdir(x):
    for fn in ("bins.parquet", "X.parquet", "genes.tsv", "cells.parquet"): md5eq("hold-in-dev: esportazione V H2_tumour_1", f"{x}/runs/V/H2_tumour_1/{fn}", f"{S3}/runs/V/H2_tumour_1/{fn}")
    jsoneq("hold-in-dev: esportazione V H2_tumour_1", f"{x}/runs/V/H2_tumour_1/export.json", f"{S3}/runs/V/H2_tumour_1/export.json", skip=("sec_export",))
    jsoneq("hold-in-dev: esportazione V H2_tumour_1", f"{x}/seg/H2_tumour_1/crop.json", f"{S3}/seg/H2_tumour_1/crop.json")
    npzeq("hold-in-dev: esportazione V H2_tumour_1", f"{x}/seg/H2_tumour_1/stardist.npz", f"{S3}/seg/H2_tumour_1/stardist.npz")
    md5eq("hold-in-dev: P H2_tumour_1", f"{x}/runs/P/H2_tumour_1/X.parquet", f"{S3}/runs/P/H2_tumour_1/X.parquet")
    jsoneq("hold-in-dev: P H2_tumour_1", f"{x}/runs/P/H2_tumour_1/export.json", f"{S3}/runs/P/H2_tumour_1/export.json", skip=("sec_export",))
bb = f"{Rt}/bchk"
if os.path.isdir(bb):
    for t in ("tumour", "stroma"):
        npzeq("hold-in-dev: parametri di B", f"{bb}/B/params_{t}.npz", f"{S3}/B/params_{t}.npz"); md5eq("hold-in-dev: parametri di B", f"{bb}/B/params_{t}.json", f"{S3}/B/params_{t}.json")
    md5eq("hold-in-dev: parametri di B", f"{Rt}/repo_redirect/results/sonda/S3/B_params.json", f"{CF.REPO}/results/sonda/S3/B_params.json", name="B_params.json (copia reindirizzata)")
    for fn in ("X.parquet", "bins.parquet", "cells.parquet"): md5eq("hold-in-dev: B H2_tumour_1_k0", f"{bb}/runs/B/H2_tumour_1_k0/{fn}", f"{S3}/runs/B/H2_tumour_1_k0/{fn}")
    jsoneq("hold-in-dev: B H2_tumour_1_k0", f"{bb}/runs/B/H2_tumour_1_k0/B_check.json", f"{S3}/runs/B/H2_tumour_1_k0/B_check.json", skip=("sec", "src"))
for t in ("tumour", "stroma"):
    if os.path.exists(f"{Rt}/C1check/params/nuc_profile_{t}.json"): md5eq("hold-in-dev: profilo intorno al nucleo", f"{Rt}/C1check/params/nuc_profile_{t}.json", f"{CF.M}/C1_costr/params/nuc_profile_{t}.json")
T = pd.DataFrame(rows); T.to_csv(CF.out(f"{CF.RES}/G-FROZEN.csv"), index=False)
by = T.groupby("group").ok.agg(["sum", "count"]).reset_index()
g = {"pass": bool(T.ok.all()), "n": int(len(T)), "n_ok": int(T.ok.sum()), "failing": T[~T.ok].to_dict("records"), "by_group": by.to_dict("records")}
CF.dump(g, f"{CF.RES}/G-FROZEN.json"); print(json.dumps({k: g[k] for k in ("pass", "n", "n_ok")})); print(by.to_string(index=False))
for r in g["failing"]: print("FAIL", r)
