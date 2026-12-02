"""tools/generalita/CG_test.py - test del driver della prova sul colon (PASS/FAIL per asserzione; esce con 0 solo se tutto passa).
Nessuna lettura di espressione delle sezioni del colon (solo intestazioni h5 e percorsi); scritture solo sotto /tmp.
  1  G-FROZEN, prima parte: git diff vuoto dei file congelati contro 8f0a709 e nessun file congelato modificato o nuovo
  2  sovrascritture di S3_common in colon: bdir, image, SEC, guardia senza asserzione; H2 e H1 restano quelle originali
  3  geni: P2 (copia 3.0.0), P1, P5 hanno le stesse 18 085 feature, nello stesso ordine, di H2 del polmone; i geni del riferimento del colon stanno fra queste
  4  percorsi: check_layout rifiuta radici di sviluppo o della conferma (mutanti); out() rifiuta scritture fuori radice; writes_ok
  5  liste: 80 unita' (V 10, T 20, P 10, B 20, Ysub 10, Ylung 10), etichette P2_/P1_/P5_, regex di S3c_D, cartelle sotto CG_ROOT
  6  simulatore: patch_C3 colon e Ylung (radici, profilo del polmone, sottotipi comuni); mutante: senza sovrascrittura S4_sim_arms.S3 resta S3_sonda
  7  aree: le sostituzioni testuali compaiono una volta sola; una sostituzione assente fa fallire (mutante)
  8  metro: CG_D.compute su una tabella costruita dalla conferma (T1 = T5 = T della conferma, Ylung = Ysub) ritrova D_conferma.json entro 1e-12,
     differenze appaiate Ylung - Ysub e T1 - T5 nulle
  9  registri: riga di conferma 5 in HOLDOUT_LOG (contatore 3) e lettori in ALLOWED_READERS
 10  sintassi: compilazione dei CG_*.py, bash -n di CG_run.sh e CG_md5.sh
Uso: .venv/bin/python -B tools/generalita/CG_test.py"""
import os, sys, json, subprocess, glob
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
RESULTS = []
def check(name, ok, info=""):
    RESULTS.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (f"  [{info}]" if info != "" else ""), flush=True)
def sub(code, env_extra):
    env = dict(os.environ); env.update(env_extra); env.setdefault("OMP_NUM_THREADS", "1")
    p = subprocess.run([f"{REPO}/.venv/bin/python", "-B", "-c", code], cwd="/tmp", env=env, capture_output=True, text=True)
    lines = [l for l in p.stdout.splitlines() if l.startswith("{")]
    if p.returncode != 0 or not lines: return {"_error": (p.stderr or p.stdout)[-1500:], "_rc": p.returncode}
    return json.loads(lines[-1])
COLON = {"CG_MODE": "colon", "CG_ROOT": f"{M}/CG_run", "CG_RES": "/tmp/cgtest_res"}
PRE = f"import sys, json, os; sys.path.insert(0, {HERE!r}); import numpy as np; import CG_common as CG\n"
sys.path.insert(0, HERE)
# 1
FROZEN = ["tools/sonda", "tools/F3.1_b2c.py", "tools/F3.1_rctd.R", "tools/F3_3_common.py", "tools/F3.1_reference.py", "tools/py_stardist.sh", "tools/riesame_D.py", "tools/S2_5_common.py"]
d = subprocess.run(["git", "-C", REPO, "diff", "--stat", "8f0a709", "--"] + FROZEN, capture_output=True, text=True)
check("1a git diff 8f0a709 dei file congelati vuoto", d.returncode == 0 and d.stdout.strip() == "", d.stdout.strip()[-300:])
s = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--"] + FROZEN, capture_output=True, text=True)
check("1b nessun file congelato nuovo o modificato", s.returncode == 0 and s.stdout.strip() == "", s.stdout.strip()[-300:])
r = sub(PRE + "print(json.dumps({'f': CG.FROZEN}))", COLON); check("1c CG_common.FROZEN = lista di CF_test", r.get("f") == FROZEN, r)
# 2
r = sub(PRE + """
import S3_common as C; o = C.bdir("H2", "002"); C = CG.patch_S3_common()
out = {s: dict(b=C.bdir(s, "002"), be=os.path.isdir(C.bdir(s, "008")), im=C.image(s), ie=os.path.exists(C.image(s))) for s in ("P2", "P1", "P5")}
out["H2"] = dict(b=C.bdir("H2", "002"), orig=o, im=C.image("H2")); out["guard"] = C.guard([1.0, 5000.0], 10.0); out["guard_name"] = getattr(C.guard, "cg", "")
print(json.dumps(out))""", COLON)
ok = "_error" not in r
check("2a bdir colon = binned_outputs_x/binned_outputs, cartelle presenti", ok and all(r[s]["be"] and r[s]["b"].endswith("binned_outputs_x/binned_outputs/square_002um") for s in ("P2", "P1", "P5")), r if not ok else "")
check("2b image: P2 = H&E di data_real, P1 e P5 nella loro cartella, file presenti", ok and r["P2"]["im"].endswith("data_real/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_tissue_image.btf")
      and "CRC_P1_SR300" in r["P1"]["im"] and "CRC_P5_SR300" in r["P5"]["im"] and all(r[s]["ie"] for s in ("P2", "P1", "P5")))
check("2c H2 invariata (bdir e image originali)", ok and r["H2"]["b"] == r["H2"]["orig"] and "data_lung/H2" in r["H2"]["im"])
check("2d guardia senza asserzione (x oltre m - 50 accettato, restituisce il massimo)", ok and r["guard"] == 5000.0 and r["guard_name"] == "none")
# 3
import h5py, numpy as np
def feat(p):
    with h5py.File(p, "r") as h: return h["matrix/features/id"][:].astype(str)
lung = feat(f"{M}/data_lung/H2/visium/binned/binned_outputs/square_002um/filtered_feature_bc_matrix.h5")
for s, dd in (("P2", "data_bridge/CRC_P2_SR300"), ("P1", "data_holdout/CRC_P1_SR300"), ("P5", "data_holdout/CRC_P5_SR300")):
    f = feat(f"{M}/{dd}/binned_outputs_x/binned_outputs/square_002um/filtered_feature_bc_matrix.h5")
    check(f"3 {s}: feature identiche a H2 (n = {len(f)})", len(f) == 18085 and np.array_equal(f, lung))
rg = open(f"{M}/CG_run/ref/ref_L_genes.tsv").read().split(); check(f"3 riferimento del colon: {len(rg)} geni, tutti fra le feature", set(rg) <= set(lung) and len(rg) > 15000)
# 4
for bad in (f"{M}/CF_run/x", f"{M}/S3_sonda/x", f"{REPO}/results/conferma"):
    e = dict(COLON, CG_ROOT=bad) if not bad.startswith(REPO) else dict(COLON, CG_RES=bad)
    r = sub(PRE + "CG.check_layout(); print(json.dumps({'ok': 1}))", e); check(f"4 mutante: radice {bad} rifiutata", "_error" in r)
r = sub(PRE + "\ntry:\n    CG.out('/mnt/micron/geo_spatialtrans/S3_sonda/zz'); print(json.dumps({'refused': False}))\nexcept AssertionError: print(json.dumps({'refused': True}))", COLON)
check("4 out() rifiuta una scrittura fuori radice", r.get("refused") is True, r)
# 5
r = sub(PRE + """
J = {a: CG.jobs(a) for a in ("V", "T", "P", "B", "Ysub", "Ylung")}; import re
rx = all(re.search(r"_(tumour|stroma)_(\\d+)$", (row[1].rsplit("_k", 1)[0] if row[0] == "B" else row[1])) for v in J.values() for row in v)
print(json.dumps({"n": {a: len(v) for a, v in J.items()}, "rx": rx, "under": all(CG.under(row[2], CG.ROOT) for v in J.values() for row in v),
  "T": sorted({row[1][:3] for row in J["T"]}), "lab": sorted({row[1][:3] for a in ("V", "P", "B", "Ysub", "Ylung") for row in J[a]}),
  "yl": all(row[2].startswith(CG.ROOT + "/Ylung/runs/Ysub/H2_") for row in J["Ylung"]), "ncol": {len(row) for v in J.values() for row in v} == {7},
  "uniq": len({(row[0], row[1]) for v in J.values() for row in v}) == 80}))""", COLON)
check("5a 80 unita': V 10, T 20, P 10, B 20, Ysub 10, Ylung 10", r.get("n") == {"V": 10, "T": 20, "P": 10, "B": 20, "Ysub": 10, "Ylung": 10} and r.get("uniq"), r)
check("5b etichette P1_/P5_ per T, P2_ per gli altri; regex di S3c_D; 7 colonne", r.get("T") == ["P1_", "P5_"] and r.get("lab") == ["P2_"] and r.get("rx") and r.get("ncol"))
check("5c cartelle sotto CG_ROOT; Ylung sotto CG_ROOT/Ylung", r.get("under") and r.get("yl"))
# 6
r = sub(PRE + "C3S = CG.patch_C3(); CG.writes_ok(); print(json.dumps(dict(S3=C3S.S.S3, PAR=C3S.S.PAR, SR=C3S.S.ROOT, C1=C3S.C1.ROOT, R=C3S.ROOT, PD=C3S.PARD, B=os.environ['S3_BPAR'])))", COLON)
R0 = f"{M}/CG_run"
check("6a Ysub: radici V, B, C1, sottotipi e uscita sotto CG_run", r == dict(S3=R0, PAR=f"{R0}/B", SR=R0, C1=f"{R0}/C1", R=R0, PD=f"{R0}/params", B=f"{R0}/B"), r)
r = sub(PRE + "C3S = CG.patch_C3(ylung=True); CG.writes_ok(); print(json.dumps(dict(S3=C3S.S.S3, C1=C3S.C1.ROOT, R=C3S.ROOT, SR=C3S.S.ROOT, PD=C3S.PARD)))", COLON)
check("6b Ylung: profilo del polmone (CF_run/C1), sottotipi comuni, uscita CG_run/Ylung", r == dict(S3=R0, C1=f"{M}/CF_run/C1", R=f"{R0}/Ylung", SR=f"{R0}/Ylung", PD=f"{R0}/params"), r)
check("6c i due profili del polmone esistono", all(os.path.exists(f"{M}/CF_run/C1/params/nuc_profile_{t}.json") for t in ("tumour", "stroma")))
r = sub(PRE + "os.environ['C3_ROOT'] = '/tmp/x'; import C3_sim_sub as C3S; print(json.dumps({'S3': C3S.S.S3}))", COLON)
check("6d mutante: senza patch_C3 S4_sim_arms.S3 resta S3_sonda (il rilevatore lo vede)", r.get("S3") == f"{M}/S3_sonda", r)
# 7
r = sub(PRE + "src2 = open(CG.HERE + '/CG_areas.py').read().split('if a[0] ==')[0]; ns = {'__file__': CG.HERE + '/CG_areas.py'}; exec(src2, ns)\n"
        "s, n = ns['source'](True); bad = False\nns['REPL_COLON'].append(('NON_ESISTE_XYZ', ''))\ntry:\n    ns['source'](True)\nexcept AssertionError: bad = True\n"
        "print(json.dumps({'n': list(n.values()), 'mut': bad}))", COLON)
check("7a sostituzioni delle aree: 5, ognuna una sola volta", r.get("n") == [1, 1, 1, 1, 1], r)
check("7b mutante: sostituzione assente -> errore", r.get("mut") is True)
# 8
r = sub(PRE + """
import pandas as pd; os.makedirs('/tmp/cgtest_res', exist_ok=True)
U = pd.read_csv(CG.REPO + '/results/conferma/area_values_L.csv'); T = U[U.arm == 'T']; o = U[U.arm != 'T']
t1 = T.copy(); t1['unit'] = 'P1_' + t1.unit.str.split('_', n=1).str[1]; t5 = T.copy(); t5['unit'] = 'P5_' + t5.unit.str.split('_', n=1).str[1]
yl = U[U.arm == 'Ysub'].copy(); yl['arm'] = 'Ylung'; pd.concat([o, t1, t5, yl]).to_csv('/tmp/cgtest_res/tab.csv', index=False)
import CG_D; res = CG_D.compute('/tmp/cgtest_res/tab.csv', CG.REPO + '/results/conferma/h_L.csv')
ref = json.load(open(CG.REPO + '/results/conferma/D_conferma.json'))['L']['by']['tumour+stroma']
ts = res['by']['tumour+stroma']; dif = max(abs(ts['D'][a] - ref['D'][a]) for a in ('T', 'B', 'P', 'Ysub', 'B0', 'B1'))
dse = max(abs(ts['D_se'][a] - ref['D_se'][a]) for a in ('T', 'B', 'Ysub'))
print(json.dumps({'dif': dif, 'dse': dse, 'yl': ts['comp_ii']['Ylung-Ysub']['delta_ab'], 'yw': ts['comp_ii']['Ylung-Ysub']['w'], 't15': ts['comp_ii']['T1-T5']['delta_ab'],
  'r3': res['regola3']['profilo_polmone_si_trasferisce'], 'cppat': res['CP_PAT']['pass'], 'tetto': res['tetto_c'], 'ref_tetto': ref['D']['T']}))""", dict(COLON, CG_RES="/tmp/cgtest_res"))
check("8a D di T, B, P, Ysub, B0, B1 = conferma entro 1e-12; se entro 1e-12", r.get("dif", 1) <= 1e-12 and r.get("dse", 1) <= 1e-12, r)
check("8b Ylung = Ysub: differenza 0, w 0, regola 3 vera; T1 = T5: differenza 0, CP-PAT passa", r.get("yl") == 0 and r.get("yw") == 0 and r.get("t15") == 0 and r.get("r3") and r.get("cppat"))
# 9
H = [l.split("\t") for l in open(f"{REPO}/data/holdout/HOLDOUT_LOG.tsv").read().splitlines()[1:]]
check("9a HOLDOUT_LOG: una riga di conferma 5 con contatore 3, P1 e P5, non 6,5 mm", sum(1 for h in H if "conferma 5" in h[1] and h[7] == "3" and "CRC_P1_SR300" in h[5] and "CRC_P5_SR300" in h[5]) == 1)
A = open(f"{REPO}/data/holdout/ALLOWED_READERS.tsv").read()
check("9b ALLOWED_READERS: CG_areas, CG_export, CG_run", all(f"tools/generalita/{f}\t" in A for f in ("CG_areas.py", "CG_export.py", "CG_run.sh")))
# 10
for f in sorted(glob.glob(f"{HERE}/CG_*.py")):
    p = subprocess.run([f"{REPO}/.venv/bin/python", "-m", "py_compile", f], capture_output=True); check(f"10 compila {os.path.basename(f)}", p.returncode == 0)
for f in ("CG_run.sh", "CG_md5.sh"):
    p = subprocess.run(["bash", "-n", f"{HERE}/{f}"], capture_output=True); check(f"10 bash -n {f}", p.returncode == 0)
print(f"TOTAL {sum(RESULTS)}/{len(RESULTS)} PASS"); sys.exit(0 if all(RESULTS) else 1)
