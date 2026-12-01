"""tools/conferma/CF_test.py - test del driver della conferma (PASS/FAIL per asserzione; esce con 0 solo se tutto passa).
Nessuna lettura di espressione della meta' tenuta da parte; nessuna scrittura fuori da /tmp (le sovrascritture si provano in sottoprocessi
che non creano cartelle). Uso: .venv/bin/python -B tools/conferma/CF_test.py
  1  G-FROZEN, prima parte: git diff vuoto contro dfc5fee e nessun file nuovo o modificato fra i file congelati
  2  guardia: hold rifiuta coordinate di sviluppo e accetta quelle tenute da parte; dev il contrario; dev = S3_common.guard originale
  3  in hold ogni percorso risolto delle sovrascritture (dati dei bracci e scritture) sta sotto CF_ROOT o CF_RES, mai in una radice di sviluppo;
     S3_common.guard, S5_common.xmax_dev, S5_xenium.dev_ok_col nel verso hold
  4  mutanti: guardia non invertita; S4_sim_arms.S3 non sovrascritto; S3_BPAR non impostato; S8_A5.units non sovrascritto;
     dev_ok_col non invertita; CF_ROOT sotto S3_sonda: i rilevatori li devono vedere tutti
  5  etichette e liste: H2c_/H1c_ in hold, cartelle con i nomi di oggi, regex di S3c_D/S6_D, formato TSV di S3_chain
  6  geometria (solo maschere e registrazioni, meta' di sviluppo): controllo positivo di CF_areas.devcheck
  7  metro: CF_D.compute sulle tabelle di sviluppo ritrova C5_full (A1, A2, A4 U e C) e S3c (pavimento, tetto) entro 1e-12
  8  A5: CF_a5.summary sulle uscite di sviluppo ritrova results/costruzione/C5/A5.json e results/sonda/S8/A5.json (CP-shuf) entro 1e-12
  9  sintassi: compilazione dei CF_*.py e bash -n di CF_run.sh"""
import os, sys, json, subprocess, glob, math
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
RESULTS = []
def check(name, ok, info=""):
    RESULTS.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + (f"  [{info}]" if info != "" else ""), flush=True)
def sub(code, env_extra, venv=".venv"):
    env = dict(os.environ); env.update(env_extra); env.setdefault("OMP_NUM_THREADS", "1")
    p = subprocess.run([f"{REPO}/{venv}/bin/python", "-B", "-c", code], cwd="/tmp", env=env, capture_output=True, text=True)
    lines = [l for l in p.stdout.splitlines() if l.startswith("{")]
    if p.returncode != 0 or not lines: return {"_error": (p.stderr or p.stdout)[-1500:], "_rc": p.returncode}
    return json.loads(lines[-1])
HOLD = {"CF_MODE": "hold", "CF_ROOT": f"{M}/CF_run", "CF_RES": "results/conferma"}
PRE = f"import sys, json, os; sys.path.insert(0, {HERE!r}); import numpy as np; import CF_common as CF\n"

# 1 ---------------------------------------------------------------------------------------------------
FROZEN = ["tools/sonda", "tools/F3.1_b2c.py", "tools/F3.1_rctd.R", "tools/F3_3_common.py", "tools/F3.1_reference.py", "tools/py_stardist.sh", "tools/riesame_D.py", "tools/S2_5_common.py"]
d = subprocess.run(["git", "-C", REPO, "diff", "--stat", "dfc5fee", "--"] + FROZEN, capture_output=True, text=True)
check("1a git diff dfc5fee dei file congelati vuoto", d.returncode == 0 and d.stdout.strip() == "", d.stdout.strip()[-300:])
s = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--"] + FROZEN, capture_output=True, text=True)
check("1b nessun file nuovo o modificato fra i congelati (git status)", s.returncode == 0 and s.stdout.strip() == "", s.stdout.strip()[-300:])
h = subprocess.run(["git", "-C", REPO, "diff", "--stat", "dfc5fee", "HEAD", "--", "tools"], capture_output=True, text=True)
check("1c nessun commit dopo dfc5fee tocca tools/", h.stdout.strip() == "", h.stdout.strip()[-300:])

# 2 ---------------------------------------------------------------------------------------------------
r = sub(PRE + """
import S3_common as C
def raises(f, *a):
    try: f(*a); return False
    except AssertionError: return True
gh, gd = CF.make_guard("hold"), CF.make_guard("dev"); m = 3372.0
dev_x, hold_x, edge_lo, edge_hi = np.array([900.0, 3300.0]), np.array([3500.0, 5000.0]), np.array([3422.0]), np.array([3322.0])
o = dict(hold_rejects_dev=raises(gh, dev_x, m), hold_accepts_hold=not raises(gh, hold_x, m), hold_rejects_edge=raises(gh, edge_lo, m),
         dev_rejects_hold=raises(gd, hold_x, m), dev_accepts_dev=not raises(gd, dev_x, m), dev_rejects_edge=raises(gd, edge_hi, m),
         dev_equals_orig=bool(gd(dev_x, m) == C.guard(dev_x, m) and raises(C.guard, hold_x, m)), hold_returns_max=bool(gh(hold_x, m) == 5000.0),
         in_half=bool(CF.in_half(hold_x, m, "hold").all() and not CF.in_half(dev_x, m, "hold").any() and CF.in_half(dev_x, m, "dev").all()))
print(json.dumps(o))""", HOLD)
for k in ("hold_rejects_dev", "hold_accepts_hold", "hold_rejects_edge", "dev_rejects_hold", "dev_accepts_dev", "dev_rejects_edge", "dev_equals_orig", "hold_returns_max", "in_half"):
    check(f"2 guardia: {k}", r.get(k) is True, r.get("_error", ""))

# 3, 4 ------------------------------------------------------------------------------------------------
DETECT = """
def bad_paths():
    out = []
    for k, (kind, v) in CF.resolved_paths().items():
        if kind not in ("data", "write"): continue
        if CF.MODE == "hold" and (CF.is_dev(v) or not (CF.under(v, CF.ROOT) or CF.under(v, CF.RES))): out.append((k, v))
    return out
def guard_hold_ok():
    import S3_common as C
    try: C.guard(np.array([1000.0]), 3372.0); return False
    except AssertionError: pass
    try: C.guard(np.array([3500.0]), 3372.0); return True
    except AssertionError: return False
"""
PATCH_V = PRE + DETECT + """
CF.patch_S3_common(); C3S = CF.patch_C3(); S5 = CF.patch_S5(); CT = CF.patch_CT(CF.RES + '/area_values_L.csv'); X = CF.patch_C5A5()
sys.argv = ['S5_xenium.py', 'prep']; import S5_xenium as XS; CF.patch_S5_xenium(XS)
MUT = os.environ.get('CF_MUTANT', '')
import S3_common as C, S4_sim_arms as S
if MUT == 'guard': C.guard = C._cf_orig_guard
if MUT == 'S4S3': S.S3 = M3 = '/mnt/micron/geo_spatialtrans/S3_sonda'; CF.OVR['S4_sim_arms.S3'] = ('data', S.S3)
if MUT == 'BPAR': S.PAR = '/mnt/micron/geo_spatialtrans/S3_sonda/B'; CF.OVR['S4_sim_arms.PAR'] = ('data', S.PAR)
if MUT == 'devok': XS.dev_ok_col = XS._cf_orig_dev_ok_col
lim = S5.xmax_dev(); col_dev, col_hold = np.array([500]), np.array([int((lim + 100) / 2)])
o = dict(bad=bad_paths(), n_paths=len(CF.resolved_paths()), guard_hold=guard_hold_ok(), xmax_dev_is_m_plus_50=bool(abs(lim - (S5.m_x1() + 50.0)) < 1e-9),
         dev_ok_col_hold=bool(XS.dev_ok_col(col_hold, lim).all() and not XS.dev_ok_col(col_dev, lim).any()),
         s4_S3=S.S3, s4_PAR=S.PAR, c1_root=C3S.C1.ROOT, paths={k: v for k, (kind, v) in CF.resolved_paths().items()})
print(json.dumps(o, default=str))"""
r = sub(PATCH_V, HOLD)
check("3a hold, .venv: sovrascritture risolte (S3_common, C3/S4/S6/C1, S5, S9_celltypist, C5_A5) tutte sotto CF_ROOT/CF_RES", "_error" not in r and r["bad"] == [] and r["n_paths"] >= 15,
      r.get("_error", "") or f"{r.get('n_paths')} percorsi, fuori: {r.get('bad')}")
check("3b hold: S3_common.guard nel verso hold", r.get("guard_hold") is True)
check("3c hold: S5_common.xmax_dev = m_X1 + 50", r.get("xmax_dev_is_m_plus_50") is True)
check("3d hold: S5_xenium.dev_ok_col tiene solo x > m_X1 + 50", r.get("dev_ok_col_hold") is True)
check("3e hold: S4_sim_arms.S3, PAR e C1.ROOT nella radice della conferma", r.get("s4_S3") == f"{M}/CF_run" and r.get("s4_PAR") == f"{M}/CF_run/B" and r.get("c1_root") == f"{M}/CF_run/C1",
      f"{r.get('s4_S3')} {r.get('s4_PAR')} {r.get('c1_root')}")
PATCH_E = PRE + DETECT + """
A = CF.patch_S8(); MUT = os.environ.get('CF_MUTANT', '')
if MUT == 'S8units': A.units = A._cf_orig_units
import S8_A5
orig_units_src = S8_A5.units is CF.s8_units
U = (A.units() if callable(A.units) else [])
dirs = [u['d'] for u in U] + [u['xb'] for u in U if 'xb' in u]
o = dict(bad=bad_paths(), units_patched=orig_units_src, n_units=len(U), dirs_bad=[x for x in dirs if CF.is_dev(x) or not CF.under(x, CF.ROOT)])
print(json.dumps(o, default=str))"""
r = sub(PATCH_E, HOLD, ".venv-enact")
check("3f hold, .venv-enact: S8_A5.units sovrascritta, 30 unita' (B' 20, X1' 10) con cartelle sotto CF_ROOT", "_error" not in r and r["units_patched"] and r["n_units"] == 30 and r["dirs_bad"] == [] and r["bad"] == [],
      r.get("_error", "") or f"{r.get('dirs_bad')[:3]}")
for mut, key, desc in (("guard", "guard_hold", "guardia non invertita"), ("S4S3", "bad", "S4_sim_arms.S3 non sovrascritto"), ("BPAR", "bad", "S3_BPAR non impostato"),
                       ("devok", "dev_ok_col_hold", "dev_ok_col non invertita")):
    rm = sub(PATCH_V, dict(HOLD, CF_MUTANT=mut)); det = (rm.get(key) is False) if key != "bad" else (len(rm.get("bad", [])) > 0)
    check(f"4 mutante rilevato: {desc}", "_error" not in rm and det, rm.get("_error", "") or str(rm.get(key))[:200])
rm = sub(PATCH_E, dict(HOLD, CF_MUTANT="S8units"), ".venv-enact")
check("4 mutante rilevato: S8_A5.units non sovrascritta (40 cartelle di sviluppo: 20 B, 10 XVfull, 10 XB)", "_error" not in rm and rm.get("units_patched") is False and len(rm.get("dirs_bad", [])) == 40, rm.get("_error", "") or str(len(rm.get("dirs_bad", []))))
rm = sub(PRE + "CF.check_layout(); print(json.dumps({'layout': True}))", dict(HOLD, CF_ROOT=f"{M}/S3_sonda/cf_test_never_created"))
check("4 mutante rilevato: CF_ROOT sotto S3_sonda rifiutata da check_layout", "_error" in rm and "radice di sviluppo" in rm["_error"], str(rm)[:200])
rm = sub(PRE + """
try: CF.out(os.path.expanduser('~/2025.geo_spatialtrans/results/sonda/S3/B_params.json')); ok = False
except AssertionError: ok = True
try: CF.out('/mnt/micron/geo_spatialtrans/C5_full/x'); ok2 = False
except AssertionError: ok2 = True
print(json.dumps({'refuse_sonda': ok, 'refuse_c5': ok2}))""", HOLD)
check("4 out() rifiuta scritture in results/sonda e in C5_full", rm.get("refuse_sonda") is True and rm.get("refuse_c5") is True, rm.get("_error", ""))

# 5 ---------------------------------------------------------------------------------------------------
r = sub(PRE + """
import re
rows = CF.chain_rows(['V', 'T', 'P', 'B', 'Ysub'])
labs = [x[1] for x in rows]; area = [re.search(r'_(tumour|stroma)_(\\d+)$', x[1].rsplit('_k', 1)[0] if x[0] == 'B' else x[1]) for x in rows]
o = dict(n=len(rows), ncol=set(len(x) for x in rows) == {7}, pfx=all(l[:3] in ('H2c', 'H1c') for l in labs), dirs=all(os.path.basename(x[2])[:3] in ('H2_', 'H1_') for x in rows),
         regex=all(a is not None for a in area), ex=[rows[0], rows[10], rows[30], rows[50]], x1=CF.label('X1', 9), d_ysub=CF.dirname('Ysub', 5))
print(json.dumps(o))""", HOLD)
check("5 liste: 60 righe da 7 colonne, etichette H2c_/H1c_, cartelle H2_/H1_, regex delle aree", r.get("n") == 60 and r.get("ncol") and r.get("pfx") and r.get("dirs") and r.get("regex"),
      r.get("_error", "") or f"{r.get('ex')} {r.get('x1')} {r.get('d_ysub')}")

# 6 ---------------------------------------------------------------------------------------------------
r = sub(f"import sys, json; sys.path.insert(0, {HERE!r}); sys.argv = ['CF_areas.py']; import CF_areas as A; print(json.dumps(A.devcheck()))", {"CF_MODE": "dev", "CF_ROOT": "/tmp/cf_test_root", "CF_RES": "/tmp/cf_test_res"})
check("6 geometria, controllo positivo in sviluppo (737 candidati a (750, 0,9), m = 3372, omologhe H1 e X1 identiche)", r.get("pass") is True, r.get("_error", "") or {k: r.get(k) for k in ("n_candidates_750_09", "H1_corner", "X1_corner", "X1_tissue_in_X", "m_H2")})

# 7 ---------------------------------------------------------------------------------------------------
r = sub(f"""import sys, json; sys.path.insert(0, {HERE!r}); import CF_D as D; R = D.CF.REPO + '/results'
o = D.compute(R + '/sonda/S3b/area_values.csv', R + '/sonda/S3b/h.csv', R + '/sonda/S9/U/area_values_U.csv', R + '/sonda/S9/U/h_U.csv', R + '/sonda/S9/C/area_values_C.csv', R + '/sonda/S9/C/h_C.csv',
              R + '/costruzione/C5/full/area_values.csv', R + '/costruzione/C5/full/area_values_U_Ysub.csv', R + '/costruzione/C5/full/area_values_C_Ysub.csv')
d5 = json.load(open(R + '/costruzione/C5/full/D.json')); s3 = json.load(open(R + '/sonda/S3c/D.json')); ts = d5['by']['tumour+stroma']; t3 = s3['by']['tumour+stroma']; L = o['L']
dev = [abs(L['A1']['valore'] - d5['A1_Ysub']['valore']), abs(L['A1']['se'] - d5['A1_Ysub']['se'])] + [abs(a - b) for a, b in zip(L['A1']['ci_ii'], ts['D_ci']['Ysub'])]
dev += [abs(L['A2']['A2'] - d5['A2_Ysub']['A2']), abs(L['A2']['A2_se'] - d5['A2_Ysub']['A2_se']), abs(L['A2']['T_max'] - d5['A2_Ysub']['T_max'])]
dev += [abs(L['pavimento'] - t3['D']['B']), abs(L['tetto'] - t3['D']['T'])] + [abs(a - b) for a, b in zip(L['pavimento_ci_ii'] + L['tetto_ci_ii'], t3['D_ci_ii']['B'] + t3['D_ci_ii']['T'])]
dev += [abs(L['by']['tumour+stroma']['D_se']['B'] - s3['f'] * t3['D_se_i']['B'])]
for X in ('U', 'C'):
    a = json.load(open(R + f'/costruzione/C5/full/A4_{{X}}.json'))['tumour+stroma']; y = a['Ysub']; q = o['A4'][X]
    dev += [abs(q['e'] - y['e']), abs(q['e_se'] - y['e_se']), abs(q['D_Ysub'] - y['D']), abs(q['D_Ysub_se'] - y['D_se']), abs(q['soglia'] - y['soglia']),
            abs(q['tetto'] - a['tetto']), abs(q['pavimento'] - a['pavimento']), abs(q['e_B'] - a['e']), abs(q['e_B_se'] - a['e_se'])]
    dev += [abs(u - v) for u, v in zip(q['by']['tumour+stroma']['ci_ii']['Ysub'], y['ci'])]
    dev += [0.0 if (q['esito_regola'] == y['esito'] and q['CP_chain_pass'] == a['CP_chain_pass']) else 1.0]
print(json.dumps(dict(max_dev=max(dev), n=len(dev), A1=L['A1'], A4=o['A4']['esito'])))""", {"CF_MODE": "dev", "CF_ROOT": "/tmp/cf_test_root", "CF_RES": "/tmp/cf_test_res"})
check("7 metro: CF_D su tabelle di sviluppo = C5_full (A1, A2, A4 U e C) e S3c (pavimento, tetto, intervallo ii)", r.get("max_dev") is not None and r["max_dev"] <= 1e-12,
      r.get("_error", "") or f"max |diff| {r.get('max_dev')} su {r.get('n')} numeri")

# 8 ---------------------------------------------------------------------------------------------------
r = sub(f"""import sys, json; sys.path.insert(0, {HERE!r}); import CF_a5 as A; M = '/mnt/micron/geo_spatialtrans'; R = A.CF.REPO + '/results'
o = A.summary(M + '/S8_sonda/X1', M + '/C5_costr/A5', M + '/S8_sonda/B', None)
ref = json.load(open(R + '/costruzione/C5/A5.json')); s8 = json.load(open(R + '/sonda/S8/A5.json')); dev = []
for k, v in ref['arms'].items():
    dev += [abs(o['arms'][k][x] - v[x]) for x in ('T5', 'S5c', 'A5', 'T5_se', 'S5c_se', 'A5_se')]; dev += [0.0 if o['arms'][k]['esito'] == v['esito'] else 1.0]
for k, v in ref['diff'].items(): dev += [abs(o['diff'][k][x] - v[x]) for x in ('delta', 'se', 'lo', 'hi')]
dev += [abs(o['CP-shuf'][x] - s8[x]) for x in ('T5', 'S5c', 'A5', 'T5_shuf', 'T5_se', 'S5c_se', 'A5_se', 'T5_shuf_se')]
dev += [0.0 if o['G-ORACLE']['pass'] == ref['gates']['G-ORACLE'] else 1.0]
print(json.dumps(dict(max_dev=max(dev), n=len(dev), A5=o['A5'], oracle=o['G-ORACLE'])))""", {"CF_MODE": "dev", "CF_ROOT": "/tmp/cf_test_root", "CF_RES": "/tmp/cf_test_res"})
check("8 A5: CF_a5.summary su uscite di sviluppo = C5 A5.json (8 bracci x verita', differenze, G-ORACLE) e S8 A5.json (CP-shuf)", r.get("max_dev") is not None and r["max_dev"] <= 1e-12,
      r.get("_error", "") or f"max |diff| {r.get('max_dev')} su {r.get('n')} numeri, A5 {r.get('A5')}")

# 9 ---------------------------------------------------------------------------------------------------
bad = []
for f in sorted(glob.glob(f"{HERE}/CF_*.py")):
    try: compile(open(f).read(), f, "exec")
    except SyntaxError as e: bad.append(f"{os.path.basename(f)}: {e}")
check("9a compilazione dei CF_*.py", bad == [], "; ".join(bad))
b = subprocess.run(["bash", "-n", f"{HERE}/CF_run.sh"], capture_output=True, text=True)
check("9b bash -n CF_run.sh", b.returncode == 0, b.stderr[-300:])
print(f"RESULT {'PASS' if all(RESULTS) else 'FAIL'} {sum(RESULTS)}/{len(RESULTS)}")
sys.exit(0 if all(RESULTS) else 1)
