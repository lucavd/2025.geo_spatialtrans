"""tools/conferma/CF_common.py - conferma (docs/conferma/REGOLA_CF.md): modo, radici, guardia della meta', etichette delle unita',
sovrascritture di attributi dei moduli congelati (nessun file congelato modificato: G-FROZEN, opzione A di CF_chain_map; stesso schema di
tools/sonda/C5_full_ct.py e C3_A5.py), controllo dei percorsi di scrittura.
Variabili: CF_MODE = hold (predefinito; meta' tenuta da parte di H2 e X1: ogni quadratino letto ha x > m + 50 um) | dev (aree e radici di
sviluppo, x < m - 50 um: solo per la prova G-FROZEN); CF_ROOT (predefinito /mnt/micron/geo_spatialtrans/CF_run); CF_RES (predefinito
results/conferma, relativo al repo, o assoluto); CF_UNITS (all o indici 0-9 separati da virgola; i = 0..9 = tumore 1..5, stroma 1..5).
In entrambi i modi ogni scrittura deve stare sotto CF_ROOT o CF_RES (out()); CF_ROOT e CF_RES non possono stare sotto una radice di sviluppo."""
import os, sys, json, hashlib
import numpy as np
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"; SONDA = f"{REPO}/tools/sonda"; HERE = f"{REPO}/tools/conferma"
for _p in (f"{REPO}/tools", SONDA, HERE):
    if _p not in sys.path: sys.path.insert(0, _p)
MODE = os.environ.get("CF_MODE", "hold"); assert MODE in ("hold", "dev"), MODE
ROOT = os.path.abspath(os.environ.get("CF_ROOT", f"{M}/CF_run"))
RES = os.path.abspath(os.path.join(REPO, os.environ.get("CF_RES", "results/conferma")))
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
_u = os.environ.get("CF_UNITS", "all"); IDX = list(range(10)) if _u == "all" else [int(v) for v in _u.split(",")]
ALL = IDX == list(range(10)); MARGIN = 50.0
# sola lettura, comuni a sviluppo e conferma: riferimenti, registrazioni, dati grezzi, modello CellTypist, tabella delle etichette
REF_L = f"{M}/S3_sonda/ref"; REF_U = f"{M}/S9_sonda/U/ref"
OVERLAP = f"{REPO}/results/sonda/S3b/overlap.json"; LOCAL_ECC = f"{REPO}/results/sonda/S3b/local_ecc.json"; ORIENT_X1 = f"{M}/S5_sonda/explore/orient_X1.json"
READ_ONLY_OK = (REF_L, REF_U, OVERLAP, LOCAL_ECC, ORIENT_X1, f"{M}/data_lung", f"{M}/ref_lung", f"{M}/S1_sonda",
                f"{REPO}/results/sonda/S9/C/label_map_level2.csv", os.path.expanduser("~/.celltypist"))
# radici di sviluppo: in hold nessun dato dei bracci viene da qui e nessuna scrittura ci va (CF_test, «percorsi»)
DEV_ROOTS = tuple(f"{M}/{d}" for d in ("S3_sonda", "S3b_sonda", "S4_sonda", "S5_sonda", "S6_sonda", "S8_sonda", "S9_sonda", "C1_costr", "C2_costr",
                                        "C3_costr", "C4_costr", "C5_costr", "C5_full", "C5_full_dev")) + \
            tuple(f"{REPO}/results/{d}" for d in ("sonda", "costruzione", "riesame", "misura.json"))
SEC_OF = {"V": "H2", "T": "H1", "P": "H2", "B": "H2", "Ysub": "H2", "X1": "X1"}
SET_OF = {"V": "H2", "T": "H1", "P": "P", "B": "B", "Ysub": "Ysub"}

def roots(mode=None):
    """radici dei dati dei bracci (lettura) e delle uscite generate dalla conferma."""
    mode = mode or MODE
    gen = dict(C3=ROOT, Ysub=f"{ROOT}/runs/Ysub", U=f"{ROOT}/U", C=f"{ROOT}/C", A5C5=f"{ROOT}/A5c5", S8OUT=f"{ROOT}/S8", MEAS=f"{ROOT}/measures")
    if mode == "hold":
        return dict(V=ROOT, T=ROOT, P=ROOT, B=ROOT, BPAR=f"{ROOT}/B", C1=f"{ROOT}/C1", S5=f"{ROOT}/S5", S8=f"{ROOT}/S8", **gen)
    return dict(V=f"{M}/S3_sonda", T=f"{M}/S3b_sonda", P=f"{M}/S3_sonda", B=f"{M}/S3_sonda", BPAR=f"{M}/S3_sonda/B", C1=f"{M}/C1_costr",
                S5=f"{M}/S5_sonda", S8=f"{M}/S8_sonda", **gen)
RT = roots()

def pfx(sec): return {"H2": "H2c", "H1": "H1c", "X1": "X1c"}[sec] if MODE == "hold" else sec
def dirname(arm, i, s=None):
    """nome della cartella (nomi di oggi, REGOLA_CF: scelta tecnica 2)."""
    t, k = UNITS[i]; base = f"{SEC_OF[arm]}_{t}_{k}"
    return f"{base}_k{s}" if arm == "B" else (f"{base}_k0" if arm == "Ysub" else base)
def label(arm, i, s=None):
    """etichetta dell'unita' in liste e tabelle: H2c_/H1c_/X1c_ in hold, nomi di oggi in dev."""
    t, k = UNITS[i]; base = f"{pfx(SEC_OF[arm])}_{t}_{k}"
    return f"{base}_k{s}" if arm == "B" else base
def seeds(arm): return (0, 1) if arm == "B" else (None,)
def run_dir(arm, i, s=None):
    if arm == "Ysub": return f"{RT['Ysub']}/{dirname(arm, i, s)}"
    return f"{RT[arm]}/runs/{arm}/{dirname(arm, i, s)}"
def x1_dirs(i):
    """X1: (Visium HD di X1 con nuclei StarDist = XVfull, griglia dei nuclei Xenium = XB). hold: XB = xen/<unit>/raw (nessun diradamento,
    scelta 6: tools/sonda/S5_xenium.py:180 copia bins e cells identici); dev: le cartelle di S5."""
    u = dirname("X1", i)
    if MODE == "hold": return f"{RT['S5']}/runs/XVfull/{u}", f"{RT['S5']}/xen/{u}/raw"
    return f"{RT['S5']}/runs/XVfull/{u}", f"{RT['S5']}/runs/XB/{u}"

def chain_rows(arms, copy_root=None, idx=None):
    """righe TSV per tools/sonda/S3_chain.sh (arm unit run_dir tissue side set k), formato di S3_jobs.py, S3b_run.sh, C5_full_prep.py."""
    rows = []
    for arm in arms:
        for i in (IDX if idx is None else idx):
            t = UNITS[i][0]
            for s in seeds(arm):
                d = run_dir(arm, i, s) if copy_root is None else f"{copy_root}/runs/{arm}/{dirname(arm, i, s)}"
                side = "simr" if arm in ("B", "Ysub") else "real"; k = "-" if arm in ("V", "T", "P") else ("0" if arm == "Ysub" else str(s))
                rows.append((arm, label(arm, i, s), d, t, side, SET_OF[arm], k))
    return rows

def make_guard(mode):
    """guardia della meta' (stessa firma di tools/sonda/S3_common.py:20-22). hold: min x > m + 50 (restituisce il x massimo, come oggi);
    dev: max x < m - 50 (identica all'originale)."""
    def guard(x_um_abs, m):
        x = np.asarray(x_um_abs, float)
        if mode == "hold":
            xn = float(np.min(x)); assert xn > m + MARGIN, f"holdout guard (CF hold): x {xn} <= m + 50 = {m + MARGIN}"
            return float(np.max(x))
        xm = float(np.max(x)); assert xm < m - MARGIN, f"holdout guard: x {xm} >= m - 50 = {m - MARGIN}"
        return xm
    guard.cf_mode = mode
    return guard
GUARD = make_guard(MODE)
def in_half(x_um, m, mode=None):
    x = np.asarray(x_um, float); return x > m + MARGIN if (mode or MODE) == "hold" else x < m - MARGIN

def under(p, base):
    p, b = os.path.abspath(p), os.path.abspath(base); return p == b or p.startswith(b.rstrip("/") + "/")
def is_dev(p): return any(under(p, d) for d in DEV_ROOTS)
def check_layout():
    for x in (ROOT, RES):
        assert not is_dev(x), f"CF: {x} sotto una radice di sviluppo"
    return True
def out(p):
    """percorso di scrittura ammesso solo sotto CF_ROOT o CF_RES (entrambi i modi); crea la cartella."""
    p = os.path.abspath(p); assert under(p, ROOT) or under(p, RES), f"CF: scrittura fuori da CF_ROOT/CF_RES: {p}"
    os.makedirs(os.path.dirname(p), exist_ok=True); return p
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def dump(obj, p):
    p = out(p); json.dump(obj, open(p + ".tmp", "w"), indent=1, default=float); os.replace(p + ".tmp", p)

# ---------- sovrascritture (registro OVR: "modulo.attributo" -> (tipo, valore)) ----------
OVR = {}
def _set(mod, attr, val, kind):
    setattr(mod, attr, val); OVR[f"{mod.__name__}.{attr}"] = (kind, val)

def patch_S3_common():
    """S3_common.guard: verso della meta' (usata da S3_export.py:30, S5_xenium.py:131); S3_common.ROOT: radice dei parametri del banale
    letta da S8_A5.truth_B (S8_A5.py:99) e predefinita di S3_sim_B (S3_sim_B.py:12)."""
    import S3_common as C
    if not hasattr(C, "_cf_orig_guard"): C._cf_orig_guard = C.guard; C._cf_orig_root = C.ROOT
    _set(C, "guard", GUARD if MODE == "hold" else C._cf_orig_guard, "guard")
    _set(C, "ROOT", RT["B"], "data")
    return C

def patch_C3():
    """Ysub (tools/sonda/C3_sim_sub.py invariato): radice delle aree V (S4_sim_arms.S3, fisso a S4_sim_arms.py:29, letto in run :140,
    S6_sim_types.source :49/:55, C3_sim_sub.source_cells :37), parametri del banale (S3_BPAR prima dell'import: S4_sim_arms.py:30),
    profilo intorno al nucleo (C1_ROOT: C1_sim_nuc.py:19), radice di uscita (C3_ROOT: C3_sim_sub.py:22)."""
    os.environ["S3_BPAR"] = RT["BPAR"]; os.environ["C1_ROOT"] = RT["C1"]; os.environ["C3_ROOT"] = RT["C3"]
    import C3_sim_sub as C3S
    S, C1 = C3S.S, C3S.C1
    _set(S, "S3", RT["V"], "data"); _set(S, "PAR", RT["BPAR"], "data"); _set(S, "ROOT", RT["C3"], "write")
    _set(C1, "ROOT", RT["C1"], "data"); _set(C3S, "ROOT", RT["C3"], "write"); _set(C3S, "PARD", f"{RT['C3']}/params", "write")
    return C3S

def patch_C5A5():
    """verita' Te (tools/sonda/C5_A5.py invariato): C3, S3, S8, PAR fissi a C5_A5.py:15, letti al momento della chiamata da my() :23-29 ed
    expected_profiles :33/:37; OUT e RES come C5_OUT/C5_RES (:14)."""
    patch_S3_common()
    import C5_A5 as X
    _set(X, "C3", RT["C3"], "data"); _set(X, "PAR", RT["BPAR"], "data"); _set(X, "S3", RT["B"], "data"); _set(X, "S8", RT["S8"], "data")
    _set(X, "OUT", RT["A5C5"], "write"); _set(X, "RES", f"{RES}/A5", "write")
    return X

def s8_units():
    """unita' di S8 (formato di S8_A5.units, :17-23) con le radici del modo."""
    out_ = []
    for i, (t, k) in enumerate(UNITS):
        for s in (0, 1): out_.append(dict(arm="B", unit=dirname("B", i, s), d=run_dir("B", i, s), i=i, s=s, tissue=t))
    for i, (t, k) in enumerate(UNITS):
        d, xb = x1_dirs(i); out_.append(dict(arm="X1", unit=dirname("X1", i), d=d, xb=xb, i=i, s=0, tissue=t))
    return out_

def patch_S8():
    """S8_A5.units fisso (S8_A5.py:17-23, come C3_A5.py:14); C.ROOT per truth_B; OUT e RES nelle radici della conferma."""
    patch_S3_common()
    import S8_A5 as A
    if not hasattr(A, "_cf_orig_units"): A._cf_orig_units = A.units
    _set(A, "units", s8_units, "func:s8_units"); _set(A, "OUT", RT["S8OUT"], "write"); _set(A, "RES", f"{RES}/S8", "write")
    return A

def patch_S5():
    """X1 (tools/sonda/S5_common.py invariato): ROOT, RES, AREAS_X1 fissi (:9, :11, letti al momento della chiamata); verso della meta'
    (xmax_dev :38 -> limite m + 50 in hold, usato da S5_xenium.prep :31 con dev_ok_col)."""
    patch_S3_common()
    import S5_common as S5
    if not hasattr(S5, "_cf_orig_xmax_dev"): S5._cf_orig_xmax_dev = S5.xmax_dev
    _set(S5, "ROOT", RT["S5"], "data"); _set(S5, "RES", f"{RES}/S5", "write")
    _set(S5, "AREAS_X1", f"{RES}/areas_X1c_hom.csv" if MODE == "hold" else S5.AREAS_X1, "data")
    _set(S5, "xmax_dev", (lambda: S5.m_x1() + MARGIN) if MODE == "hold" else S5._cf_orig_xmax_dev, "guard")
    return S5

def patch_S5_xenium(X):
    """S5_xenium.dev_ok_col (:28): hold -> (col + 0,5) x 2 > limite (= m + 50, da S5_common.xmax_dev sovrascritta)."""
    if not hasattr(X, "_cf_orig_dev_ok_col"): X._cf_orig_dev_ok_col = X.dev_ok_col
    f = (lambda col_int, lim: (np.asarray(col_int) + 0.5) * 2.0 > lim) if MODE == "hold" else X._cf_orig_dev_ok_col
    if MODE == "hold": f.cf_mode = "hold"
    _set(X, "dev_ok_col", f, "guard")
    return X

def ct_rundir():
    return {"V": f"{RT['V']}/runs/V", "T": f"{RT['T']}/runs/T", "P": f"{RT['P']}/runs/P", "B": f"{RT['B']}/runs/B", "Ysub": RT["Ysub"]}

def patch_CT(table):
    """catena C (tools/sonda/S9_celltypist.py invariato): RUNDIR, TABLE1 fissi (:20-21), OUT (:15); load_unit con la mappa etichetta ->
    cartella (come C5_full_ct.py:10-13); row_of invariata (legge TABLE1 per arm e run = etichetta, :90-91)."""
    import S9_celltypist as CT
    if not hasattr(CT, "_cf_orig_load"): CT._cf_orig_load = CT.load_unit
    _set(CT, "RUNDIR", ct_rundir(), "data"); _set(CT, "TABLE1", table, "data"); _set(CT, "OUT", RT["C"], "write")
    lab2dir = {(a, label(a, i, s)): dirname(a, i, s) for a in ("V", "T", "P", "B", "Ysub") for i in range(10) for s in seeds(a)}
    def load_unit(arm, run):
        d = f"{CT.RUNDIR[arm]}/{lab2dir[(arm, run)]}"; bins, genes, X = CT.L.load_area(d); assert os.path.exists(f"{d}/exp_labels_expanded.npy")
        exp = np.load(f"{d}/exp_labels_expanded.npy"); import pandas as pd; cells = pd.read_parquet(f"{d}/cells.parquet"); return d, bins, genes, X, exp, cells
    _set(CT, "load_unit", load_unit, "func:load_unit")
    return CT

def resolved_paths():
    """{attributo: percorso} per ogni sovrascrittura che e' un percorso (stringa o dizionario di stringhe)."""
    outp = {}
    for k, (kind, v) in OVR.items():
        if isinstance(v, str): outp[k] = (kind, v)
        elif isinstance(v, dict): outp.update({f"{k}[{kk}]": (kind, vv) for kk, vv in v.items() if isinstance(vv, str)})
    return outp
