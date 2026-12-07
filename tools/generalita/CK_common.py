"""tools/generalita/CK_common.py - prova sigillata di generalita' su rene umano e fegato di ratto (docs/costruzione/REGOLA_C11.md): sezioni,
chiavi, radici, etichette, cartelle, liste per la catena congelata, sovrascritture in memoria dei moduli congelati (registro OVR e sostituzioni
testuali contate per exec, come tools/generalita/CG_common.py e CG_areas.py; nessun file congelato modificato), controllo dei percorsi di scrittura,
sfasamento arrotondato al quadratino (formula di tools/costruzione/C8_common.py).
Variabili: CK_TISSUE = kidney | liver | lung (lung: prova G-FROZEN, radici della conferma e di C8 in sola lettura, scritture sotto CK_ROOT);
CK_ROOT (predefinito $M/CK_run/<tissue>; lung $M/CK_run/frozen_check, sempre sotto $M/CK_run); CK_RES (predefinito
results/generalita/CK/<tissue>; lung results/generalita/CK; sempre sotto results/generalita/CK). I file dei cancelli (G-*.json, G-*.csv) vanno
in results/generalita/CK (gate_path).
Chiavi (REGOLA_C11 «Note per il driver»): V, T e S stanno nella stessa sezione, quindi tre chiavi sulla stessa cartella (rene KV, KT, KS; fegato
LV, LT, LS) in S3_common.SEC, bdir, image. Compartimento unico con l'alias interno `tumour` (nessun significato biologico; nelle tabelle
kidney e liver). Unita' i = 0..4 = tumour 1..5: semi e sorgenti dei tipi (k -> k mod 5 + 1) come le aree del tumore della conferma.
Nomi: V, P, Ysub, Yreg con etichetta <KV>_tumour_<k>; T <KT>_tumour_<k>; B <KV>_tumour_<k>_k<s>. Cartelle: V, P, B <KV>_..; T <KT>_..; S <KS>_..
(solo sfasamento, nessuna catena); lettori congelati con prefisso H2_ fisso (S3_Bparams, S4_sim_arms, S6_sim_types, C3_sim_sub) attraverso
gli alias runs/V/H2_tumour_<k> -> <KV>_tumour_<k>; Ysub e Yreg con il nome fisso di C3_sim_sub (H2_tumour_<k>_k0). In lung: cartelle H2_..,
etichette H2c_.. della conferma e di C8.
Geni: la catena congelata non assume il pannello del polmone (incrocio per ID in F3.1_b2c, F3.1_rctd.R, F3_3_common; uguaglianza dei geni solo
fra aree della stessa sezione in S3_Bparams, S4_sim_arms, S3_sim_B, C3_sim_sub); il solo controllo con 18 085 feature e' in CG_test.py, non usato."""
import os, sys, json, glob, hashlib, math, fnmatch, subprocess
import numpy as np
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
SONDA = f"{REPO}/tools/sonda"; HERE = f"{REPO}/tools/generalita"; COSTR = f"{REPO}/tools/costruzione"
for _p in (f"{REPO}/tools", SONDA, HERE):
    if _p not in sys.path: sys.path.insert(0, _p)
TISSUE = os.environ.get("CK_TISSUE", "kidney"); assert TISSUE in ("kidney", "liver", "lung"), TISSUE
LUNG = TISSUE == "lung"
CKRUN = f"{M}/CK_run"; TOP = f"{REPO}/results/generalita/CK"
ROOT = os.path.abspath(os.environ.get("CK_ROOT", f"{CKRUN}/frozen_check" if LUNG else f"{CKRUN}/{TISSUE}"))
RES = os.path.abspath(os.path.join(REPO, os.environ.get("CK_RES", "results/generalita/CK" if LUNG else f"results/generalita/CK/{TISSUE}")))
SECDIR = {"kidney": f"{M}/data_holdout/HumanKidney_FFPE_SR401", "liver": f"{M}/data_holdout/RatLiver_6p5mm_SR410"}
SECLABEL = {"kidney": "HumanKidney_FFPE_SR401", "liver": "RatLiver_6p5mm_SR410"}
KEYS = {"kidney": {"V": "KV", "T": "KT", "S": "KS"}, "liver": {"V": "LV", "T": "LT", "S": "LS"}}
KEY_ARM = {k: a for t in KEYS for a, k in KEYS[t].items()}
KEY_TISSUE = {k: t for t in KEYS for k in KEYS[t].values()}
COMP = "tumour"; UNITS = [(COMP, k) for k in range(1, 6)]
CF = f"{M}/CF_run"; C8RUN = f"{M}/C8_run"; REF_LUNG = f"{M}/S3_sonda/ref"
RULE_COMMIT = "337ea99"                                                   # commit di REGOLA_C11 (codice congelato da qui)
# percorsi congelati: CG_common.FROZEN (stessi di CF_test.py) + codice di C7/C8 riusato + driver del colon (pathspec glob, espansi in frozen_files)
FROZEN_SPECS = ["tools/sonda", "tools/F3.1_b2c.py", "tools/F3.1_rctd.R", "tools/F3_3_common.py", "tools/F3.1_reference.py", "tools/py_stardist.sh",
                "tools/riesame_D.py", "tools/S2_5_common.py", "tools/costruzione/C8_*.py", "tools/costruzione/C8_run.sh", "tools/costruzione/C7_common.py",
                "tools/costruzione/C7_D.py", "tools/generalita/CG_*"]
DEV_ROOTS = tuple(f"{M}/{d}" for d in ("S3_sonda", "S3b_sonda", "S4_sonda", "S5_sonda", "S6_sonda", "S8_sonda", "S9_sonda", "C1_costr", "C2_costr",
                                        "C3_costr", "C4_costr", "C5_costr", "C5_full", "C5_full_dev", "CF_run", "CF_frozen_dev", "CG_run", "CG_frozen_check",
                                        "C7_run", "C8_run", "data_real", "data_lung", "data_bridge", "data_holdout")) + \
            tuple(f"{REPO}/results/{d}" for d in ("sonda", "costruzione", "riesame", "conferma", "misura.json"))
W_MAX = 20

# ---------- percorsi ----------
def under(p, base):
    p, b = os.path.abspath(p), os.path.abspath(base); return p == b or p.startswith(b.rstrip("/") + "/")
def is_dev(p): return any(under(p, d) for d in DEV_ROOTS)
def check_layout():
    assert under(ROOT, CKRUN) and not is_dev(ROOT), f"CK: CK_ROOT fuori da {CKRUN}: {ROOT}"
    assert under(RES, TOP) and not is_dev(RES), f"CK: CK_RES fuori da {TOP}: {RES}"
    if not LUNG: assert not under(ROOT, f"{CKRUN}/frozen_check"), ROOT
    return True
def gate_path(name):
    assert name.startswith("G-") and "/" not in name, name; return f"{TOP}/{name}"
def out(p):
    """percorso di scrittura ammesso: sotto CK_ROOT o CK_RES, oppure un file di cancello in results/generalita/CK; crea la cartella."""
    p = os.path.abspath(p)
    ok = under(p, ROOT) or under(p, RES) or (os.path.dirname(p) == TOP and os.path.basename(p).startswith("G-"))
    assert ok and not is_dev(p), f"CK: scrittura fuori da CK_ROOT/CK_RES: {p}"
    os.makedirs(os.path.dirname(p), exist_ok=True); return p
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def dump(obj, p):
    p = out(p); json.dump(obj, open(p + ".tmp", "w"), indent=1, default=float); os.replace(p + ".tmp", p)

def secdir(key): return SECDIR[KEY_TISSUE[key]]
def bdir_of(key, size): return f"{secdir(key)}/binned_outputs_x/binned_outputs/square_{size}um"
def image_of(key):
    g = sorted(glob.glob(f"{secdir(key)}/*_tissue_image.btf")); assert len(g) == 1, g; return g[0]
def keys(): assert not LUNG; return KEYS[TISSUE]
def areas_file(key): return f"{RES}/areas/areas_{key}.csv"

def roots():
    """radici di lettura dei bracci e di scrittura. kidney/liver: tutto sotto CK_ROOT; lung: dati della conferma (sola lettura), scritture sotto CK_ROOT."""
    if LUNG: return dict(V=CF, BPAR=f"{CF}/B", C1=f"{CF}/C1", PARD=f"{CF}/params", C3=ROOT, REF=REF_LUNG)
    return dict(V=ROOT, BPAR=f"{ROOT}/B", C1=f"{ROOT}/C1", PARD=f"{ROOT}/params", C3=ROOT, REF=f"{ROOT}/ref")
RT = roots()
DPFX = "H2" if LUNG else KEYS[TISSUE]["V"]                                # prefisso delle cartelle V, P, B
LPFX = "H2c" if LUNG else KEYS[TISSUE]["V"]                               # prefisso delle etichette V, P, B, Ysub, Yreg

# ---------- etichette, cartelle, liste ----------
ARMS_CHAIN = ("V", "T", "P", "B", "Ysub", "Yreg")
def label(arm, i, s=None):
    t, k = UNITS[i]
    if arm == "T": return f"{KEYS[TISSUE]['T']}_{t}_{k}"
    if arm == "S": return f"{KEYS[TISSUE]['S']}_{t}_{k}"
    if arm == "B": return f"{LPFX}_{t}_{k}_k{s}"
    assert arm in ("V", "P", "Ysub", "Yreg"), arm; return f"{LPFX}_{t}_{k}"
def run_dir(arm, i, s=None):
    t, k = UNITS[i]
    if arm in ("V", "P"): return f"{RT['V']}/runs/{arm}/{DPFX}_{t}_{k}"
    if arm == "T": return f"{ROOT}/runs/T/{KEYS[TISSUE]['T']}_{t}_{k}"
    if arm == "S": return f"{ROOT}/runs/S/{KEYS[TISSUE]['S']}_{t}_{k}"
    if arm == "B": return f"{ROOT}/runs/B/{DPFX}_{t}_{k}_k{s}"
    if arm == "Ysub": return f"{RT['C3']}/runs/Ysub/H2_{t}_{k}_k0"
    if arm == "Yreg": return f"{ROOT}/runs/Yreg/H2_{t}_{k}_k0"
    raise ValueError(arm)
def alias_dir(i): t, k = UNITS[i]; return f"{ROOT}/runs/V/H2_{t}_{k}"
def jobs(arm, idx=None):
    """righe TSV per tools/sonda/S3_chain.sh: arm unit run_dir tissue side(real|simr) set k (formato di CG_common.jobs e C8_common.jobs)."""
    rows = []
    for i in (range(len(UNITS)) if idx is None else idx):
        t, _ = UNITS[i]
        if arm == "T": rows.append(("T", label("T", i), run_dir("T", i), t, "real", KEYS[TISSUE]["T"], "-"))
        elif arm == "B":
            for s in (0, 1): rows.append(("B", label("B", i, s), run_dir("B", i, s), t, "simr", "B", str(s)))
        elif arm in ("V", "P"): rows.append((arm, label(arm, i), run_dir(arm, i), t, "real", arm, "-"))
        elif arm in ("Ysub", "Yreg"): rows.append((arm, label(arm, i), run_dir(arm, i), t, "simr", arm, "0"))
        else: raise ValueError(arm)
    return rows

# ---------- sfasamento (REGOLA_C11 «Bracci», Yreg; formula di C8_common.shift_bins con s della sezione) ----------
SHIFT_SIGN, SHIFT_FRAC = -1, 1.0
def rnd(x): return int(math.floor(x + 0.5))                               # = C8_common.rnd
def shift_bins(s_row, s_col, sign=SHIFT_SIGN, frac=SHIFT_FRAC):
    """(dr, dc) = segno x floor(frazione x s / 2 + 0,5) per asse; s in um (mediana dello stimatore sulle aree S), 1 quadratino = 2 um."""
    if sign == 0: return (0, 0)
    return (sign * rnd(frac * s_row / 2.0), sign * rnd(frac * s_col / 2.0))
def import_C8():
    """tools/costruzione/C8_common.py invariato con C7_ROOT = CK_ROOT, C7_RES = CK_ROOT/c7_res (le scritture di apply restano sotto CK_ROOT)."""
    os.environ["C7_ROOT"] = ROOT; os.environ["C7_RES"] = f"{ROOT}/c7_res"
    if COSTR not in sys.path: sys.path.insert(0, COSTR)
    import C8_common as C8
    assert C8.C7.ROOT == ROOT and under(C8.C7.RES, ROOT), (C8.C7.ROOT, C8.C7.RES); OVR["C7_common.ROOT"] = ("write", ROOT); return C8

# ---------- sovrascritture (registro OVR: "modulo.attributo" -> (tipo, valore)) e sostituzioni contate (SUBST) ----------
OVR = {}; SUBST = {}
def _set(mod, attr, val, kind):
    setattr(mod, attr, val); OVR[f"{mod.__name__}.{attr}"] = (kind, val)

def no_guard(x_um_abs, m):
    """nessuna meta' tenuta da parte nelle sezioni nuove (le aree sono estratte su tutta la sezione): firma di S3_common.guard, x massimo."""
    return float(np.max(np.asarray(x_um_abs, float)))
no_guard.ck = "none"

def patch_S3_common():
    """S3_common (tools/sonda/S3_common.py invariato): SEC con le tre chiavi della sezione; bdir (binned_outputs_x/binned_outputs); image
    (unico *_tissue_image.btf della cartella); guard senza asserzione; ROOT = radice di V. lung: funzioni originali (guardia originale)."""
    import S3_common as C
    if not hasattr(C, "_ck_orig"): C._ck_orig = dict(bdir=C.bdir, image=C.image, guard=C.guard, ROOT=C.ROOT, SEC=dict(C.SEC))
    o = C._ck_orig
    if not LUNG:
        for a, key in KEYS[TISSUE].items(): C.SEC[key] = SECDIR[TISSUE]
        OVR["S3_common.SEC"] = ("data", dict(C.SEC))
        def bdir(sec, size): return bdir_of(sec, size) if sec in KEY_TISSUE else o["bdir"](sec, size)
        def image(sec): return image_of(sec) if sec in KEY_TISSUE else o["image"](sec)
        _set(C, "bdir", bdir, "func:bdir"); _set(C, "image", image, "func:image"); _set(C, "guard", no_guard, "guard")
    else:
        _set(C, "bdir", o["bdir"], "func:bdir"); _set(C, "image", o["image"], "func:image"); _set(C, "guard", o["guard"], "guard")
    _set(C, "ROOT", RT["V"], "data")
    return C

def patch_C3():
    """Ysub (tools/sonda/C3_sim_sub.py invariato), come CG_common.patch_C3: radice delle aree V (S4_sim_arms.S3, con gli alias H2_), parametri
    del banale (S3_BPAR prima dell'import), profilo intorno al nucleo (C1_ROOT), sottotipi (PARD), radice di uscita (C3_ROOT)."""
    os.environ["S3_BPAR"] = RT["BPAR"]; os.environ["C1_ROOT"] = RT["C1"]; os.environ["C3_ROOT"] = RT["C3"]
    import C3_sim_sub as C3S
    S, C1 = C3S.S, C3S.C1
    _set(S, "S3", RT["V"], "data"); _set(S, "PAR", RT["BPAR"], "data"); _set(S, "ROOT", RT["C3"], "write")
    _set(C1, "ROOT", RT["C1"], "data"); _set(C3S, "ROOT", RT["C3"], "write"); _set(C3S, "PARD", RT["PARD"], "data" if LUNG else "write")
    return C3S

# sostituzioni testuali (ognuna deve comparire una sola volta nel file congelato)
P_EXPORT, P_BPARAMS, P_H = f"{SONDA}/S3_export.py", f"{SONDA}/S3_Bparams.py", f"{SONDA}/S3b_h.py"
REPL = {
    P_EXPORT: [('ARM = {"H2": "V", "H1": "T"}',
                'ARM = {"H2": "V", "H1": "T", "KV": "V", "KT": "T", "KS": "S", "LV": "V", "LT": "T", "LS": "S"}')],
    P_BPARAMS: [('for tissue in ("tumour", "stroma"):', 'for tissue in ("tumour",):'),
                ('os.makedirs(f"{C.REPO}/results/sonda/S3", exist_ok=True); json.dump(allp, open(f"{C.REPO}/results/sonda/S3/B_params.json", "w"), indent=1)',
                 'json.dump(allp, open(f"{ROOT}/B/B_params_all.json", "w"), indent=1)')],
    P_H: [('MAP = {"tumour": ("A2", 1), "stroma": ("A3", 2)}', 'MAP = {"tumour": ("A2", 1)}')],
}
def subst_source(path):
    src = open(path).read(); n = {}
    for old, new in REPL[path]:
        c = src.count(old); assert c == 1, (path, old, c); src = src.replace(old, new); n[old] = c
    SUBST[os.path.relpath(path, REPO)] = n; return src
def exec_frozen(path, argv):
    """esegue il file congelato come __main__ dopo le sostituzioni contate (come CG_areas.py e CG_export.py s3)."""
    src = subst_source(path); sys.argv = [path] + list(argv)
    exec(compile(src, path, "exec"), {"__name__": "__main__", "__file__": path})

def resolved_paths():
    outp = {}
    for k, (kind, v) in OVR.items():
        if isinstance(v, str): outp[k] = (kind, v)
        elif isinstance(v, dict): outp.update({f"{k}[{kk}]": (kind, vv) for kk, vv in v.items() if isinstance(vv, str)})
    return outp
def writes_ok():
    """ogni sovrascrittura di tipo write sta sotto CK_ROOT o CK_RES."""
    bad = {k: v for k, (kind, v) in resolved_paths().items() if kind == "write" and not (under(v, ROOT) or under(v, RES))}
    assert not bad, f"CK: scritture fuori radice {bad}"; return True

# ---------- codice congelato e cancelli ----------
def frozen_files(commit=RULE_COMMIT):
    """file congelati: unione dei file tracciati al commit della regola e di quelli presenti ora che corrispondono a FROZEN_SPECS."""
    t = subprocess.run(["git", "-C", REPO, "ls-tree", "-r", "--name-only", commit], capture_output=True, text=True, check=True).stdout.split()
    now = subprocess.run(["git", "-C", REPO, "ls-files", "--others", "--cached", "--exclude-standard"], capture_output=True, text=True, check=True).stdout.split()
    def match(f): return any(f == s or f.startswith(s.rstrip("/") + "/") or fnmatch.fnmatch(f, s) for s in FROZEN_SPECS)
    return sorted({f for f in t + now if match(f) and "__pycache__" not in f})
def gate_ok(path, tissue=None):
    """esito di un cancello scritto da un altro script: {"pass": bool}, {"pass": {tessuto: bool}} o {"G-XXX": {...}} (un livello)."""
    if not os.path.exists(path): return False
    d = json.load(open(path))
    if "pass" not in d and len(d) >= 1:
        w = [v for k, v in d.items() if k.startswith("G-") and isinstance(v, dict)]
        if len(w) == 1: d = w[0]
    p = d.get("pass")
    if isinstance(p, dict): return bool(p.get(tissue, False)) if tissue else all(bool(v) for v in p.values())
    return p is True
