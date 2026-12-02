"""tools/generalita/CG_common.py - prova di generalita' sul colon (docs/generalita/REGOLA_CG.md): sezioni, radici, etichette, sovrascritture di
attributi dei moduli congelati (nessun file congelato modificato, come tools/conferma/CF_common.py), controllo dei percorsi di scrittura.
Variabili: CG_MODE = colon (predefinito; P2 = V, P1 e P5 = T, riferimento Flex del colon) | lung (prova G-FROZEN: radici e riferimento del polmone
della conferma, sola rigenerazione di un'unita' gia' calcolata); CG_ROOT (predefinito /mnt/micron/geo_spatialtrans/CG_run); CG_RES (predefinito
results/generalita, relativo al repo, o assoluto).
Nomi (REGOLA_CG «Aree»): etichette P2_/P1_/P5_<tessuto>_<k> nelle liste e nelle tabelle. Cartelle: V, P e B con i nomi P2_ (V letta dal codice
congelato attraverso alias runs/V/H2_<t>_<k> -> P2_<t>_<k>, perche' S3_Bparams, S4_sim_arms, S6_sim_types e C3_sim_sub hanno il prefisso H2_
fisso); Ysub e Ylung con il nome fisso di C3_sim_sub (H2_<t>_<k>_k0). Ylung = Ysub con il profilo intorno al nucleo del polmone, radice propria
<CG_ROOT>/Ylung, stessi sottotipi (<CG_ROOT>/params) e stessi semi."""
import os, sys, json, glob, hashlib
import numpy as np
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"; SONDA = f"{REPO}/tools/sonda"; HERE = f"{REPO}/tools/generalita"
for _p in (f"{REPO}/tools", SONDA, HERE):
    if _p not in sys.path: sys.path.insert(0, _p)
MODE = os.environ.get("CG_MODE", "colon"); assert MODE in ("colon", "lung"), MODE
ROOT = os.path.abspath(os.environ.get("CG_ROOT", f"{M}/CG_run"))
RES = os.path.abspath(os.path.join(REPO, os.environ.get("CG_RES", "results/generalita")))
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
# sezioni del colon (Space Ranger 3.0.0, 18 085 geni nello stesso ordine del polmone; INVENTARIO_CG)
COLON_DIR = {"P2": f"{M}/data_bridge/CRC_P2_SR300", "P1": f"{M}/data_holdout/CRC_P1_SR300", "P5": f"{M}/data_holdout/CRC_P5_SR300"}
P2_BTF = f"{M}/data_real/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_tissue_image.btf"   # stesso md5 pubblicato per 3.0.0 e 4.0.1
HOLDOUT = ("P1", "P5")
REF_COLON = f"{M}/CG_run/ref"; REF_LUNG = f"{M}/S3_sonda/ref"; CF = f"{M}/CF_run"
LUNG_NUC = f"{CF}/C1"                                                     # nuc_profile_<t>.json della conferma (braccio Ylung)
FROZEN = ["tools/sonda", "tools/F3.1_b2c.py", "tools/F3.1_rctd.R", "tools/F3_3_common.py", "tools/F3.1_reference.py", "tools/py_stardist.sh",
          "tools/riesame_D.py", "tools/S2_5_common.py"]                   # stessi percorsi di tools/conferma/CF_test.py
RULE_COMMIT = "8f0a709"                                                   # commit di REGOLA_CG (codice congelato da qui)
DEV_ROOTS = tuple(f"{M}/{d}" for d in ("S3_sonda", "S3b_sonda", "S4_sonda", "S5_sonda", "S6_sonda", "S8_sonda", "S9_sonda", "C1_costr", "C2_costr",
                                        "C3_costr", "C4_costr", "C5_costr", "C5_full", "C5_full_dev", "CF_run", "CF_frozen_dev")) + \
            tuple(f"{REPO}/results/{d}" for d in ("sonda", "costruzione", "riesame", "conferma", "misura.json"))

def roots(mode=None):
    """radici di lettura dei bracci e di scrittura. colon: tutto sotto CG_ROOT; lung: dati della conferma (sola lettura), scritture sotto CG_ROOT."""
    mode = mode or MODE
    if mode == "colon":
        return dict(V=ROOT, BPAR=f"{ROOT}/B", C1=f"{ROOT}/C1", PARD=f"{ROOT}/params", C3=ROOT, YL=f"{ROOT}/Ylung", REF=REF_COLON)
    return dict(V=CF, BPAR=f"{CF}/B", C1=f"{CF}/C1", PARD=f"{CF}/params", C3=ROOT, YL=f"{ROOT}/Ylung", REF=REF_LUNG)
RT = roots()

def label(arm, i, s=None, sec=None):
    t, k = UNITS[i]; sec = sec or ("P2" if MODE == "colon" else "H2c")
    return f"{sec}_{t}_{k}_k{s}" if arm == "B" else f"{sec}_{t}_{k}"
def run_dir(arm, i, s=None, sec=None):
    t, k = UNITS[i]
    if arm in ("V", "P"): return f"{RT['V']}/runs/{arm}/P2_{t}_{k}"
    if arm == "T": return f"{ROOT}/runs/T/{sec}_{t}_{k}"
    if arm == "B": return f"{ROOT}/runs/B/P2_{t}_{k}_k{s}"
    if arm == "Ysub": return f"{RT['C3']}/runs/Ysub/H2_{t}_{k}_k0"
    if arm == "Ylung": return f"{RT['YL']}/runs/Ysub/H2_{t}_{k}_k0"
    raise ValueError(arm)
def jobs(arm):
    """righe TSV per tools/sonda/S3_chain.sh: arm unit run_dir tissue side(real|simr) set k (formato di CF_common.chain_rows)."""
    rows = []
    for i, (t, k) in enumerate(UNITS):
        if arm == "T":
            for sec in HOLDOUT: rows.append(("T", label("T", i, sec=sec), run_dir("T", i, sec=sec), t, "real", sec, "-"))
        elif arm == "B":
            for s in (0, 1): rows.append(("B", label("B", i, s), run_dir("B", i, s), t, "simr", "B", str(s)))
        else:
            rows.append((arm, label(arm, i), run_dir(arm, i), t, "real" if arm in ("V", "P") else "simr", arm, "-" if arm in ("V", "P") else "0"))
    return rows

def under(p, base):
    p, b = os.path.abspath(p), os.path.abspath(base); return p == b or p.startswith(b.rstrip("/") + "/")
def is_dev(p): return any(under(p, d) for d in DEV_ROOTS)
def check_layout():
    for x in (ROOT, RES): assert not is_dev(x), f"CG: {x} sotto una radice di sviluppo o della conferma"
    return True
def out(p):
    p = os.path.abspath(p); assert under(p, ROOT) or under(p, RES), f"CG: scrittura fuori da CG_ROOT/CG_RES: {p}"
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

def no_guard(x_um_abs, m):
    """nessuna meta' tenuta da parte sul colon (REGOLA_CG «Aree»): stessa firma di S3_common.guard, restituisce il x massimo senza asserzione."""
    return float(np.max(np.asarray(x_um_abs, float)))
no_guard.cg = "none"

def patch_S3_common():
    """S3_common (tools/sonda/S3_common.py invariato): SEC con le sezioni del colon; bdir (cartelle binned_outputs_x/binned_outputs del colon,
    invariata per H1/H2); image (P2: H&E di data_real, stesso md5); guard senza asserzione in colon; ROOT = radice del banale (S3_sim_B :12)."""
    import S3_common as C
    if not hasattr(C, "_cg_orig"): C._cg_orig = dict(bdir=C.bdir, image=C.image, guard=C.guard, ROOT=C.ROOT)
    o = C._cg_orig
    if MODE == "colon":
        for s, d in COLON_DIR.items(): C.SEC[s] = d
        OVR["S3_common.SEC"] = ("data", dict(C.SEC))
        def bdir(sec, size): return f"{COLON_DIR[sec]}/binned_outputs_x/binned_outputs/square_{size}um" if sec in COLON_DIR else o["bdir"](sec, size)
        def image(sec):
            if sec == "P2": return P2_BTF
            if sec in COLON_DIR:
                g = glob.glob(f"{COLON_DIR[sec]}/*_tissue_image.btf"); assert len(g) == 1, g; return g[0]
            return o["image"](sec)
        _set(C, "bdir", bdir, "func:bdir"); _set(C, "image", image, "func:image"); _set(C, "guard", no_guard, "guard")
    else:
        _set(C, "bdir", o["bdir"], "func:bdir"); _set(C, "image", o["image"], "func:image"); _set(C, "guard", no_guard, "guard")
    _set(C, "ROOT", RT["V"], "data")
    return C

def patch_C3(ylung=False):
    """Ysub e Ylung (tools/sonda/C3_sim_sub.py invariato), come CF_common.patch_C3: radice delle aree V (S4_sim_arms.S3), parametri del banale
    (S3_BPAR prima dell'import), profilo intorno al nucleo (C1_ROOT; Ylung: quello del polmone della conferma), sottotipi (PARD, comuni ai due
    bracci), radice di uscita (C3_ROOT; Ylung: <CG_ROOT>/Ylung)."""
    c1 = LUNG_NUC if ylung else RT["C1"]; c3 = RT["YL"] if ylung else RT["C3"]
    os.environ["S3_BPAR"] = RT["BPAR"]; os.environ["C1_ROOT"] = c1; os.environ["C3_ROOT"] = c3
    import C3_sim_sub as C3S
    S, C1 = C3S.S, C3S.C1
    _set(S, "S3", RT["V"], "data"); _set(S, "PAR", RT["BPAR"], "data"); _set(S, "ROOT", c3, "write")
    _set(C1, "ROOT", c1, "data"); _set(C3S, "ROOT", c3, "write"); _set(C3S, "PARD", RT["PARD"], "data" if (ylung or MODE == "lung") else "write")
    return C3S

def resolved_paths():
    outp = {}
    for k, (kind, v) in OVR.items():
        if isinstance(v, str): outp[k] = (kind, v)
        elif isinstance(v, dict): outp.update({f"{k}[{kk}]": (kind, vv) for kk, vv in v.items() if isinstance(vv, str)})
    return outp
def writes_ok():
    """ogni sovrascrittura di tipo write sta sotto CG_ROOT o CG_RES."""
    bad = {k: v for k, (kind, v) in resolved_paths().items() if kind == "write" and not (under(v, ROOT) or under(v, RES))}
    assert not bad, f"CG: scritture fuori radice {bad}"; return True
