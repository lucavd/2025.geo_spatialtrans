"""tools/costruzione/C7_recipe_common.py - costruzione 7, binario Ricetta (docs/costruzione/REGOLA_C6.md, «Ricetta dei parametri»): la ricetta
automatica dei bordi di R5 e S2.0 su due sezioni nuove, polmone H2 e colon P2 Space Ranger 3.0.0, con il codice invariato e i soli percorsi nuovi.
Scelte fissate prima dei conteggi: results/costruzione/C7/recipe/PREREG_recipe.md.
Percorsi: i moduli di R5 leggono <D>/<ds>/binned_outputs_x/binned_outputs/... e <D>/<ds>/<ds>_tissue_image.*; qui D = <ROOT>/links e ds = H2 | P2,
cartelle di collegamenti simbolici verso i dati veri (sola lettura). Il .btf di P2 e' quello di data_real (stesso md5 pubblicato per 3.0.0 e 4.0.1,
come tools/generalita/CG_common.P2_BTF). Variabili: C7R_ROOT (predefinito /mnt/micron/geo_spatialtrans/C7_run/recipe), C7R_RES (predefinito
results/costruzione/C7/recipe)."""
import os, sys, json, hashlib
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
if f"{REPO}/tools" not in sys.path: sys.path.insert(0, f"{REPO}/tools")
ROOT = os.path.abspath(os.environ.get("C7R_ROOT", f"{M}/C7_run/recipe"))
RES = os.path.abspath(os.path.join(REPO, os.environ.get("C7R_RES", "results/costruzione/C7/recipe")))
KEYS = ("H2", "P2")
NAME = {"H2": "H2", "P2": "P2_SR300"}
SRC = {"H2": {"binned": f"{M}/data_lung/H2/visium/binned",
              "btf": f"{M}/data_lung/H2/visium/Visium_HD_Human_Lung_Cancer_HD_Only_Experiment2_tissue_image.btf"},
       "P2": {"binned": f"{M}/data_bridge/CRC_P2_SR300/binned_outputs_x",
              "btf": f"{M}/data_real/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_tissue_image.btf"}}
LINKS = f"{ROOT}/links"
AREAS = {"H2": f"{REPO}/results/conferma/areas_H2c.csv", "P2": f"{REPO}/results/generalita/areas/areas_P2.csv"}
DEV_AREAS_H2 = f"{REPO}/results/sonda/S3/areas_H2.csv"            # solo informazione (aree di sviluppo di S3)
S20_SECTIONS = f"{REPO}/results/S2.0/wfix/S2.0_edges_sections.csv"
S20_TILES = f"{REPO}/results/S2.0/wfix/S2.0_edges_tiles.csv"
R5_A23_BG = f"{M}/R5/run3/tiles/A23_background.json"
TB, MB = 150, 75
FROZEN = tuple(f"{M}/{d}" for d in ("data_real", "data_lung", "data_bridge", "CF_run", "CG_run", "R5", "S2.0")) + (f"{REPO}/results/S2.0", f"{REPO}/results/R5",
         f"{REPO}/results/conferma", f"{REPO}/results/generalita", f"{REPO}/results/sonda")

def under(p, base):
    p, b = os.path.abspath(p), os.path.abspath(base); return p == b or p.startswith(b.rstrip("/") + "/")
def out(p):
    p = os.path.abspath(p)
    assert (under(p, ROOT) or under(p, RES)) and not any(under(p, f) for f in FROZEN), f"C7R: scrittura fuori da ROOT/RES: {p}"
    os.makedirs(os.path.dirname(p), exist_ok=True); return p
def dump(obj, p):
    p = out(p); json.dump(obj, open(p + ".tmp", "w"), indent=1, default=float); os.replace(p + ".tmp", p)
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()

def data_files():
    """file letti (dati e tabelle congelate): md5 prima e dopo."""
    fs = []
    for k in KEYS:
        b = f"{SRC[k]['binned']}/binned_outputs"
        fs += [f"{b}/square_002um/raw_feature_bc_matrix.h5", f"{b}/square_002um/filtered_feature_bc_matrix.h5",
               f"{b}/square_002um/spatial/tissue_positions.parquet", f"{b}/square_002um/spatial/scalefactors_json.json",
               f"{b}/square_008um/raw_feature_bc_matrix.h5", f"{b}/square_008um/spatial/tissue_positions.parquet", SRC[k]["btf"], AREAS[k]]
    return fs + [DEV_AREAS_H2, S20_SECTIONS, S20_TILES, R5_A23_BG]

def make_links():
    for k in KEYS:
        d = out(f"{LINKS}/{k}/x"); d = os.path.dirname(d)
        for src, dst in ((SRC[k]["binned"], f"{d}/binned_outputs_x"), (SRC[k]["btf"], f"{d}/{k}_tissue_image.btf")):
            assert os.path.exists(src), src
            if os.path.islink(dst): assert os.readlink(dst) == src, (dst, os.readlink(dst))
            else: os.symlink(src, dst)
    return {k: {n: os.readlink(f"{LINKS}/{k}/{n}") for n in ("binned_outputs_x", f"{k}_tissue_image.btf")} for k in KEYS}

def run_main(path, argv, patches):
    """Esegue il file congelato `path` invariato: prima la parte fuori dal blocco __main__ (definizioni), poi le sovrascritture dei soli percorsi
    (patches: nome globale -> valore), poi il blocco __main__ stesso, con sys.argv = argv. Il blocco deve comparire una sola volta."""
    src = open(path).read(); tag = '\nif __name__ == "__main__":\n'
    assert src.count(tag) == 1, path
    head, body = src.split(tag)
    g = {"__name__": "c7r_" + os.path.basename(path).replace(".", "_"), "__file__": path}
    exec(compile(head, path, "exec"), g)
    for k, v in patches.items():
        assert k in g, k; g[k] = v
    old = sys.argv; sys.argv = list(argv)
    try:
        exec(compile("if True:\n" + body, path, "exec"), g)
    finally:
        sys.argv = old
    return g

def region_um(R0, C0, nb):
    """rettangolo in um (x0, x1, y0, y1) dei bin da 2 um [R0, R0 + nb) x [C0, C0 + nb), nelle coordinate delle aree (x = colonne)."""
    return 2.0 * C0, 2.0 * (C0 + nb), 2.0 * R0, 2.0 * (R0 + nb)
def overlap(rect, a):
    x0, x1, y0, y1 = rect
    return (min(x1, a["x0"] + a["side"]) - max(x0, a["x0"]) > 0) and (min(y1, a["y0"] + a["side"]) - max(y0, a["y0"]) > 0)
