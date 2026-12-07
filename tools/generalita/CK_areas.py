"""tools/generalita/CK_areas.py - C12: aree di rene e fegato (docs/costruzione/REGOLA_C11.md, «Aree»; cancello G-AREAS in «Cancelli»).
Sezioni sigillate: si leggono solo la maschera in tessuto dei quadratini da 8 um (square_008um/spatial/tissue_positions.parquet, colonne di
posizione e in_tissue), scalefactors_json.json (microns_per_pixel) e l'H&E (.btf scelto da paths() di tools/F3.2_areas.py). Nessuna espressione.
Riferimento delle coordinate (quello di tools/sonda/S3_export.py e delle aree del colon in results/generalita/areas): micrometri nella griglia dei
quadratini di Space Ranger, x = 2 * array_col dei quadratini da 2 um = 8 * array_col di quelli da 8 um (bordi), y lo stesso con array_row; l'export
prende i quadratini da 2 um con centro in [x0, x0 + side). Vertici sul reticolo di 50 um con origine 0 (bordi dei quadratini da 2 um), lato 750.
  copertura: quadratini da 8 um in tessuto con centro ((c + 0,5) * 8, (r + 0,5) * 8) nel quadrato / (750 / 8)^2 (area_stats di F3.2 in questo riferimento)
  grigio: grey_fraction() di F3.2 sul quadrato di 750 um dell'H&E (um = pixel * microns_per_pixel, come F3.2), con i lati sugli assi dell'immagine e
          centrato sul punto dell'immagine del centro del quadrato (trasformazione affine griglia -> pixel stimata sui quadratini da 8 um); ammesso se <= GREY_MAX
  tessera di prova di StarDist di F3.2: 250 um nell'H&E centrati sulla mediana dei quadratini da 8 um in tessuto (select() di F3.2), riportata nella griglia
          con la trasformazione inversa (quadrilatero); distanza esatta (shapely) dal quadrato
  ordine dei candidati ammessi: per righe sul reticolo (y0, poi x0); permutazione default_rng([20261207, s, 11]), s = 0 rene, 1 fegato; si accetta
          un quadrato se dista >= 280 um dai gia' accettati (gap() di F3.2) e dalla tessera di prova; 15 accettati: 1-5 V, 6-10 T, 11-15 S (k = 1..5)
  grigio veloce: maschera dei pixel grigi calcolata una volta con le stesse operazioni di grey_fraction() e immagine integrale; confronto esatto con
          grey_fraction() su 60 quadrati per sezione (15 accettati, 25 a caso fra quelli con copertura ammessa, 10 piu' vicini a GREY_MAX, 10 piu' grigi);
          controllo positivo sugli stessi 60 con la soglia di tessera 0,5 sostituita da 0 e 0,001 (valori non nulli)
Uscite: results/generalita/CK/<kidney|liver>/areas/areas_<KV|KT|KS|LV|LT|LS>.csv (formato di S3) e areas_<tessuto>.json; results/generalita/CK/G-AREAS.json.
Uso (radice del repository): OMP_NUM_THREADS=1 .venv/bin/python -B tools/generalita/CK_areas.py <select|gate> [W]   (W processi, al piu' 8; predefinito 6)"""
import os, sys, json, math, hashlib, time, importlib.util
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "1")
import numpy as np, pandas as pd, pyarrow.parquet as pq
from shapely.geometry import box as sbox, Polygon
from multiprocessing import Pool

REPO = os.path.expanduser("~/2025.geo_spatialtrans")
_spec = importlib.util.spec_from_file_location("F32", f"{REPO}/tools/F3.2_areas.py"); F3 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(F3)
RES = f"{REPO}/results/generalita/CK"; RUN = "/mnt/micron/geo_spatialtrans/CK_run"
SECTIONS = {"kidney": dict(label="HumanKidney_FFPE_SR401", s=0, keys=("KV", "KT", "KS")),
            "liver": dict(label="RatLiver_6p5mm_SR410", s=1, keys=("LV", "LT", "LS"))}
SIDE = 750.0; LAT = 50.0; COV_MIN = 0.90; GAP_MIN = F3.MARGIN_UM; SEED = 20261207; N_ACC = 15; N2 = 3350   # quadratini da 2 um per lato (area di 6,5 mm)
GREY_MAX = F3.GREY_MAX; TILE_UM = F3.TILE_UM; TEST_TILE_UM = F3.TEST_TILE_UM
COLS = ["section", "tissue", "k", "x0", "y0", "side", "coverage", "e", "s", "r", "flag_wrong_side", "relax_level", "coverage_min", "n_candidates", "m_um", "xmax_area_um"]
assert GAP_MIN == 280.0 and GREY_MAX == 0.02 and TILE_UM == 50.0 and TEST_TILE_UM == 250.0
# controllo positivo del grigio veloce: grey_fraction() di F3.2 con la soglia di tessera 0,5 sostituita (sostituzioni contate), perche' con 0,5 il
# grigio vale 0 quasi ovunque e il confronto non avrebbe potenza; soglie fisse 0 e 0,001 (quota di pixel grigi della tessera)
import inspect
_src = inspect.getsource(F3.grey_fraction)
for _old, _new in (("def grey_fraction(img, upp, box):", "def grey_fraction_thr(img, upp, box, THR):"), ("> 0.5", "> THR")):
    assert _src.count(_old) == 1, _old; _src = _src.replace(_old, _new)
_ns = dict(vars(F3)); exec(compile(_src, "F3.2_areas.grey_fraction_thr", "exec"), _ns); grey_fraction_thr = _ns["grey_fraction_thr"]
THR_CTRL = (0.0, 0.001)

def out(p):
    p = os.path.abspath(p); assert any(p.startswith(b + "/") for b in (RES, RUN)), f"CK: scrittura fuori da {RES} e {RUN}: {p}"
    os.makedirs(os.path.dirname(p), exist_ok=True); return p
def dump(obj, p):
    p = out(p); json.dump(obj, open(p + ".tmp", "w"), indent=1, default=float); os.replace(p + ".tmp", p)
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()

def inputs(tissue):
    P = F3.paths(SECTIONS[tissue]["label"]); img = str(P["img"]); assert img.endswith("_tissue_image.btf"), img
    f = dict(tissue_positions_008um=str(P["sq8"] / "spatial/tissue_positions.parquet"), scalefactors_008um=str(P["sq8"] / "spatial/scalefactors_json.json"),
             he_image=img, f32_pool_csv=f"{REPO}/results/F3.2/F3.2_pool_{SECTIONS[tissue]['label']}.csv")
    return P, f

def section(tissue):
    """maschera, trasformazione griglia -> pixel, tessera di prova; nessuna espressione"""
    P, f = inputs(tissue); upp = F3.upp_of(P)
    tp = pq.read_table(f["tissue_positions_008um"], columns=["in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]).to_pandas()
    n8 = int(tp.array_col.max()) + 1; assert n8 == int(tp.array_row.max()) + 1 == math.ceil(N2 / 4) and len(tp) == n8 * n8, n8
    X = (tp.array_col.to_numpy() + 0.5) * 8.0; Y = (tp.array_row.to_numpy() + 0.5) * 8.0
    D = np.c_[X, Y, np.ones(len(tp))]; A = np.zeros((2, 3)); res = []
    for i, v in enumerate(("pxl_col_in_fullres", "pxl_row_in_fullres")):
        A[i], *_ = np.linalg.lstsq(D, tp[v].to_numpy(), rcond=None); res.append(float(np.abs(tp[v].to_numpy() - D @ A[i]).max()))
    assert max(res) < 0.5, res                                              # griglia rigida nell'immagine (residuo < 0,5 pixel)
    it = tp.in_tissue.to_numpy() == 1
    cx, cy = float(np.median(tp.pxl_col_in_fullres.to_numpy()[it])) * upp, float(np.median(tp.pxl_row_in_fullres.to_numpy()[it])) * upp   # select() di F3.2
    test_img = (cx - TEST_TILE_UM / 2, cy - TEST_TILE_UM / 2, cx + TEST_TILE_UM / 2, cy + TEST_TILE_UM / 2)
    old = pd.read_csv(f["f32_pool_csv"]); old = old[old.level == "test_tile"].iloc[0]; old_box = tuple(float(old[c]) for c in ("x0", "y0", "x1", "y1"))
    agree = max(abs(a - b) for a, b in zip(test_img, old_box)); assert agree < 1e-6, (test_img, old_box)
    Ainv = np.linalg.inv(A[:, :2])
    def to_grid(px):                                                       # pixel (col, row) -> griglia (x, y) in um
        return Ainv @ (np.asarray(px, float) - A[:, 2])
    corners = [to_grid((xx / upp, yy / upp)) for xx, yy in [(test_img[0], test_img[1]), (test_img[2], test_img[1]), (test_img[2], test_img[3]), (test_img[0], test_img[3])]]
    test_poly = Polygon(corners); assert test_poly.is_valid
    return dict(P=P, files=f, upp=upp, tp=tp, it=it, X=X, Y=Y, A=A, fit_resid_px=res, test_img=test_img, test_csv=old_box, test_agree_um=agree,
                test_poly=test_poly, test_corners=[list(map(float, c)) for c in corners], test_bbox=list(map(float, test_poly.bounds)))

def img_box(S, x0, y0):
    """quadrato di 750 um dell'H&E (um = pixel * upp) centrato sul punto dell'immagine del centro del quadrato (x0, y0) della griglia"""
    pc, pr = S["A"] @ np.array([x0 + SIDE / 2, y0 + SIDE / 2, 1.0]); u = S["upp"]
    return (float(pc * u - SIDE / 2), float(pr * u - SIDE / 2), float(pc * u + SIDE / 2), float(pr * u + SIDE / 2))

def rc0(box, u):                                                           # angolo in pixel come in grey_fraction()
    return int(round(box[1] / u)), int(round(box[0] / u))

def _grey_band(args):
    """maschera dei pixel grigi di una banda, con le stesse operazioni di F3.2 grey_fraction()"""
    img, r0, r1, c0, c1 = args
    reg = F3.read_region(img, r0, r1, c0, c1)
    if reg.ndim == 3 and reg.shape[0] in (3, 4) and reg.shape[-1] not in (3, 4): reg = np.moveaxis(reg, 0, -1)
    reg = reg[..., :3].astype(np.float32); od = -np.log10((reg + 1.0) / 256.0).sum(axis=-1)
    mx, mn = reg.max(axis=-1), reg.min(axis=-1); sat = np.where(mx > 0, (mx - mn) / np.maximum(mx, 1e-6), 0.0)
    g = (sat < 0.08) & (od >= 0.15); assert g.shape == (r1 - r0, c1 - c0), g.shape
    return r0, g

def _grey_direct(args):
    img, u, box = args; return F3.grey_fraction(img, u, box)

def _grey_direct_ctrl(args):
    img, u, box = args; return [grey_fraction_thr(img, u, box, th) for th in THR_CTRL]

def grey_fast(S, boxes, W, thrs=(0.5,)):
    """grigio di grey_fraction() per molti quadrati: maschera dei pixel una volta, immagine integrale, tessere di t pixel dall'angolo di ogni quadrato"""
    u = S["upp"]; t = int(round(TILE_UM / u)); n = int(round(SIDE / TILE_UM)); img = str(S["P"]["img"])
    rc = np.array([rc0(b, u) for b in boxes]); R0, C0 = int(rc[:, 0].min()), int(rc[:, 1].min()); R1, C1 = int(rc[:, 0].max()) + n * t, int(rc[:, 1].max()) + n * t
    import tifffile
    with tifffile.TiffFile(img) as tf: H, Wd = tf.series[0].shape[:2]
    assert R0 >= 0 and C0 >= 0 and R1 <= H and C1 <= Wd, (R0, C0, R1, C1, H, Wd)   # ogni quadrato dentro l'immagine: grey_fraction legge n*t x n*t pixel
    G = np.zeros((R1 - R0, C1 - C0), bool); BAND = 1024
    jobs = [(img, r, min(r + BAND, R1), C0, C1) for r in range(R0, R1, BAND)]
    with Pool(W) as p:
        for r, g in p.imap_unordered(_grey_band, jobs): G[r - R0:r - R0 + g.shape[0]] = g
    I = np.zeros((G.shape[0] + 1, G.shape[1] + 1), np.int64); np.cumsum(G, axis=0, out=I[1:, 1:]); np.cumsum(I[1:, 1:], axis=1, out=I[1:, 1:]); del G
    e = np.arange(n + 1) * t; rr = (rc[:, 0] - R0)[:, None] + e[None, :]; cc = (rc[:, 1] - C0)[:, None] + e[None, :]
    S4 = I[rr[:, :, None], cc[:, None, :]]                                 # (m, n+1, n+1)
    cnt = S4[:, 1:, 1:] - S4[:, :-1, 1:] - S4[:, 1:, :-1] + S4[:, :-1, :-1]
    fr = {th: (cnt / float(t * t) > th).reshape(len(boxes), -1).mean(axis=1).astype(float) for th in thrs}
    return fr, dict(tile_px=t, n_tiles_side=n, region_px=[R0, C0, R1, C1], image_shape=[int(H), int(Wd)], max_tile_grey_pixel_share=float(cnt.max() / float(t * t)))

def lattice(S):
    """copertura su tutto il reticolo con l'immagine integrale della maschera; indici dei quadratini con centro in [x0, x0 + 750)"""
    xs = np.arange(0.0, N2 * 2.0 - SIDE + 1e-9, LAT); n8 = int(round(math.sqrt(len(S["tp"]))))
    M = np.zeros((n8, n8)); M[S["tp"].array_row.to_numpy()[S["it"]], S["tp"].array_col.to_numpy()[S["it"]]] = 1
    I = np.zeros((n8 + 1, n8 + 1)); I[1:, 1:] = M.cumsum(0).cumsum(1); ctr = (np.arange(n8) + 0.5) * 8.0
    lo = np.searchsorted(ctr, xs, "left"); hi = np.searchsorted(ctr, xs + SIDE, "left")
    cnt = I[hi[:, None], hi[None, :]] - I[lo[:, None], hi[None, :]] - I[hi[:, None], lo[None, :]] + I[lo[:, None], lo[None, :]]   # [iy, ix]
    return xs, cnt / (SIDE / 8.0) ** 2

def cov_direct(S, x0, y0):
    """area_stats() di F3.2 con i centri dei quadratini da 8 um in tessuto nella griglia"""
    B = pd.DataFrame({"x": S["X"][S["it"]], "y": S["Y"][S["it"]]}); return F3.area_stats(B, (x0, y0, x0 + SIDE, y0 + SIDE), [], S["upp"])[1]

def select(tissue, W):
    cfg = SECTIONS[tissue]; t0 = time.time(); P, f = inputs(tissue)
    md5_before = {k: md5(v) for k, v in f.items()}
    S = section(tissue); xs, cov = lattice(S); ny = nx = len(xs)
    okc = np.argwhere(cov >= COV_MIN)                                       # (iy, ix), per righe
    boxes_c = [img_box(S, xs[ix], xs[iy]) for iy, ix in okc]
    gall, ginfo = grey_fast(S, boxes_c, W, (0.5,) + THR_CTRL); gfast = gall[0.5]
    grey = np.full((ny, nx), np.nan); grey[okc[:, 0], okc[:, 1]] = gfast
    pos_of = {(int(iy), int(ix)): j for j, (iy, ix) in enumerate(okc)}
    adm = (cov >= COV_MIN) & (grey <= GREY_MAX)                             # NaN (copertura bassa) -> False
    cand = np.argwhere(adm)                                                 # ordine per righe sul reticolo: y0, poi x0
    rng = np.random.default_rng([SEED, cfg["s"], 11]); perm = rng.permutation(len(cand))
    acc = []; n_seen = 0
    for pos, q in enumerate(perm):
        iy, ix = cand[q]; x0, y0 = float(xs[ix]), float(xs[iy]); bx = (x0, y0, x0 + SIDE, y0 + SIDE); n_seen = pos + 1
        if any(F3.gap(bx, a["box"]) < GAP_MIN for a in acc): continue
        gt = float(sbox(*bx).distance(S["test_poly"]))
        if gt < GAP_MIN: continue
        acc.append(dict(order=len(acc) + 1, perm_pos=pos, x0=x0, y0=y0, box=bx, coverage=float(cov[iy, ix]), grey_fast=float(grey[iy, ix]),
                        gap_test_um=gt, gap_test_bbox_um=F3.gap(bx, tuple(S["test_bbox"])), img_box_um=img_box(S, x0, y0)))
        if len(acc) == N_ACC: break
    assert len(acc) == N_ACC, f"{tissue}: solo {len(acc)} quadrati accettati su {len(cand)} ammessi"
    # controllo del grigio veloce contro grey_fraction() di F3.2
    chk = [("accepted", a["x0"], a["y0"]) for a in acc]
    r2 = np.random.default_rng([SEED, cfg["s"], 99]); for_rand = okc[r2.choice(len(okc), 25, replace=False)]
    chk += [("random_coverage_ok", float(xs[ix]), float(xs[iy])) for iy, ix in for_rand]
    near = np.argsort(np.abs(gfast - GREY_MAX), kind="stable")[:10]; chk += [("near_grey_max", float(xs[okc[j][1]]), float(xs[okc[j][0]])) for j in near]
    top = np.lexsort((-gall[THR_CTRL[0]], -gfast))[:10]; chk += [("highest_grey", float(xs[okc[j][1]]), float(xs[okc[j][0]])) for j in top]
    args = [(str(P["img"]), S["upp"], img_box(S, x0, y0)) for _, x0, y0 in chk]
    with Pool(W) as p: gd = p.map(_grey_direct, args); gc = p.map(_grey_direct_ctrl, args)
    xi = {float(v): i for i, v in enumerate(xs)}
    gchk = [dict(set=s_, x0=x0, y0=y0, fast=float(grey[xi[y0], xi[x0]]), direct=float(d), equal=bool(float(grey[xi[y0], xi[x0]]) == float(d))) for (s_, x0, y0), d in zip(chk, gd)]
    pchk = []
    for (s_, x0, y0), dd in zip(chk, gc):
        j = pos_of[(xi[y0], xi[x0])]
        for th, d in zip(THR_CTRL, dd): pchk.append(dict(set=s_, x0=x0, y0=y0, tile_thr=th, fast=float(gall[th][j]), direct=float(d), equal=bool(float(gall[th][j]) == float(d))))
    cchk = [dict(x0=x0, y0=y0, fast=float(cov[xi[y0], xi[x0]]), direct=cov_direct(S, x0, y0)) for _, x0, y0 in chk]
    for c in cchk: c["equal"] = bool(abs(c["fast"] - c["direct"]) < 1e-12)
    assert all(c["equal"] for c in gchk + pchk + cchk), "veloce diverso dal diretto"
    for a in acc: a["grey_direct"] = next(c["direct"] for c in gchk if c["set"] == "accepted" and c["x0"] == a["x0"] and c["y0"] == a["y0"])
    # file nel formato di S3, uno per chiave
    od = f"{RES}/{tissue}/areas"; rows = {}
    for j, key in enumerate(cfg["keys"]):
        rows[key] = pd.DataFrame([dict(section=key, tissue="tumour", k=i + 1, x0=a["x0"], y0=a["y0"], side=SIDE, coverage=a["coverage"], e=np.nan, s=np.nan, r=np.nan,
                                       flag_wrong_side=np.nan, relax_level=np.nan, coverage_min=COV_MIN, n_candidates=int(len(cand)), m_um=np.nan,
                                       xmax_area_um=a["x0"] + SIDE) for i, a in enumerate(acc[5 * j:5 * j + 5])], columns=COLS)
        rows[key].to_csv(out(f"{od}/areas_{key}.csv"), index=False)
    md5_after = {k: md5(v) for k, v in f.items()}
    pairs = [F3.gap(acc[i]["box"], acc[j]["box"]) for i in range(N_ACC) for j in range(i + 1, N_ACC)]
    info = dict(rule="docs/costruzione/REGOLA_C11.md «Aree»", script="tools/generalita/CK_areas.py", section=cfg["label"], tissue=tissue, tissue_label="tumour",
                keys={k: f"areas_{k}.csv" for k in cfg["keys"]}, order_of_keys="accettati 1-5 -> %s, 6-10 -> %s, 11-15 -> %s (k = 1..5)" % cfg["keys"],
                frame="um nella griglia dei quadratini di Space Ranger: x = 2*array_col (2 um) = 8*array_col (8 um), bordi; y con array_row; formato di S3_export (quadratini da 2 um con centro in [x0, x0+side))",
                lattice=dict(step_um=LAT, side_um=SIDE, x0_min=float(xs[0]), x0_max=float(xs[-1]), n_per_axis=int(nx), grid_2um_per_side=N2, grid_8um_per_side=int(round(math.sqrt(len(S["tp"]))))),
                n_lattice=int(nx * ny), n_coverage_ok=int(len(okc)), n_grey_ok_among_coverage_ok=int((gfast <= GREY_MAX).sum()), n_admitted=int(len(cand)), n_examined_in_permutation=int(n_seen),
                candidate_order="per righe sul reticolo (y0 crescente, poi x0 crescente), np.argwhere sulla matrice [iy, ix]",
                seed=[SEED, cfg["s"], 11], gap_min_um=GAP_MIN, coverage_min=COV_MIN, grey_max=GREY_MAX,
                coverage_def="quadratini da 8 um in tessuto (maschera di Space Ranger) con centro ((c+0.5)*8, (r+0.5)*8) in [x0,x0+750)x[y0,y0+750) / (750/8)^2 (area_stats di F3.2)",
                grey_def="grey_fraction() di F3.2 (tessere di %d pixel, %d per lato) sul quadrato di 750 um dell'H&E centrato sul punto dell'immagine del centro del quadrato" % (ginfo["tile_px"], ginfo["n_tiles_side"]),
                upp=S["upp"], affine_px_from_grid_um=S["A"].tolist(), affine_fit_max_resid_px=S["fit_resid_px"],
                test_tile=dict(image_um_recomputed=list(S["test_img"]), image_um_F32_csv=list(S["test_csv"]), max_abs_diff_um=S["test_agree_um"],
                               grid_um_corners=S["test_corners"], grid_um_bbox=S["test_bbox"], gap_def="distanza esatta (shapely) fra il quadrato e il quadrilatero nella griglia"),
                grey_fast=ginfo, grey_fast_vs_direct=dict(n=len(gchk), n_equal=int(sum(c["equal"] for c in gchk)), all_equal=bool(all(c["equal"] for c in gchk)), rows=gchk),
                grey_fast_vs_direct_positive_control=dict(note="grey_fraction() di F3.2 con la soglia di tessera 0,5 sostituita da tile_thr (sostituzione contata); valori non nulli",
                    n=len(pchk), n_equal=int(sum(c["equal"] for c in pchk)), all_equal=bool(all(c["equal"] for c in pchk)),
                    n_direct_nonzero=int(sum(c["direct"] > 0 for c in pchk)), direct_range=[float(min(c["direct"] for c in pchk)), float(max(c["direct"] for c in pchk))], rows=pchk),
                coverage_fast_vs_direct=dict(n=len(cchk), all_equal=bool(all(c["equal"] for c in cchk))),
                areas=[dict(key=cfg["keys"][(a["order"] - 1) // 5], k=(a["order"] - 1) % 5 + 1, **{k: v for k, v in a.items() if k != "box"}) for a in acc],
                min_pairwise_gap_um=float(min(pairs)), min_gap_test_um=float(min(a["gap_test_um"] for a in acc)),
                columns_not_applicable="e, s, r, flag_wrong_side, relax_level, m_um vuoti: nessuna espressione letta, un solo livello, nessuna meta' di sviluppo",
                inputs=f, md5_before=md5_before, md5_after=md5_after, md5_identical=bool(md5_before == md5_after), seconds=round(time.time() - t0, 1))
    dump(info, f"{od}/areas_{tissue}.json"); assert info["md5_identical"]
    print(json.dumps({"tissue": tissue, "n_lattice": info["n_lattice"], "n_cov_ok": info["n_coverage_ok"], "n_admitted": info["n_admitted"],
                      "grey_check": f"{info['grey_fast_vs_direct']['n_equal']}/{info['grey_fast_vs_direct']['n']}",
                      "grey_ctrl": f"{info['grey_fast_vs_direct_positive_control']['n_equal']}/{info['grey_fast_vs_direct_positive_control']['n']}",
                      "max_tile_share": round(ginfo["max_tile_grey_pixel_share"], 4), "s": info["seconds"]}), flush=True)

def gate(W):
    """G-AREAS: tutto ricalcolato dai CSV scritti, con la maschera e grey_fraction() diretti"""
    by = []; n_pass_all = 0
    for tissue, cfg in SECTIONS.items():
        P, f = inputs(tissue); m0 = {k: md5(v) for k, v in f.items()}; S = section(tissue)
        A = pd.concat([pd.read_csv(f"{RES}/{tissue}/areas/areas_{k}.csv") for k in cfg["keys"]], ignore_index=True)
        assert list(A.columns) == COLS
        with Pool(W) as p: gd = p.map(_grey_direct, [(str(P["img"]), S["upp"], img_box(S, r.x0, r.y0)) for r in A.itertuples()])
        boxes = [(r.x0, r.y0, r.x0 + r.side, r.y0 + r.side) for r in A.itertuples()]; sq = []
        for i, r in enumerate(A.itertuples()):
            cv = cov_direct(S, r.x0, r.y0); gaps = [F3.gap(boxes[i], boxes[j]) for j in range(len(A)) if j != i]
            gt = float(sbox(*boxes[i]).distance(S["test_poly"]))
            d = dict(key=r.section, k=int(r.k), x0=float(r.x0), y0=float(r.y0), side=float(r.side), tissue=r.tissue, coverage=cv, coverage_csv_equal=bool(abs(cv - r.coverage) < 1e-12),
                     grey=float(gd[i]), min_gap_um=float(min(gaps)), gap_test_um=gt,
                     lattice=bool(r.x0 % LAT == 0 and r.y0 % LAT == 0 and 0 <= r.x0 and 0 <= r.y0 and r.x0 + r.side <= N2 * 2.0 and r.y0 + r.side <= N2 * 2.0))
            d["pass"] = bool(d["side"] == SIDE and d["tissue"] == "tumour" and d["lattice"] and d["coverage_csv_equal"] and cv >= COV_MIN and d["grey"] <= GREY_MAX
                             and d["min_gap_um"] >= GAP_MIN and gt >= GAP_MIN); sq.append(d)
        disjoint = all(F3.gap(boxes[i], boxes[j]) > 0 for i in range(len(A)) for j in range(i + 1, len(A)))
        keys_ok = all(sorted(A[A.section == k].k.tolist()) == [1, 2, 3, 4, 5] for k in cfg["keys"])
        m1 = {k: md5(v) for k, v in f.items()}; n_pass = sum(d["pass"] for d in sq) if (disjoint and keys_ok and len(A) == N_ACC) else 0; n_pass_all += n_pass
        by.append(dict(tissue=tissue, section=cfg["label"], n=int(len(A)), keys_5_each=bool(keys_ok), disjoint=bool(disjoint), n_squares_pass=int(n_pass),
                       coverage_range=[float(min(d["coverage"] for d in sq)), float(max(d["coverage"] for d in sq))],
                       grey_range=[float(min(d["grey"] for d in sq)), float(max(d["grey"] for d in sq))],
                       min_pairwise_gap_um=float(min(d["min_gap_um"] for d in sq)), min_gap_test_um=float(min(d["gap_test_um"] for d in sq)),
                       md5_identical=bool(m0 == m1), md5=m1, squares=sq))
    g = {"G-AREAS": dict(rule="docs/costruzione/REGOLA_C11.md, Cancelli: 15 quadrati per sezione, disgiunti, copertura >= 0.90, grigio <= 0.02, distanze >= 280 um fra loro e dalla tessera di prova",
                         required="30/30", n_pass=int(n_pass_all), n_total=2 * N_ACC, pass_=bool(n_pass_all == 2 * N_ACC and all(b["md5_identical"] for b in by)), by_section=by)}
    g["G-AREAS"]["pass"] = g["G-AREAS"].pop("pass_")
    dump(g, f"{RES}/G-AREAS.json")
    print(json.dumps({"G-AREAS": g["G-AREAS"]["pass"], "n": f"{n_pass_all}/{2 * N_ACC}", "by": [(b["tissue"], b["n_squares_pass"], b["disjoint"], b["md5_identical"]) for b in by]}), flush=True)
    return g["G-AREAS"]["pass"]

if __name__ == "__main__":
    cmd = sys.argv[1]; W = int(sys.argv[2]) if len(sys.argv) > 2 else 6; assert 1 <= W <= 8, W
    if cmd == "select":
        for t in SECTIONS: select(t, W)
        sys.exit(0 if gate(W) else 3)
    elif cmd == "gate":
        sys.exit(0 if gate(W) else 3)
    else:
        raise SystemExit(cmd)
