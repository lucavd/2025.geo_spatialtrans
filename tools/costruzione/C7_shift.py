"""tools/costruzione/C7_shift.py - costruzione 7 (docs/costruzione/REGOLA_C6.md, «Bracci» e cancello G-CODE): spostamento dei trascritti e
fondo applicati all'uscita del simulatore congelato Ysub. Nessun file congelato modificato; nessun modulo del simulatore importato o sovrascritto.

Modello (regola C-2 di S2.0, tools/S2_0_common.field_ft). Ogni UMI di Ysub riceve una posizione uniforme dentro il suo quadratino da 2 um
(dichiarato: Ysub conserva solo il quadratino). Con probabilita' w si sposta di un vettore della coda E(r) = exp(-r/ell) / (2 pi ell^2)
(R5_common.exp_ft: raggio ~ Gamma(forma 2, scala ell), angolo uniforme); altrimenti di una gaussiana isotropa di deviazione sigma_e con
probabilita' pi = exp(-din / D), sigma_in altrimenti. din = distanza dal bordo del tessuto del sottopixel da 0,5 um in cui cade l'UMI
(distance_transform_edt come S2_0_common.region_extra); pi = 0 per un UMI che cade fuori dalla maschera del tessuto (come field_ft).
Poi l'UMI torna al quadratino da 2 um che contiene la nuova posizione; gli UMI che escono dall'area si perdono (dichiarato).
Fondo: Poisson(b) UMI per quadratino da 2 um dell'area; geni dal profilo medio dell'area simulata stessa (somma dei conteggi di Ysub
dell'area, normalizzata). Modi: shift_bg = Ysf (spostamento + fondo), bg = Ybg (solo fondo), shift = solo spostamento (test).

Punto d'inserimento. Ysub non applica effetti per quadratino (tools/sonda/S4_sim_arms.py: conteggi solo nel tessuto, «nessuno spostamento,
striscia o fondo»; nessun fattore di riga, colonna o efficienza di cattura): lo spostamento si applica quindi a posteriori su X.parquet.

Numeri casuali comuni fra i bracci: per seme e area (chiave = primi 8 caratteri esadecimali dell'md5 di X.parquet sorgente) NU = 9 uniformi
per UMI, nell'ordine delle righe di X.parquet espanse per n, flusso default_rng([SEED_C7, seme, chiave, 0]); i parametri le trasformano
per inversione (posizione, ramo coda, ramo largo, raggio = -ell log((1-u1)(1-u2)), angolo, due normali = ndtri). Fondo: flusso separato
default_rng([SEED_C7, seme, chiave, 1]).

Maschera del tessuto per din (--mask): he (predefinita) = maschera H&E della sezione vera (R5_tiles.region_masks con tissue_mask_r5 e
bolle escluse, come le tessere di R5) sull'area allargata di MARGIN_BINS quadratini per lato, registrazione di Space Ranger (affine locale
R5_tiles.local_affine); sim = in_tissue dei quadratini del simulato. Fuori dalla regione nota il tessuto si assume presente: il bordo
dell'area non e' un bordo del tessuto.

Uscita: <dst_dir> con gli stessi file del simulatore (copie identiche byte per byte, X.parquet riscritto come S4_sim_arms.run) e
C7_shift.json; nessun file della catena. Rilanciabile: se dst esiste con gli stessi argomenti stampa «present».
Uso: .venv/bin/python -B tools/costruzione/C7_shift.py apply <src_dir> <dst_dir> --params <params.json> --seed <int>
         --mode {shift_bg,bg,shift} [--mask {he,sim}] [--section {auto,H2,P2,none}]
     .venv/bin/python -B tools/costruzione/C7_shift.py pishare <out.csv> <D,D,..> <src_dir> [<src_dir> ..]
         (quota attesa di UMI con pi > 0,01 per area, maschere he e sim; calcolo geometrico, nessuna misura)"""
import os, sys, json, glob, time, hashlib, argparse, shutil
import numpy as np, pandas as pd, scipy.sparse as sp, pyarrow as pa, pyarrow.parquet as pq
from scipy import ndimage, special

REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
SEED_C7 = 20261205
BIN_UM, SUB = 2.0, 4; SUB_UM = BIN_UM / SUB
MARGIN_BINS = 100                      # 200 um: pi(200 um) <= exp(-200 / 24.8) = 3e-4 al D massimo del pannello (REGOLA_C6, G-PLAUS)
NU, CHUNK = 9, 1_000_000
PARAM_KEYS = ("sigma_in", "sigma_e", "D", "w", "ell", "b")
MODES = ("shift_bg", "bg", "shift")
SIM_FILES = ("bins.parquet", "cells.parquet", "cells_src.parquet", "cell_truth.npz", "export.json", "genes.tsv", "territory.npy", "X.parquet")
CHAIN_PREFIX = ("b2c_", "blocks", "rctd", "labels_", "exp_labels_", "chain_times", "cells_label")
P2_BTF = f"{M}/data_real/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_tissue_image.btf"   # come tools/generalita/CG_common.P2_BTF
_H2 = f"{M}/data_lung/H2/visium"; _P2 = f"{M}/data_bridge/CRC_P2_SR300/binned_outputs_x/binned_outputs/square_002um/spatial"
SECTIONS = {"H2": dict(tp=f"{_H2}/binned/binned_outputs/square_002um/spatial/tissue_positions.parquet",
                       sf=f"{_H2}/binned/binned_outputs/square_002um/spatial/scalefactors_json.json",
                       img=f"{_H2}/Visium_HD_Human_Lung_Cancer_HD_Only_Experiment2_tissue_image.btf"),
            "P2": dict(tp=f"{_P2}/tissue_positions.parquet", sf=f"{_P2}/scalefactors_json.json", img=P2_BTF)}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()

def under(p, base):
    p, b = os.path.abspath(p), os.path.abspath(base); return p == b or p.startswith(b.rstrip("/") + "/")

def frozen_roots():
    return tuple(sorted(glob.glob(f"{M}/data_*"))) + tuple(f"{M}/{d}" for d in ("CF_run", "CG_run", "R5", "S2.0")) + (f"{REPO}/results",)

def load_params(p):
    prm = json.load(open(p)) if isinstance(p, str) else dict(p)
    miss = [k for k in PARAM_KEYS if k not in prm]; assert not miss, f"parametri mancanti: {miss}"
    prm = {k: float(prm[k]) for k in PARAM_KEYS}
    assert prm["sigma_in"] >= 0 and prm["sigma_e"] >= 0 and prm["D"] > 0 and 0 <= prm["w"] <= 1 and prm["ell"] > 0 and prm["b"] >= 0, prm
    return prm

def sim_files(src):
    fs = list(SIM_FILES) + sorted(os.path.basename(p) for p in glob.glob(f"{src}/*_check.json"))
    miss = [f for f in fs if not os.path.exists(f"{src}/{f}")]; assert not miss, f"file del simulatore mancanti in {src}: {miss}"
    return fs

def area_grid(bins):
    """Origine (riga, colonna di array) e dimensioni dell'area; bin_id = indice riga-maggiore nell'area (verificato)."""
    r0, c0 = int(bins.row.min()), int(bins.col.min()); nr, nc = int(bins.row.max()) - r0 + 1, int(bins.col.max()) - c0 + 1
    assert len(bins) == nr * nc and np.array_equal(bins.bin_id.to_numpy(), (bins.row.to_numpy() - r0) * nc + (bins.col.to_numpy() - c0)), "griglia non regolare"
    return r0, c0, nr, nc

def stream_seeds(seed, key):
    return [SEED_C7, int(seed), int(key), 0], [SEED_C7, int(seed), int(key), 1]

# ------------------------------------------------------------------ maschere del tessuto (sottogriglia di 0,5 um, regione allargata)
def mask_sim(bins, r0, c0, nr, nc, margin=MARGIN_BINS):
    fb = np.ones((nr + 2 * margin, nc + 2 * margin), bool)
    fb[margin:margin + nr, margin:margin + nc] = bins.in_tissue.to_numpy().astype(bool).reshape(nr, nc)
    return np.kron(fb, np.ones((SUB, SUB), bool)), dict(mask="sim", margin_bins=margin, tissue_frac_area=float(bins.in_tissue.mean()))

def section_of(src):
    s = json.load(open(f"{src}/export.json")).get("src", "")
    if "/CF_run/" in s: return "H2"
    if "/CG_run/" in s: return "P2"
    return "none"

def mask_he(bins, r0, c0, nr, nc, sec, margin=MARGIN_BINS):
    """Maschera H&E della sezione vera (come R5_tiles: tissue_mask_r5, bolle escluse, fuori immagine = non tessuto)."""
    for p in (f"{REPO}/tools",):
        if p not in sys.path: sys.path.insert(0, p)
    import R5_tiles as RT, tifffile
    assert nr == nc, "region_masks vuole una regione quadrata"
    s = SECTIONS[sec]; Rr, Cr, nb = r0 - margin, c0 - margin, nr + 2 * margin; assert Rr >= 0 and Cr >= 0
    tp = pq.read_table(s["tp"], columns=["array_row", "array_col", "in_tissue", "pxl_row_in_fullres", "pxl_col_in_fullres"],
                       filters=[("array_row", ">=", Rr), ("array_row", "<", Rr + nb), ("array_col", ">=", Cr), ("array_col", "<", Cr + nb)]).to_pandas()
    PXR = np.full((Rr + nb, Cr + nb), np.nan); PXC = np.full((Rr + nb, Cr + nb), np.nan); IT = np.zeros((Rr + nb, Cr + nb), bool)
    ar, ac = tp.array_row.to_numpy(), tp.array_col.to_numpy()
    PXR[ar, ac] = tp.pxl_row_in_fullres.to_numpy(); PXC[ar, ac] = tp.pxl_col_in_fullres.to_numpy(); IT[ar, ac] = tp.in_tissue.to_numpy().astype(bool)
    sr_match = float(np.mean(IT[r0:r0 + nr, c0:c0 + nc].ravel() == bins.in_tissue.to_numpy().astype(bool)))
    Ml, tl, res = RT.local_affine(PXR, PXC, Rr, Cr, nb)
    with tifffile.TiffFile(s["img"]) as tf:
        sh = tf.series[0].shape; H, W = (sh[1], sh[2]) if tf.series[0].axes[0] in "SC" else (sh[0], sh[1])
    upp = json.load(open(s["sf"]))["microns_per_pixel"]
    f, fa, bub, ok = RT.region_masks(s["img"], H, W, upp, Ml, tl, Rr, Cr, nb)
    a = (slice(margin * SUB, (margin + nr) * SUB), slice(margin * SUB, (margin + nc) * SUB))
    info = dict(mask="he", section=sec, margin_bins=margin, affine_local_maxres_px=float(res), sr_in_tissue_match_area=sr_match,
                he_tissue_frac_area=float(f[a].mean()), he_tissue_frac_region=float(f.mean()), bubble_frac_area=float(bub[a].mean()),
                in_image_frac_region=float(ok.mean()), upp=float(upp), image=s["img"], tissue_positions=s["tp"])
    return np.asarray(f, bool), info

def edge_distance(f):
    """din (um) di ogni sottopixel del tessuto dal bordo (0 fuori dal tessuto); senza bordo noto: infinito."""
    if f.all(): return np.full(f.shape, np.inf)
    return ndimage.distance_transform_edt(f) * SUB_UM

def edge_weight(din, inside, D):
    """pi = exp(-din / D) nel tessuto, 0 fuori (come S2_0_common.field_ft)."""
    return np.where(inside, np.exp(np.maximum(-din / D, -60.0)), 0.0)

# ------------------------------------------------------------------ nucleo dello spostamento
def shift_umis(rr, cc, U, prm, f, din, off):
    """rr, cc: quadratino di ogni UMI (indici nell'area); U: uniformi (n, NU); f, din: sottogriglia della regione, origine a -off quadratini.
    Restituisce righe e colonne nuove (indici nell'area, anche fuori), indice dell'UMI di origine, ramo (0 coda, 1 largo, 2 stretto), pi."""
    ux, uy, ub, upi, ur1, ur2, uth, ug1, ug2 = U.T
    sr = (rr + off) * SUB + np.floor(uy * SUB).astype(np.int64); sc = (cc + off) * SUB + np.floor(ux * SUB).astype(np.int64)
    pi = edge_weight(din[sr, sc], f[sr, sc], prm["D"])
    tail = ub < prm["w"]
    wide = ~tail & (upi < pi)
    i_t = np.flatnonzero(tail); i_w = np.flatnonzero(wide)
    i_n = np.flatnonzero(~tail & ~wide)
    rad = -prm["ell"] * np.log((1.0 - ur1[i_t]) * (1.0 - ur2[i_t])); th = 2.0 * np.pi * uth[i_t]
    z1 = special.ndtri(ug1 + 2.0 ** -54); z2 = special.ndtri(ug2 + 2.0 ** -54)
    dy = np.concatenate([rad * np.sin(th), prm["sigma_e"] * z1[i_w], prm["sigma_in"] * z1[i_n]])
    dx = np.concatenate([rad * np.cos(th), prm["sigma_e"] * z2[i_w], prm["sigma_in"] * z2[i_n]])
    src = np.concatenate([i_t, i_w, i_n]); branch = np.repeat(np.array([0, 1, 2], np.int8), [len(i_t), len(i_w), len(i_n)])
    r2 = rr[src] + np.floor(uy[src] + dy / BIN_UM).astype(np.int64); c2 = cc[src] + np.floor(ux[src] + dx / BIN_UM).astype(np.int64)
    return r2, c2, src, branch, pi, dy, dx

def background(rng_b, prm, n_bins, prof):
    """Poisson(b) UMI per quadratino, geni dal profilo prof (conteggi per gene dell'area)."""
    p_bg = prof / prof.sum()
    nbg = rng_b.poisson(prm["b"], n_bins); tot = int(nbg.sum())
    cdf = np.cumsum(p_bg); cdf = cdf / cdf[-1]
    gb = np.searchsorted(cdf, rng_b.random(tot), side="right").astype(np.int64)
    return np.repeat(np.arange(n_bins, dtype=np.int64), nbg), gb

def simulate(bin_umi, gene_umi, n_genes, nr, nc, prm, mode, seed, key, f, din, off, diag=None):
    """UMI di Ysub (quadratino e gene per UMI, nell'ordine di X.parquet) -> UMI di uscita (quadratino, gene) e statistiche."""
    assert mode in MODES, mode
    s_shift, s_bg = stream_seeds(seed, key); rng_s = np.random.default_rng(s_shift); rng_b = np.random.default_rng(s_bg)
    N = len(bin_umi); n_bins = nr * nc; ob, og = [], []; lost = 0; br_cnt = np.zeros(3, np.int64); pi_gt = 0; off_mask = 0; hu = hashlib.md5()
    for s0 in range(0, N, CHUNK):
        U = rng_s.random((min(CHUNK, N - s0), NU)); hu.update(U.tobytes())
        ib = bin_umi[s0:s0 + len(U)]; rr, cc = ib // nc, ib % nc
        if mode == "bg":                                                  # nessuno spostamento: solo la geometria di pi (stesse posizioni)
            sr = (rr + off) * SUB + np.floor(U[:, 1] * SUB).astype(np.int64); sc = (cc + off) * SUB + np.floor(U[:, 0] * SUB).astype(np.int64)
            pi = edge_weight(din[sr, sc], f[sr, sc], prm["D"]); pi_gt += int((pi > 0.01).sum()); off_mask += int((~f[sr, sc]).sum())
            ob.append(ib); og.append(gene_umi[s0:s0 + len(U)]); continue
        r2, c2, src, br, pi, dy, dx = shift_umis(rr, cc, U, prm, f, din, off)
        sr = (rr + off) * SUB + np.floor(U[:, 1] * SUB).astype(np.int64); sc = (cc + off) * SUB + np.floor(U[:, 0] * SUB).astype(np.int64)
        off_mask += int((~f[sr, sc]).sum())
        ok = (r2 >= 0) & (r2 < nr) & (c2 >= 0) & (c2 < nc); lost += int((~ok).sum())
        ob.append((r2 * nc + c2)[ok]); og.append(gene_umi[s0:s0 + len(U)][src][ok])
        br_cnt += np.bincount(br, minlength=3); pi_gt += int((pi > 0.01).sum())
        if diag is not None:
            for k_, v_ in (("src", src + s0), ("branch", br), ("r2", r2), ("c2", c2), ("dy", dy), ("dx", dx), ("pi", pi[src]), ("ub", U[src, 2])):
                diag.setdefault(k_, []).append(v_)
    if diag is not None:
        for k_ in list(diag): diag[k_] = np.concatenate(diag[k_]) if diag[k_] else np.zeros(0)
        diag["u_md5"] = hu.hexdigest()
    n_bg = 0
    if mode in ("shift_bg", "bg") and prm["b"] > 0:
        prof = np.bincount(gene_umi, minlength=n_genes).astype(float)
        bb, gb = background(rng_b, prm, n_bins, prof); n_bg = len(bb); ob.append(bb); og.append(gb)
    out_b = np.concatenate(ob) if ob else np.zeros(0, np.int64); out_g = np.concatenate(og) if og else np.zeros(0, np.int64)
    st = dict(umi_src=int(N), umi_lost_out_of_area=int(lost), share_lost_out_of_area=float(lost / N) if N else 0.0,
              branch_counts=None if mode == "bg" else dict(tail=int(br_cnt[0]), wide=int(br_cnt[1]), narrow=int(br_cnt[2])),
              umi_pi_gt_0_01=int(pi_gt), share_pi_gt_0_01=float(pi_gt / N) if N else 0.0, share_umi_outside_mask=float(off_mask / N) if N else 0.0,
              umi_bg_added=int(n_bg), umi_out=int(len(out_b)), seed_shift=s_shift, seed_bg=s_bg, u_md5=hu.hexdigest())
    return out_b, out_g, st

def write_X(path, out_b, out_g, n_bins, n_genes):
    """Come tools/sonda/S4_sim_arms.run: csr con somma dei duplicati, coo, parquet (bin, gene, n) int64."""
    X = sp.csr_matrix((np.ones(len(out_b), np.int64), (out_b, out_g)), shape=(n_bins, n_genes)); X.sum_duplicates(); C = X.tocoo()
    pq.write_table(pa.Table.from_pandas(pd.DataFrame({"bin": C.row.astype(np.int64), "gene": C.col.astype(np.int64), "n": C.data.astype(np.int64)}),
                                        preserve_index=False), path)

def file_stat(p):
    st = os.stat(p); return dict(path=p, size=int(st.st_size), mtime=float(st.st_mtime))

def build_mask(src, bins, r0, c0, nr, nc, mask, section):
    if mask == "sim": return mask_sim(bins, r0, c0, nr, nc)
    sec = section_of(src) if section == "auto" else section
    assert sec in SECTIONS, f"maschera he: sezione sconosciuta per {src} ({sec}); usare --section H2|P2 o --mask sim"
    return mask_he(bins, r0, c0, nr, nc, sec)

def apply(src, dst, params, seed, mode, mask="he", section="auto"):
    t0 = time.time(); src, dst = os.path.abspath(src), os.path.abspath(dst); prm = load_params(params)
    assert mode in MODES and mask in ("he", "sim"), (mode, mask)
    assert not under(dst, src) and not under(src, dst), "src e dst si sovrappongono"
    bad = [r for r in frozen_roots() if under(dst, r)]; assert not bad, f"dst sotto una radice congelata: {bad}"
    files = sim_files(src)
    args = dict(src=src, mode=mode, params=prm, seed=int(seed), mask=mask, section=section)
    if os.path.exists(f"{dst}/C7_shift.json"):
        old = json.load(open(f"{dst}/C7_shift.json")); assert {k: old.get(k) for k in args} == args, f"{dst} esiste con argomenti diversi"
        return f"present {dst}"
    assert not os.path.exists(dst), f"{dst} esiste senza C7_shift.json"
    md5_src = {f: md5(f"{src}/{f}") for f in files}; key = int(md5_src["X.parquet"][:8], 16)
    bins = pd.read_parquet(f"{src}/bins.parquet"); r0, c0, nr, nc = area_grid(bins)
    genes = open(f"{src}/genes.tsv").read().split(); T = pd.read_parquet(f"{src}/X.parquet")
    assert int(T.bin.max()) < nr * nc and int(T.gene.max()) < len(genes)
    bin_umi = np.repeat(T.bin.to_numpy().astype(np.int64), T.n.to_numpy()); gene_umi = np.repeat(T.gene.to_numpy().astype(np.int64), T.n.to_numpy())
    f, minfo = build_mask(src, bins, r0, c0, nr, nc, mask, section); din = edge_distance(f)
    out_b, out_g, st = simulate(bin_umi, gene_umi, len(genes), nr, nc, prm, mode, seed, key, f, din, minfo["margin_bins"])
    tmp = f"{dst}.tmp{os.getpid()}"; os.makedirs(tmp)
    for fn in files:
        if fn != "X.parquet": shutil.copyfile(f"{src}/{fn}", f"{tmp}/{fn}")
    write_X(f"{tmp}/X.parquet", out_b, out_g, nr * nc, len(genes))
    md5_after = {fn: md5(f"{src}/{fn}") for fn in files}
    extra = {}
    if mask == "he": extra = dict(image=file_stat(minfo["image"]), tissue_positions_file=file_stat(minfo["tissue_positions"]))
    rec = dict(args, tool="tools/costruzione/C7_shift.py", tool_md5=md5(os.path.abspath(__file__)), dst=dst, area_key=key, seed_c7=SEED_C7,
               position_in_bin="uniform (declared: Ysub keeps only the 2 um bin)", lost_out_of_area="dropped (declared)",
               mask_info=minfo, **extra, files=files, md5_src=md5_src, md5_src_after=md5_after, md5_src_unchanged=md5_after == md5_src,
               md5_dst_X=md5(f"{tmp}/X.parquet"), **st, sec=round(time.time() - t0, 1))
    json.dump(rec, open(f"{tmp}/C7_shift.json", "w"), indent=1, default=float)
    os.rename(tmp, dst)
    return (f"{mode} {dst} umi {st['umi_src']} -> {st['umi_out']} lost {st['share_lost_out_of_area']:.4f} pi>0.01 {st['share_pi_gt_0_01']:.4f} "
            f"bg {st['umi_bg_added']} {rec['sec']} s")

def pishare(out_csv, Ds, srcs):
    """Quota attesa (posizione uniforme nel quadratino) di UMI con pi > 0,01, per area, maschera e D. Nessuna misura M o D."""
    rows = []
    for src in srcs:
        src = os.path.abspath(src); bins = pd.read_parquet(f"{src}/bins.parquet"); r0, c0, nr, nc = area_grid(bins)
        T = pd.read_parquet(f"{src}/X.parquet"); u = np.bincount(T.bin.to_numpy(), weights=T.n.to_numpy().astype(float), minlength=nr * nc)
        sec = section_of(src); md5_x = md5(f"{src}/X.parquet")
        for mk in ("he", "sim"):
            f, info = build_mask(src, bins, r0, c0, nr, nc, mk, "auto"); din = edge_distance(f); m = info["margin_bins"]
            a = (slice(m * SUB, (m + nr) * SUB), slice(m * SUB, (m + nc) * SUB)); fa, da = f[a], din[a]
            glass_b = (~fa).reshape(nr, SUB, nc, SUB).mean(axis=(1, 3)).ravel()
            for D in Ds:
                q = (edge_weight(da, fa, D) > 0.01).reshape(nr, SUB, nc, SUB).mean(axis=(1, 3)).ravel()
                rows.append(dict(src=src, section=sec, area=os.path.basename(src), mask=mk, D=float(D), share_umi_pi_gt_0_01=float((q * u).sum() / u.sum()),
                                 share_bins_pi_gt_0_01=float(q.mean()), share_umi_outside_mask=float((glass_b * u).sum() / u.sum()),
                                 he_tissue_frac_area=info.get("he_tissue_frac_area", np.nan), sr_in_tissue_match=info.get("sr_in_tissue_match_area", np.nan),
                                 affine_maxres_px=info.get("affine_local_maxres_px", np.nan), umi=int(u.sum()), md5_X=md5_x))
        print(src, [round(r["share_umi_pi_gt_0_01"], 4) for r in rows[-2 * len(Ds):]], flush=True)
    pd.DataFrame(rows).to_csv(out_csv, index=False); return out_csv

if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "pishare":
        print(pishare(a[1], [float(v) for v in a[2].split(",")], a[3:])); sys.exit(0)
    ap = argparse.ArgumentParser(prog="C7_shift.py apply"); ap.add_argument("cmd", choices=["apply"]); ap.add_argument("src"); ap.add_argument("dst")
    ap.add_argument("--params", required=True); ap.add_argument("--seed", type=int, required=True); ap.add_argument("--mode", choices=MODES, required=True)
    ap.add_argument("--mask", choices=["he", "sim"], default="he"); ap.add_argument("--section", choices=["auto", "H2", "P2", "none"], default="auto")
    x = ap.parse_args(a)
    print(apply(x.src, x.dst, x.params, x.seed, x.mode, x.mask, x.section), flush=True)
