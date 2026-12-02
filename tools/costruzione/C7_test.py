"""tools/costruzione/C7_test.py - batteria del cancello G-CODE (docs/costruzione/REGOLA_C6.md, «Cancelli») per tools/costruzione/C7_shift.py:
una riga PASS/FAIL per asserzione; uscita 0 solo se tutte PASS (per `mutants`: solo se ogni mutante fa fallire almeno un'asserzione).
Parti (seme della batteria SEED_TEST, aree sintetiche generate qui; nessuna misura M-1...M-6 o D):
  fast    T1 nucleo normalizzato e conforme alla regola C-2 (rami, momenti, Kolmogorov-Smirnov, conteggi attesi contro S2_0_common.g_rule
          in doppia precisione), T6 fondo, T7 numeri casuali comuni e riproducibilita' (aree sintetiche a semipiano, in memoria)
  real    T2 identita' con w = 0, sigma = 0 (e sigma = 1e-9), b = 0; T3 nuclei, tipi, territori identici con i parametri di P2; fondo e
          riproducibilita' su due aree vere (polmone CF_run H2_tumour_1_k0, colon CG_run H2_stroma_1_k0), maschera H&E, interfaccia a riga di comando
  edge    T4 bordo sintetico prodotto dal simulatore (semipiano, sorgente nota, C7_shift.py apply --mask sim) e adattatore C2 di S2.0
          (R5_common.prepare_region, likelihood_mask, fit_k2_screened, S2_0_common.region_extra, starts_for, fit_rule come tools/S2.0_edges.py);
          due insiemi di parametri x 4 tessere; criterio sulla mediana delle 4 tessere (come la ricetta: mediana per sezione)
  mutants T5 quattro mutanti (copie modificate di C7_shift.py, sostituzione di un testo esatto presente una volta, come tools/mutate.py):
          ognuno deve far fallire almeno un'asserzione della parte fast
  all     le quattro parti in sottoprocessi
Uso: .venv/bin/python -B tools/costruzione/C7_test.py <fast|real|edge|mutants|all> [--lib C7_shift.py] [--log DIR] [--workers N]"""
import os, sys, json, glob, time, hashlib, argparse, subprocess, importlib.util, shutil
import numpy as np, pandas as pd
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"; HERE = os.path.dirname(os.path.abspath(__file__))
SEED_TEST = 20261206; Z = 5.0
P2 = dict(sigma_in=0.7, sigma_e=4.72, D=8.94, w=0.040, ell=24.73, b=0.197)          # REGOLA_C6, «Fatti» 3 (S2.0, P2)
SET2 = dict(P2, w=0.10, ell=40.0)                                                    # secondo insieme del compito
ZERO = dict(sigma_in=0.0, sigma_e=0.0, D=8.94, w=0.0, ell=24.73, b=0.0)
TINY = dict(ZERO, sigma_in=1e-9, sigma_e=1e-9)
REAL = {"lung": f"{M}/CF_run/runs/Ysub/H2_tumour_1_k0", "colon": f"{M}/CG_run/runs/Ysub/H2_stroma_1_k0"}
MUTANTS = {"kernel_not_normalised": ("i_n = np.flatnonzero(~tail & ~wide)", "i_n = np.flatnonzero(~wide)"),
           "tail_ignored": ('tail = ub < prm["w"]', "tail = ub < 0.0"),
           "background_uniform_genes": ("p_bg = prof / prof.sum()", "p_bg = np.full(len(prof), 1.0 / len(prof))"),
           "edge_weight_inverted": ("np.exp(np.maximum(-din / D, -60.0))", "1.0 - np.exp(np.maximum(-din / D, -60.0))")}
RES = []

def check(tid, ok, detail):
    ok = bool(ok); RES.append(dict(id=tid, ok=ok, detail=detail)); print(f"{'PASS' if ok else 'FAIL'} {tid} {detail}", flush=True); return ok

def load_lib(path):
    sp_ = importlib.util.spec_from_file_location("C7_shift", path); m = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(m); return m

def zs(obs, exp, se): return abs(obs - exp) / se if se > 0 else (0.0 if obs == exp else np.inf)

def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()

# ------------------------------------------------------------------ aree sintetiche a semipiano (tessuto a sinistra di edge_col)
def synth_bins(nr, nc, edge_col, r0=1000, c0=1000):
    rr, cc = np.divmod(np.arange(nr * nc), nc)
    return pd.DataFrame(dict(bin_id=np.arange(nr * nc), row=rr + r0, col=cc + c0, x_um=cc * 2.0 + 1.0, y_um=rr * 2.0 + 1.0, in_tissue=cc < edge_col,
                             label=np.zeros(nr * nc, np.int64), in_reg=np.ones(nr * nc, bool)))

def synth_umis(bins, rho, prof, rng):
    n = np.where(bins.in_tissue.to_numpy(), rng.poisson(rho, len(bins)), 0); bu = np.repeat(np.arange(len(bins)), n)
    cdf = np.cumsum(prof) / np.sum(prof); gu = np.searchsorted(cdf, rng.random(len(bu)), side="right").astype(np.int64)
    return bu.astype(np.int64), gu

def din_halfplane(nc, edge_col, D):
    """pi medio per colonna di quadratini, calcolato qui in modo indipendente: din del sottopixel j = (4 edge_col - j) * 0,5 um."""
    j = np.arange(nc * 4); din = (4 * edge_col - j) * 0.5; p = np.where(j < 4 * edge_col, np.exp(-din / D), 0.0)
    return p.reshape(nc, 4).mean(axis=1)

def counts(b, g, n_bins, n_genes):
    import scipy.sparse as sp
    X = sp.csr_matrix((np.ones(len(b), np.int64), (b, g)), shape=(n_bins, n_genes)); X.sum_duplicates(); return X

# ------------------------------------------------------------------ fast
def part_fast(C7):
    os.environ["S20_F64"] = "1"; sys.path.insert(0, f"{REPO}/tools")
    import R5_common as R, S2_0_common as S
    from scipy import stats
    rng = np.random.default_rng([SEED_TEST, 1])
    # T1: area 300 x 300 quadratini, bordo alla colonna 150, 20 UMI per quadratino di tessuto, SET2
    nr = nc = 300; ec = 150; bins = synth_bins(nr, nc, ec); r0, c0 = 1000, 1000
    bu, gu = synth_umis(bins, 20.0, np.ones(2), rng); N = len(bu)
    f, info = C7.mask_sim(bins, r0, c0, nr, nc); din = C7.edge_distance(f); off = info["margin_bins"]; prm = C7.load_params(SET2)
    dg = {}; ob, og, st = C7.simulate(bu, gu, 2, nr, nc, prm, "shift", 7, 1, f, din, off, diag=dg)
    bc = st["branch_counts"]; ntot = bc["tail"] + bc["wide"] + bc["narrow"]
    check("T1.1_branches_sum_to_N", ntot == N and len(dg["src"]) == N and np.array_equal(np.sort(dg["src"]), np.arange(N)),
          f"tail+wide+narrow={ntot} N={N} (each UMI exactly once)")
    check("T1.2_umi_conserved", st["umi_out"] + st["umi_lost_out_of_area"] == N and len(ob) == st["umi_out"],
          f"out {st['umi_out']} + lost {st['umi_lost_out_of_area']} = {st['umi_out'] + st['umi_lost_out_of_area']} vs N {N}")
    w = prm["w"]; z = zs(bc["tail"] / N, w, np.sqrt(w * (1 - w) / N))
    check("T1.3_tail_fraction", z < Z, f"tail {bc['tail'] / N:.5f} vs w {w} z={z:.2f}")
    pbar = din_halfplane(nc, ec, prm["D"])[bu % nc]; pw = (1 - w) * pbar; ew, sw = pw.sum(), np.sqrt((pw * (1 - pw)).sum())
    z = zs(bc["wide"], ew, sw); check("T1.4_wide_fraction_vs_edge_weight", z < Z, f"wide {bc['wide']} vs expected {ew:.0f} (independent pi) z={z:.2f}")
    deep = (bu % nc) < ec - 50; nd = int(deep.sum()); wide_deep = int(np.isin(dg["src"][dg["branch"] == 1], np.flatnonzero(deep)).sum())
    check("T1.5_no_wide_deep_inside", wide_deep <= max(5, 5 * np.sqrt(nd * (1 - w) * np.exp(-100 / prm["D"]))), f"wide UMIs >= 100 um from edge {wide_deep} of {nd}")
    t = dg["branch"] == 0; r = np.hypot(dg["dy"][t], dg["dx"][t]); ell = prm["ell"]; nt = int(t.sum())
    if nt > 10:
        z1 = zs(r.mean(), 2 * ell, np.sqrt(2) * ell / np.sqrt(nt)); z2 = zs((r ** 2).mean(), 6 * ell ** 2, np.sqrt(84) * ell ** 2 / np.sqrt(nt))
        ks = stats.kstest(r, "gamma", args=(2, 0, ell)).pvalue; th = np.arctan2(dg["dy"][t], dg["dx"][t]); z3 = max(zs(np.cos(th).mean(), 0, np.sqrt(0.5 / nt)), zs(np.sin(th).mean(), 0, np.sqrt(0.5 / nt)))
    else:
        z1 = z2 = z3 = np.inf; ks = 0.0
    check("T1.6_tail_radius_gamma2", z1 < Z and z2 < Z and ks > 1e-4, f"n={nt} mean r {r.mean() if nt else float('nan'):.3f} vs {2 * ell} z={z1:.2f}; E r2 z={z2:.2f}; KS p={ks:.3g}")
    check("T1.7_tail_angle_uniform", z3 < Z, f"max z of mean cos/sin {z3:.2f}")
    for k_, nm, s_ in ((1, "wide", prm["sigma_e"]), (2, "narrow", prm["sigma_in"])):
        m_ = dg["branch"] == k_; n_ = int(m_.sum()); v = np.r_[dg["dy"][m_], dg["dx"][m_]]
        zv = zs(v.var(), s_ ** 2, s_ ** 2 * np.sqrt(2 / max(len(v), 1))) if n_ > 10 else np.inf
        ksn = stats.kstest(v / s_, "norm").pvalue if n_ > 10 else 0.0
        check(f"T1.8_gauss_{nm}", zv < Z and ksn > 1e-4, f"n={n_} var {v.var() if n_ else float('nan'):.4f} vs {s_ ** 2:.4f} z={zv:.2f} KS p={ksn:.3g}")
    # T1.9: conteggi attesi del modello in avanti di S2.0 (regola C2, scarto 0, doppia precisione) contro il simulatore, 200 UMI per quadratino
    nr2 = nc2 = 200; ec2 = 100; b2 = synth_bins(nr2, nc2, ec2); rho2 = 200.0; bu2, gu2 = synth_umis(b2, rho2, np.ones(1), np.random.default_rng([SEED_TEST, 2]))
    f2, i2 = C7.mask_sim(b2, 1000, 1000, nr2, nc2); d2 = C7.edge_distance(f2)
    ob2, _, st2 = C7.simulate(bu2, gu2, 1, nr2, nc2, prm, "shift", 3, 2, f2, d2, i2["margin_bins"])
    y = np.bincount(ob2, minlength=nr2 * nc2).reshape(nr2, nc2).astype(float)
    fs = np.kron(b2.in_tissue.to_numpy().reshape(nr2, nc2).astype(float), np.ones((4, 4))); ps = R.pad_shape(fs.shape, 900); kr, kc = R.freq_grid(ps)
    Pm = dict(pshape=ps, rho=np.full((nr2, nc2), rho2), kr=kr, kc=kc, region_bins=(nr2, nc2)); Xm = S.region_extra(Pm, fs); Pm["Tft"] = np.fft.rfft2(Xm["T"].astype(np.float64))
    g = S.g_rule("C2", dict(prm, dr=0.0, dc=0.0), Pm, Xm); ok = g > 1.0; x2 = float((((y - g) ** 2) / g)[ok].sum()); dof = int(ok.sum())
    check("T1.9_counts_match_S2.0_C2_forward_model", abs(x2 / dof - 1) < Z * np.sqrt(2 / dof), f"Pearson X2/dof {x2 / dof:.4f} (dof {dof}, tol {Z * np.sqrt(2 / dof):.4f})")
    col = np.arange(nc2) - ec2
    for lo, hi in ((0, 5), (5, 25), (25, 50)):
        m_ = (col >= lo) & (col < hi); so, se_ = y[:, m_].sum(), g[:, m_].sum(); z = zs(so, se_, np.sqrt(se_))
        check(f"T1.10_glass_band_{2 * lo}_{2 * hi}um", z < Z, f"sim {so:.0f} vs model {se_:.1f} z={z:.2f}")
    # T6: fondo su un'area con 400 geni (profilo di Zipf), 300 x 300 quadratini
    G6 = 400; prof6 = 1.0 / np.arange(1, G6 + 1); b6 = synth_bins(300, 300, 300); bu6, gu6 = synth_umis(b6, 5.0, prof6, np.random.default_rng([SEED_TEST, 6]))
    f6, i6 = C7.mask_sim(b6, 1000, 1000, 300, 300); d6 = C7.edge_distance(f6); nb6 = 300 * 300; pr6 = C7.load_params(P2)
    X0 = counts(bu6, gu6, nb6, G6)
    out = {}
    for md in ("bg", "shift", "shift_bg"):
        ob6, og6, s6 = C7.simulate(bu6, gu6, G6, 300, 300, pr6, md, 11, 6, f6, d6, i6["margin_bins"]); out[md] = (counts(ob6, og6, nb6, G6), s6)
    A = (out["bg"][0] - X0).tocoo(); sbg = out["bg"][1]
    check("T6.1_bg_only_adds", A.data.min() >= 0 and int(A.data.sum()) == sbg["umi_bg_added"] and out["bg"][1]["umi_out"] == len(bu6) + sbg["umi_bg_added"],
          f"added {int(A.data.sum())} = reported {sbg['umi_bg_added']}; min diff {A.data.min()}")
    per_bin = np.asarray((out["bg"][0] - X0).sum(axis=1)).ravel(); z = zs(per_bin.mean(), pr6["b"], np.sqrt(pr6["b"] / nb6))
    disp = per_bin.var(ddof=1) / per_bin.mean(); zd = zs(disp, 1.0, np.sqrt(2 / (nb6 - 1)))
    check("T6.2_bg_poisson_b_per_bin", z < Z and zd < Z, f"mean {per_bin.mean():.4f} vs b {pr6['b']} z={z:.2f}; dispersion {disp:.4f} z={zd:.2f}")
    pg = np.asarray((out["bg"][0] - X0).sum(axis=0)).ravel(); p_area = np.bincount(gu6, minlength=G6) / len(gu6); e = pg.sum() * p_area
    big = e >= 5; rest = [pg[~big].sum()] if (~big).any() else []; obs = np.r_[pg[big], rest]; ex = np.r_[e[big], [e[~big].sum()] if (~big).any() else []]; x2g = float(((obs - ex) ** 2 / ex).sum()); dg_ = len(obs) - 1
    check("T6.3_bg_genes_from_area_profile", abs(x2g / dg_ - 1) < Z * np.sqrt(2 / dg_), f"X2/dof {x2g / dg_:.3f} (dof {dg_})")
    D1 = (out["shift_bg"][0] - out["shift"][0]); check("T6.4_bg_stream_separate", (D1 != A.tocsr()).nnz == 0 and out["shift"][1]["u_md5"] == out["shift_bg"][1]["u_md5"],
          "Ysf - shift == Ybg - Ysub for every (bin, gene); same shift uniforms")
    # T7: numeri casuali comuni e riproducibilita' (area di T1)
    half = C7.load_params(dict(SET2, w=SET2["w"] / 2)); tr = C7.load_params(dict(sigma_in=0.7, sigma_e=6.0, D=20.0, w=0.07, ell=35.0, b=0.1))
    dh = {}; C7.simulate(bu, gu, 2, nr, nc, half, "shift", 7, 1, f, din, off, diag=dh); dt = {}; C7.simulate(bu, gu, 2, nr, nc, tr, "shift", 7, 1, f, din, off, diag=dt)
    def by_src(d): o = np.argsort(d["src"]); return d["r2"][o], d["c2"][o], d["ub"][o]
    ra, ca, ua = by_src(dg); rh, ch, _ = by_src(dh); same = (ra == rh) & (ca == ch); both = (ua >= SET2["w"]) | (ua < SET2["w"] / 2)
    check("T7.1_common_random_numbers", dg["u_md5"] == dh["u_md5"] == dt["u_md5"] and bool(same[both].all()),
          f"same uniforms for 3 parameter sets; destinations equal for all {int(both.sum())} UMIs not in [w/2, w); differing {int((~same).sum())} (all in [w/2, w): {bool((~same <= ~both).all())})")
    ob_r, og_r, _ = C7.simulate(bu, gu, 2, nr, nc, prm, "shift_bg", 7, 1, f, din, off); ob_s, og_s, _ = C7.simulate(bu, gu, 2, nr, nc, prm, "shift_bg", 7, 1, f, din, off)
    ob_o, og_o, _ = C7.simulate(bu, gu, 2, nr, nc, prm, "shift_bg", 8, 1, f, din, off)
    check("T7.2_reproducible_same_seed", np.array_equal(ob_r, ob_s) and np.array_equal(og_r, og_s), "seed 7 twice: identical UMI lists")
    check("T7.3_other_seed_differs", not (len(ob_r) == len(ob_o) and np.array_equal(ob_r, ob_o)), "seed 8 differs from seed 7")

# ------------------------------------------------------------------ real
def cli(lib, src, dst, prm_path, seed, mode, *extra):
    r = subprocess.run([sys.executable, "-B", lib, "apply", src, dst, "--params", prm_path, "--seed", str(seed), "--mode", mode, *extra], capture_output=True, text=True)
    return r.returncode, (r.stdout + r.stderr).strip()[-400:]

def part_real(C7, lib, log):
    base = f"{log}/real"; os.makedirs(f"{base}/params", exist_ok=True); pp = {}
    for nm, p in (("zero", ZERO), ("tiny", TINY), ("P2", P2)):
        pp[nm] = f"{base}/params/{nm}.json"; json.dump(p, open(pp[nm], "w"))
    for t, src in REAL.items():
        files = C7.sim_files(src); m0 = {f: md5(f"{src}/{f}") for f in files}; X0 = pd.read_parquet(f"{src}/X.parquet")
        chain = [f for f in os.listdir(src) if f.startswith(C7.CHAIN_PREFIX)]
        def run_(tag, prm, seed, mode, *extra):
            d = f"{base}/{t}_{tag}"; shutil.rmtree(d, ignore_errors=True); rc, msg = cli(lib, src, d, pp[prm], seed, mode, *extra); return d, rc, msg
        d, rc, msg = run_("zero", "zero", 1, "shift_bg")
        eq = {f: rc == 0 and md5(f"{d}/{f}") == m0[f] for f in files}
        check(f"T2.1_{t}_identity_all_files_bitwise", rc == 0 and all(eq.values()), f"{sum(eq.values())}/{len(files)} files md5-identical ({msg[:120]})")
        Xz = pd.read_parquet(f"{d}/X.parquet") if rc == 0 else None
        check(f"T2.2_{t}_identity_X_content", Xz is not None and Xz.equals(X0), f"rows {len(X0)}")
        d, rc, msg = run_("tiny", "tiny", 1, "shift_bg"); Xt = pd.read_parquet(f"{d}/X.parquet") if rc == 0 else None
        check(f"T2.3_{t}_sigma_1e-9_X_identical", Xt is not None and Xt.equals(X0), f"sigma_in = sigma_e = 1e-9 um, w = 0, b = 0 ({msg[:100]})")
        d, rc, msg = run_("P2", "P2", 1, "shift_bg"); j = json.load(open(f"{d}/C7_shift.json")) if rc == 0 else {}
        same = {f: rc == 0 and md5(f"{d}/{f}") == m0[f] for f in files if f != "X.parquet"}
        check(f"T3.1_{t}_nuclei_types_territories_identical", rc == 0 and all(same.values()), f"{sum(same.values())}/{len(same)} non-X files md5-identical (bins/labels, cells/types, territory, truth)")
        dst_files = sorted(os.listdir(d)) if rc == 0 else []
        check(f"T3.2_{t}_file_set", dst_files == sorted(files + ["C7_shift.json"]) and not any(f.startswith(C7.CHAIN_PREFIX) for f in dst_files),
              f"{len(dst_files)} files, no chain files (source has {len(chain)} chain files)")
        XP = pd.read_parquet(f"{d}/X.parquet") if rc == 0 else X0; tot = int(XP.n.sum())
        check(f"T3.3_{t}_X_changed_and_conserved", rc == 0 and not XP.equals(X0) and tot == j["umi_out"] == j["umi_src"] - j["umi_lost_out_of_area"] + j["umi_bg_added"]
              and j["umi_src"] == int(X0.n.sum()) and j["md5_src_unchanged"], f"umi {j.get('umi_src')} - lost {j.get('umi_lost_out_of_area')} + bg {j.get('umi_bg_added')} = {tot}; pi>0.01 {j.get('share_pi_gt_0_01', float('nan')):.4f}")
        d2, rc2, _ = run_("P2rep", "P2", 1, "shift_bg")
        check(f"T3.4_{t}_reproducible_cli", rc2 == 0 and md5(f"{d2}/X.parquet") == md5(f"{d}/X.parquet"), "same seed, same X.parquet md5")
        d3, rc3, _ = run_("bg", "P2", 1, "bg"); d4, rc4, _ = run_("shift", "P2", 1, "shift")
        if rc3 == 0 and rc4 == 0:
            import scipy.sparse as sp
            nb = len(pd.read_parquet(f"{src}/bins.parquet")); G = len(open(f"{src}/genes.tsv").read().split())
            mat = lambda T: sp.csr_matrix((T.n.to_numpy(), (T.bin.to_numpy(), T.gene.to_numpy())), shape=(nb, G))
            A = mat(pd.read_parquet(f"{d3}/X.parquet")) - mat(X0); B_ = mat(XP) - mat(pd.read_parquet(f"{d4}/X.parquet")); jb = json.load(open(f"{d3}/C7_shift.json"))
            ok = A.min() >= 0 and int(A.sum()) == jb["umi_bg_added"] and (A != B_).nnz == 0
            check(f"T3.5_{t}_bg_additive_and_stream_separate", ok, f"Ybg - Ysub >= 0, sum {int(A.sum())} = {jb['umi_bg_added']}; Ysf - shift == Ybg - Ysub")
        else:
            check(f"T3.5_{t}_bg_additive_and_stream_separate", False, f"cli rc {rc3} {rc4}")
        rc5, msg5 = cli(lib, src, d, pp["zero"], 1, "shift_bg")
        check(f"T3.6_{t}_refuses_mismatched_rerun", rc5 != 0, "existing dst with other params is refused")
        rc6, _ = cli(lib, src, f"{M}/CF_run/runs/Ysub/should_not_exist", pp["P2"], 1, "shift")
        check(f"T3.7_{t}_refuses_frozen_dst", rc6 != 0 and not os.path.exists(f"{M}/CF_run/runs/Ysub/should_not_exist"), "dst under CF_run refused")
        m1 = {f: md5(f"{src}/{f}") for f in files}
        check(f"T3.8_{t}_source_md5_unchanged", m1 == m0 and [f for f in os.listdir(src) if f.startswith(C7.CHAIN_PREFIX)] == chain, f"{len(files)} files")

# ------------------------------------------------------------------ edge
EDGE_N, EDGE_NR, EDGE_EC, EDGE_RHO = 4, 300, 150, 20.0
def write_synth_src(C7, d, k):
    os.makedirs(d, exist_ok=True); bins = synth_bins(EDGE_NR, EDGE_NR, EDGE_EC); rng = np.random.default_rng([SEED_TEST, 4, k])
    bu, gu = synth_umis(bins, EDGE_RHO, np.ones(2), rng); C7.write_X(f"{d}/X.parquet", bu, gu, len(bins), 2); bins.to_parquet(f"{d}/bins.parquet", index=False)
    open(f"{d}/genes.tsv", "w").write("g0\ng1\n"); pd.DataFrame({"label": [1], "cell_type": ["synthetic"]}).to_parquet(f"{d}/cells.parquet", index=False)
    pd.DataFrame({"label": [1], "src_real_label": [0]}).to_parquet(f"{d}/cells_src.parquet", index=False)
    np.savez_compressed(f"{d}/cell_truth.npz", sub=np.array([-1]), scale=np.array([1.0]), types=np.array(["synthetic"]))
    np.save(f"{d}/territory.npy", np.zeros(len(bins), np.int64))
    json.dump(dict(src="synthetic half-plane", rho=EDGE_RHO, edge_col=EDGE_EC, seed=[SEED_TEST, 4, k]), open(f"{d}/export.json", "w"))
    json.dump(dict(synthetic=True), open(f"{d}/S4_check.json", "w")); return d

def fit_edge(dst):
    sys.path.insert(0, f"{REPO}/tools"); import R5_common as R, S2_0_common as S
    t0 = time.time(); bins = pd.read_parquet(f"{dst}/bins.parquet"); T = pd.read_parquet(f"{dst}/X.parquet"); nr = nc = EDGE_NR
    y = np.bincount(T.bin.to_numpy(), weights=T.n.to_numpy().astype(float), minlength=nr * nc).reshape(nr, nc)
    f = np.kron(bins.in_tissue.to_numpy().reshape(nr, nc).astype(float), np.ones((R.SUB, R.SUB)))
    rows, cols = np.indices(y.shape); rows = rows + int(bins.row.min()); cols = cols + int(bins.col.min())
    tile = (slice(75, 225), slice(75, 225))                                   # TB, MB di tools/S2.0_edges.py
    P = R.prepare_region(y, f, rows, cols); X = S.region_extra(P, f); sel = R.likelihood_mask(P["occ"], P["dist"], tile)
    k2, _ = R.fit_k2_screened(P["Tft"], P["kr"], P["kc"], P["pshape"], P["region_bins"], y, P["c"], sel, None)
    fit = S.fit_rule("C2", P, X, y, sel, S.starts_for("C2", k2, None))
    return dict(dst=dst, K2={k: k2.get(k) for k in ("sigma", "w", "ell", "dr", "dc", "b")}, **{k: fit[k] for k in ("sigma_e", "D", "w", "ell", "dr", "dc", "a", "b", "nll", "n_bins", "nfev")},
                sec=round(time.time() - t0, 1))

def part_edge(C7, lib, log, workers):
    from multiprocessing import Pool
    base = f"{log}/edge"; os.makedirs(f"{base}/params", exist_ok=True); sets = {"P2": P2, "SET2": SET2}; jobs = []
    for k in range(EDGE_N):
        s = f"{base}/src_{k}"
        if not os.path.exists(f"{s}/S4_check.json"): write_synth_src(C7, s, k)
    for nm, p in sets.items():
        pp = f"{base}/params/{nm}.json"; json.dump(p, open(pp, "w"))
        for k in range(EDGE_N):
            d = f"{base}/dst_{nm}_{k}"
            if not os.path.exists(f"{d}/C7_shift.json"):
                rc, msg = cli(lib, f"{base}/src_{k}", d, pp, 100 + k, "shift_bg", "--mask", "sim", "--section", "none")
                if rc != 0: check(f"T4.0_apply_{nm}_{k}", False, msg); return
            jobs.append(d)
    with Pool(workers) as pool: fits = pool.map(fit_edge, jobs)
    json.dump(fits, open(f"{base}/edge_fits.json", "w"), indent=1, default=float); pd.DataFrame([{k: v for k, v in r.items() if k != "K2"} for r in fits]).to_csv(f"{base}/edge_fits.csv", index=False)
    for nm, p in sets.items():
        F = pd.DataFrame([r for r in fits if f"dst_{nm}_" in r["dst"]]); med = F[["w", "ell", "sigma_e", "D", "b"]].median()
        dets = "; ".join(f"t{i}: w {r.w:.4f} ell {r.ell:.2f} se {r.sigma_e:.3f} D {r.D:.2f} b {r.b:.3f}" for i, r in F.iterrows())
        check(f"T4.1_{nm}_w_within_0.01", abs(med.w - p["w"]) <= 0.01, f"median w {med.w:.4f} vs {p['w']} ({dets})")
        check(f"T4.2_{nm}_ell_within_10pct", abs(med.ell / p["ell"] - 1) <= 0.10, f"median ell {med.ell:.2f} vs {p['ell']} ({100 * (med.ell / p['ell'] - 1):+.1f} %)")
        check(f"T4.3_{nm}_sigma_e_within_10pct", abs(med.sigma_e / p["sigma_e"] - 1) <= 0.10, f"median sigma_e {med.sigma_e:.3f} vs {p['sigma_e']} ({100 * (med.sigma_e / p['sigma_e'] - 1):+.1f} %); "
              f"D {med.D:.2f} vs {p['D']}, b {med.b:.3f} vs {p['b']} (reported, no gate)")

# ------------------------------------------------------------------ mutants
def part_mutants(lib, log, workers):
    base = f"{log}/mutants"; os.makedirs(base, exist_ok=True); src = open(lib).read(); procs = {}
    for nm, (old, new) in MUTANTS.items():
        n = src.count(old)
        if n != 1: check(f"T5_{nm}_applied", False, f"text found {n} times"); continue
        d = f"{base}/{nm}"; os.makedirs(d, exist_ok=True); open(f"{d}/C7_shift.py", "w").write(src.replace(old, new, 1))
        while sum(p.poll() is None for p in procs.values()) >= workers: time.sleep(2)
        procs[nm] = subprocess.Popen([sys.executable, "-B", os.path.abspath(__file__), "fast", "--lib", f"{d}/C7_shift.py", "--log", d],
                                     stdout=open(f"{d}/fast.log", "w"), stderr=subprocess.STDOUT)
    for nm, p in procs.items():
        p.wait(); L = open(f"{base}/{nm}/fast.log").read().splitlines(); fails = [l.split()[1] for l in L if l.startswith("FAIL")]
        check(f"T5_{nm}_detected", len(fails) >= 1, f"{len(fails)} failing assertions: {', '.join(fails[:6])}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("part", choices=["fast", "real", "edge", "mutants", "all"])
    ap.add_argument("--lib", default=f"{HERE}/C7_shift.py"); ap.add_argument("--log", default=f"{M}/C7_run/gcode"); ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(); lib = os.path.abspath(a.lib); os.makedirs(a.log, exist_ok=True); t0 = time.time()
    if a.part == "all":
        rc = 0
        for p_ in ("fast", "real", "edge", "mutants"):
            r = subprocess.run([sys.executable, "-B", os.path.abspath(__file__), p_, "--lib", lib, "--log", a.log, "--workers", str(a.workers)], capture_output=True, text=True)
            sys.stdout.write(r.stdout); sys.stdout.flush(); rc |= r.returncode
            if r.returncode != 0 and r.stderr: print(r.stderr[-2000:])
        print(f"ALL {'PASS' if rc == 0 else 'FAIL'} {time.time() - t0:.0f} s"); sys.exit(rc)
    C7 = load_lib(lib)
    try:
        if a.part == "fast": part_fast(C7)
        elif a.part == "real": part_real(C7, lib, a.log)
        elif a.part == "edge": part_edge(C7, lib, a.log, a.workers)
        else: part_mutants(lib, a.log, a.workers)
    except Exception:
        import traceback; check(f"{a.part}_no_exception", False, traceback.format_exc().replace("\n", " | ")[-800:])
    n_f = sum(not r["ok"] for r in RES)
    json.dump(dict(part=a.part, lib=lib, lib_md5=md5(lib), n=len(RES), n_fail=n_f, sec=round(time.time() - t0, 1), results=RES),
              open(f"{a.log}/C7_test_{a.part}.json", "w"), indent=1)
    print(f"{a.part}: {len(RES) - n_f}/{len(RES)} PASS {time.time() - t0:.0f} s", flush=True); sys.exit(1 if n_f else 0)
