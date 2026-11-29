"""tools/sonda/C4_sim_geo.py - costruzione 4 (docs/costruzione/REGOLA_C4.md): il simulatore di oggi (Ysub di C3) con la geometria dei nuclei
presa dall'area sorgente dei tipi (l'area successiva dello stesso tessuto in H2, la stessa di Yalt, Ynuc e Ysub).
Bracci:
  Y0  : Ysub rigenerato da questo codice (centri Poisson, nuclei a disco, tipi dalla sorgente; cancello G-ONE: identico bit per bit a C3)
  Ygeo: nuclei veri (StarDist) della sorgente incollati nella griglia dell'area misurata per posizione locale del quadratino, ristretti ai suoi
        quadratini in tissue; centri = baricentri; territorio = quadratino in tissue al baricentro piu' vicino, i quadratini del nucleo restano alla
        sua cellula (geo V di S4); tipo = tipo trasferito di quella cellula (non tipizzata: la tipizzata piu' vicina); sottotipi, densita', pesi
        per anello e semi come Ysub (il pezzo in prova)
  Ypos: come Ygeo ma nucleo = disco di raggio r del banale attorno al baricentro vero (controprova CP-SHAPE: stesse posizioni, forma tonda)
Area virtuale per Ygeo e Ypos: $C4_ROOT/virtual/<braccio>/runs/V/H2_<t>_<k>/ = bins dell'area misurata con le etichette sostituite, tipi
trasferiti della sorgente, X e genes dell'area misurata (letti da S4_sim_arms.run solo per la diagnostica rho_V); S4_sim_arms.run la legge al
posto di V. Uscite in $C4_ROOT/runs/<braccio>/H2_<t>_<k>_k0/ come C3, piu' territory.npy, cell_truth.npz, C4_check.json.
Uso: .venv/bin/python -B tools/sonda/C4_sim_geo.py <W> <bracci,..> [i,..|all] | gates"""
import sys, os, json, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools/sonda"))
import S4_sim_arms as S, S6_sim_types as S6, C1_sim_nuc as C1, C3_sim_sub as C3
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
ROOT = os.environ.get("C4_ROOT", f"{M}/C4_costr"); S.ROOT = ROOT; RES = f"{REPO}/results/costruzione/C4"; VIRT = f"{ROOT}/virtual"; REAL_S3 = S.S3
ARMSC = ("Y0", "Ygeo", "Ypos"); YSUB = f"{C3.ROOT}/runs/Ysub"
S.ARMS["Y0"] = dict(S.ARMS["Y"]); S.ARM_ID["Y0"] = S.ARM_ID["Y"]
for _a in ("Ygeo", "Ypos"): S.ARMS[_a] = dict(geo="V", typ="V", dens="B", prof="B"); S.ARM_ID[_a] = S.ARM_ID["Y"]


def grid_key(b):
    return (b.row - b.row.min()).to_numpy().astype(np.int64) * 100000 + (b.col - b.col.min()).to_numpy().astype(np.int64)


def virtual(arm, i):
    """area virtuale: etichette dei nuclei della sorgente (Ygeo) o dischi di raggio r ai loro baricentri (Ypos) nella griglia dell'area misurata."""
    tissue, k = S.UNITS[i]; tgt = f"{REAL_S3}/runs/V/H2_{tissue}_{k}"; src = f"{REAL_S3}/runs/V/H2_{tissue}_{k % 5 + 1}"
    vd = f"{VIRT}/{arm}/runs/V/H2_{tissue}_{k}"
    if os.path.exists(f"{vd}/virtual.json"): return vd
    os.makedirs(vd, exist_ok=True)
    bt = pd.read_parquet(f"{tgt}/bins.parquet"); bs = pd.read_parquet(f"{src}/bins.parquet"); assert len(bt) == len(bs)
    pos = pd.Series(np.arange(len(bs)), index=grid_key(bs)).reindex(grid_key(bt)).to_numpy(); assert not np.isnan(pos.astype(float)).any(); pos = pos.astype(np.int64)
    assert np.allclose(bt.x_um.to_numpy() - bt.x_um.min(), bs.x_um.to_numpy()[pos] - bs.x_um.min()) and np.allclose(bt.y_um.to_numpy() - bt.y_um.min(), bs.y_um.to_numpy()[pos] - bs.y_um.min())
    it = bt.in_tissue.to_numpy().astype(bool); ls = bs.label.to_numpy().astype(np.int64)[pos]
    if arm == "Ygeo":
        lab = ls.copy(); lab[~it] = 0
    else:
        par = json.load(open(f"{S.PAR}/params_{tissue}.json")); r = float(par["r_um"]); x, y = bt.x_um.to_numpy(), bt.y_um.to_numpy()
        ids, cxy, _ = S.real_cells(x, y, ls); tb = np.flatnonzero(it); dist, own = cKDTree(cxy).query(np.c_[x[tb], y[tb]])
        lab = np.zeros(len(bt), np.int64); lab[tb[dist <= r]] = ids[own[dist <= r]]
    out = bt.copy(); out["label"] = lab; out.to_parquet(f"{vd}/bins.parquet", index=False)
    present = np.unique(lab[lab > 0]); tl = pd.read_parquet(f"{src}/labels_transferred.parquet"); tl[tl.label.isin(present)].to_parquet(f"{vd}/labels_transferred.parquet", index=False)
    np.save(f"{vd}/exp_labels_expanded.npy", np.zeros(len(bt), np.int64))                # profilo vero non usato (prof B)
    for f in ("X.parquet", "genes.tsv", "export.json"):
        if not os.path.exists(f"{vd}/{f}"): os.symlink(f"{tgt}/{f}", f"{vd}/{f}")
    n_src = len(np.unique(bs.label.to_numpy()[bs.label.to_numpy() > 0]))
    json.dump(dict(arm=arm, target=tgt, source=src, n_nuclei=int(len(present)), n_nuclei_source_area=int(n_src), n_nuclear_bins=int((lab > 0).sum())),
              open(f"{vd}/virtual.json", "w"), indent=1)
    return vd


def run_c4(arm, i, k=0):
    tissue, kk = S.UNITS[i]; dst = f"{ROOT}/runs/{arm}/H2_{tissue}_{kk}_k{k}"
    if os.path.exists(f"{dst}/C4_check.json"): return f"present {dst}"
    z = np.load(f"{S.PAR}/params_{tissue}.npz"); types = list(z["types"]); P = z["profiles"]
    w = json.load(open(f"{C1.ROOT}/params/nuc_profile_{tissue}.json"))["w"]
    def bw(x, y, tb, label): return C1.ring_weight(x, y, tb, tb[label[tb] > 0], w)
    sub, dmean = C3.load_sub(i); rng3 = np.random.default_rng([C3.SEED_SUB, 0, i]); rng2 = np.random.default_rng([C3.SEED_SUB, C3.ARMC["Ysub"], i]); st = {}
    def scale(ctype):                                                     # come Ysub di C3
        n = len(ctype); sb = np.zeros(n, np.int64); sc = np.ones(n)
        for j in range(len(types)):
            idx = np.flatnonzero(ctype == j); sj = sub[j]
            if len(idx) == 0: continue
            if sj["K"] > 1: sb[idx] = rng3.choice(sj["K"], size=len(idx), p=sj["props"])
            if np.isnan(sj["dens_t"]): continue
            sc[idx] = sj["dens"][sb[idx]] / dmean
        st["sub"] = sb; st["scale"] = sc; return sc
    def hook(ww, t, nn):
        sj = sub[int(t)]; out = []
        for c, n_ in zip(ww, nn):
            if n_ == 0: continue
            p = sj["prof"][st["sub"][c]] if sj["K"] > 1 else P[t]
            g = rng2.multinomial(int(n_), p / p.sum()); nz = np.flatnonzero(g); out.append(np.repeat(nz, g[nz]))
        return np.concatenate(out).astype(np.int64) if out else np.zeros(0, np.int64)
    keep = {}
    if arm == "Y0":
        cxy, rt, sids, sdir = S6.source("Yalt", i, types); s3 = REAL_S3
        def sim(*a, **kw):
            out = C1.ORIG(*a, **kw, type_source=(cxy, rt), bin_weight=bw, keep_out=keep, cell_profile=hook, cell_scale=scale); return out[:5] + (sids,) + out[6:]
    else:
        sdir = virtual(arm, i); s3 = f"{VIRT}/{arm}"
        def sim(*a, **kw): return C1.ORIG(*a, **kw, bin_weight=bw, keep_out=keep, cell_profile=hook, cell_scale=scale)
    S.simulate = sim; S.S3 = s3
    try: msg = S.run(arm, i, k)
    finally: S.simulate = C1.ORIG; S.S3 = REAL_S3
    b = pd.read_parquet(f"{dst}/bins.parquet"); tb = np.flatnonzero(b.in_tissue.to_numpy()); terr = np.zeros(len(b), np.int64); terr[tb] = keep["cell_tb"]
    np.save(f"{dst}/territory.npy", terr); n = int(terr.max())
    np.savez_compressed(f"{dst}/cell_truth.npz", sub=st["sub"], scale=st["scale"], types=np.array(types))
    json.dump(dict(arm=arm, unit=os.path.basename(dst), geometry_source=sdir, sub_params=f"{C3.PARD}/sub_{i}.json", weights=w, seed_sim=[S.SEED_S4, S.ARM_ID[arm], i, k],
                   seed_sub=[C3.SEED_SUB, 0, i], seed_genes=[C3.SEED_SUB, C3.ARMC["Ysub"], i], n_cells=n), open(f"{dst}/C4_check.json", "w"), indent=1)
    return msg


def _one(a): return run_c4(*a)


def gates():
    """G-ONE: Y0 = Ysub di C3 bit per bit (X, etichette, tipi, territori). G-GEO: Ygeo, nuclei = nuclei della sorgente nei quadratini in tissue
    (stessi quadratini, una cellula per nucleo), tipo delle cellule tipizzate = tipo trasferito della sorgente; Ypos, ogni quadratino di nucleo entro r
    dal baricentro vero della sua cellula; entrambi: territori che coprono il tessuto, nuclei nel proprio territorio, nessun UMI fuori tessuto, UMI
    totali entro 1 % di Y0 (stesso totale atteso)."""
    rows = []
    for i, (t, k) in enumerate(S.UNITS):
        u = f"H2_{t}_{k}_k0"; ys = f"{YSUB}/{u}"; bY = pd.read_parquet(f"{ys}/bins.parquet"); XY = pd.read_parquet(f"{ys}/X.parquet")
        cY = pd.read_parquet(f"{ys}/cells.parquet"); tY = np.load(f"{ys}/territory.npy"); uYt = float(XY.n.sum())
        for arm in ARMSC:
            d = f"{ROOT}/runs/{arm}/{u}"; b = pd.read_parquet(f"{d}/bins.parquet"); X = pd.read_parquet(f"{d}/X.parquet"); cc = pd.read_parquet(f"{d}/cells.parquet")
            terr = np.load(f"{d}/territory.npy"); it = b.in_tissue.to_numpy().astype(bool); lab = b.label.to_numpy()
            umi = np.bincount(X.bin.to_numpy(), weights=X.n.to_numpy().astype(float), minlength=len(b))
            r = dict(arm=arm, unit=u, n_cells=int(terr.max()), umi_out=float(umi[~it].sum()), umi_total_rel_Ysub=float(umi.sum() / uYt - 1),
                     terr_covers=bool((terr[it] > 0).all()), nuc_in_own_terr=bool((lab[lab > 0] == terr[lab > 0]).all()))
            if arm == "Y0":
                r.update(X_equal=bool(X.equals(XY)), labels_equal=bool(np.array_equal(lab, bY.label.to_numpy())), types_equal=bool(cc.equals(cY)), territory_equal=bool(np.array_equal(terr, tY)))
            else:
                vd = f"{VIRT}/{arm}/runs/V/H2_{t}_{k}"; vb = pd.read_parquet(f"{vd}/bins.parquet"); vl = vb.label.to_numpy(); ids = np.unique(vl[vl > 0])
                same = np.array_equal(lab > 0, vl > 0) and np.array_equal(ids[lab[lab > 0] - 1], vl[lab > 0])
                tl = pd.read_parquet(f"{vd}/labels_transferred.parquet").set_index("label").cell_type.reindex(ids).to_numpy()
                types = list(np.load(f"{S.PAR}/params_{t}.npz")["types"]); typed = np.array([isinstance(v, str) and v in types for v in tl])
                r.update(nuclei_equal_virtual=bool(same), types_equal_source=bool(np.array_equal(cc.cell_type.to_numpy()[typed], tl[typed])), n_typed=int(typed.sum()))
                if arm == "Ygeo":
                    tgt_b = pd.read_parquet(f"{REAL_S3}/runs/V/H2_{t}_{k}/bins.parquet"); src_b = pd.read_parquet(f"{REAL_S3}/runs/V/H2_{t}_{k % 5 + 1}/bins.parquet")
                    pos = pd.Series(np.arange(len(src_b)), index=grid_key(src_b)).reindex(grid_key(tgt_b)).to_numpy().astype(np.int64)
                    sl = src_b.label.to_numpy()[pos]; r["virtual_equals_source_in_tissue"] = bool(np.array_equal(vl[it], sl[it]) and (vl[~it] == 0).all())
                else:
                    rr = float(json.load(open(f"{S.PAR}/params_{t}.json"))["r_um"]); x, y = b.x_um.to_numpy(), b.y_um.to_numpy()
                    src_b = pd.read_parquet(f"{REAL_S3}/runs/V/H2_{t}_{k % 5 + 1}/bins.parquet"); tgt_b = pd.read_parquet(f"{REAL_S3}/runs/V/H2_{t}_{k}/bins.parquet")
                    pos = pd.Series(np.arange(len(src_b)), index=grid_key(src_b)).reindex(grid_key(tgt_b)).to_numpy().astype(np.int64)
                    sid, scxy, _ = S.real_cells(x, y, src_b.label.to_numpy()[pos]); cpos = pd.Series(np.arange(len(sid)), index=sid).reindex(vl[vl > 0]).to_numpy().astype(np.int64)
                    dd = np.hypot(x[vl > 0] - scxy[cpos, 0], y[vl > 0] - scxy[cpos, 1]); r["disc_within_r"] = bool((dd <= rr + 1e-9).all())
            rows.append(r)
    G = pd.DataFrame(rows); os.makedirs(RES, exist_ok=True); G.to_csv(f"{RES}/gates_sim.csv", index=False); a = lambda m: G[G.arm.isin(m)]
    common = bool(G.terr_covers.all() and G.nuc_in_own_terr.all() and (G.umi_out == 0).all() and (G.umi_total_rel_Ysub.abs() <= 0.01).all())
    g = {"G-ONE": bool(a(["Y0"])[["X_equal", "labels_equal", "types_equal", "territory_equal"]].all().all()),
         "G-GEO": bool(common and a(["Ygeo", "Ypos"]).nuclei_equal_virtual.all() and a(["Ygeo", "Ypos"]).types_equal_source.all()
                       and a(["Ygeo"]).virtual_equals_source_in_tissue.all() and a(["Ypos"]).disc_within_r.all()),
         "n": {x: int((G.arm == x).sum()) for x in ARMSC}, "umi_total_rel_max": float(G.umi_total_rel_Ysub.abs().max()),
         "n_cells_mean": {x: float(G[G.arm == x].n_cells.mean()) for x in ARMSC}}
    json.dump(g, open(f"{RES}/gates_sim.json", "w"), indent=1); print(json.dumps(g)); return g["G-ONE"] and g["G-GEO"]


if __name__ == "__main__":
    if sys.argv[1] == "gates": sys.exit(0 if gates() else 1)
    W = int(sys.argv[1]); arms = sys.argv[2].split(","); assert all(x in ARMSC for x in arms)
    ii = list(range(10)) if len(sys.argv) < 4 or sys.argv[3] == "all" else [int(v) for v in sys.argv[3].split(",")]
    with Pool(W) as p:
        for r in p.imap_unordered(_one, [(x, i, 0) for x in arms for i in ii]): print(r, flush=True)
