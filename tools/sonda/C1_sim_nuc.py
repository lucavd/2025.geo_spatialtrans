"""tools/sonda/C1_sim_nuc.py - costruzione 1 (docs/costruzione/REGOLA_C1.md): il simulatore di oggi (Yalt di S6: banale B con i tipi
dall'area successiva dello stesso tessuto in H2) con gli UMI addensati intorno ai nuclei. Peso di ogni quadratino in tissue = w(anello della
distanza dal quadratino di nucleo piu' vicino), w dal profilo di tools/sonda/C1_params.py (tarato su H2); n per cellula ~ Poisson(rho x somma
dei pesi del territorio / peso medio), ogni UMI in un quadratino del territorio con probabilita' proporzionale al peso
(argomento bin_weight di S4_sim_arms.simulate). Bracci:
  Yone : pesi tutti 1 per lo stesso codice (cancello G-ONE: rigenera Yalt di S6 bit per bit)
  Ynuc : distanza dai nuclei del simulato (il pezzo in prova)
  Yrand: distanza dai nuclei di un secondo disegno indipendente del banale, seme default_rng([20261130, i]) (controprova CP-RAND:
         stessi pesi e stessa eterogeneita', non allineata ai nuclei)
Seme della simulazione = seme di Y in S4 e di Yalt in S6. Uscite in $C1_ROOT/runs/<braccio>/H2_<tessuto>_<k>_k0/ come S6, piu'
territory.npy (cellula 1..n di ogni quadratino, 0 fuori tessuto: verita' per A5) e C1_check.json. Cancelli: `gates`.
Uso: .venv/bin/python -B tools/sonda/C1_sim_nuc.py <W> <bracci,..> [i,..|all] | gates"""
import sys, os, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from multiprocessing import Pool
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools/sonda"))
import S4_sim_arms as S, S6_sim_types as S6
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
ROOT = os.environ.get("C1_ROOT", f"{M}/C1_costr"); S.ROOT = ROOT; SEED_RAND = 20261130
EDGES = [0.1, 2.9, 4.5, 6.5, 10.0]; ARMSC = ("Yone", "Ynuc", "Yrand"); ORIG = S6.S._simulate_orig
for _a in ARMSC: S.ARMS[_a] = dict(S.ARMS["Y"]); S.ARM_ID[_a] = S.ARM_ID["Y"]
RES = f"{REPO}/results/costruzione/C1"


def ring_weight(x, y, tb, nuc_bins, w):
    dist, _ = cKDTree(np.c_[x[nuc_bins], y[nuc_bins]]).query(np.c_[x[tb], y[tb]]); return np.asarray(w, float)[np.digitize(dist, EDGES, right=True)]


def pseudo_nuclei(x, y, tb, par, rng):
    """quadratini di nucleo di un disegno indipendente del banale (stesso codice della geometria B di S4_sim_arms.simulate)."""
    N = int(rng.poisson(par["lambda_um2"] * 4.0 * len(tb))); pick = rng.integers(0, len(tb), N)
    cx = x[tb[pick]] + rng.uniform(-1, 1, N); cy = y[tb[pick]] + rng.uniform(-1, 1, N)
    dist, _ = cKDTree(np.c_[cx, cy]).query(np.c_[x[tb], y[tb]]); return tb[dist <= par["r_um"]]


def run_c1(arm, i, k=0):
    tissue, kk = S.UNITS[i]; dst = f"{ROOT}/runs/{arm}/H2_{tissue}_{kk}_k{k}"
    if os.path.exists(f"{dst}/C1_check.json"): return f"present {dst}"
    types = list(np.load(f"{S.PAR}/params_{tissue}.npz")["types"]); cxy, rt, sids, sdir = S6.source("Yalt", i, types)
    w = json.load(open(f"{ROOT}/params/nuc_profile_{tissue}.json"))["w"]; par = json.load(open(f"{S.PAR}/params_{tissue}.json")); info = {}
    def bw(x, y, tb, label):
        if arm == "Yone": return np.ones(len(tb))
        nb = tb[label[tb] > 0] if arm == "Ynuc" else pseudo_nuclei(x, y, tb, par, np.random.default_rng([SEED_RAND, i]))
        info["n_weight_nuc_bins"] = int(len(nb)); return ring_weight(x, y, tb, nb, w)
    keep = {}
    def sim(*a, **kw):
        out = ORIG(*a, **kw, type_source=(cxy, rt), bin_weight=bw, keep_out=keep); return out[:5] + (sids,) + out[6:]
    S.simulate = sim
    try: msg = S.run(arm, i, k)
    finally: S.simulate = ORIG
    b = pd.read_parquet(f"{dst}/bins.parquet"); tb = np.flatnonzero(b.in_tissue.to_numpy()); terr = np.zeros(len(b), np.int64); terr[tb] = keep["cell_tb"]
    np.save(f"{dst}/territory.npy", terr)
    json.dump(dict(arm=arm, unit=os.path.basename(dst), type_source=sdir, weights=w, edges_um=EDGES, seed_sim=[S.SEED_S4, S.ARM_ID[arm], i, k],
                   seed_rand=[SEED_RAND, i] if arm == "Yrand" else None, w_mean_tissue=float(keep["w_tb"].mean()), **info), open(f"{dst}/C1_check.json", "w"), indent=1)
    return msg


def _one(a): return run_c1(*a)


def gates():
    """G-ONE, G-ID, G-RHO, G-PROF, G-TERR (docs/costruzione/REGOLA_C1.md)."""
    rows = []; Y6 = f"{M}/S6_sonda/runs/Yalt"
    for i, (t, k) in enumerate(S.UNITS):
        u = f"H2_{t}_{k}_k0"; ya = f"{Y6}/{u}"; bY = pd.read_parquet(f"{ya}/bins.parquet"); XY = pd.read_parquet(f"{ya}/X.parquet"); cY = pd.read_parquet(f"{ya}/cells.parquet")
        rho = json.load(open(f"{S.PAR}/params_{t}.json"))["rho_per_bin"]; w = np.asarray(json.load(open(f"{ROOT}/params/nuc_profile_{t}.json"))["w"])
        for arm in ARMSC:
            d = f"{ROOT}/runs/{arm}/{u}"; b = pd.read_parquet(f"{d}/bins.parquet"); X = pd.read_parquet(f"{d}/X.parquet"); cc = pd.read_parquet(f"{d}/cells.parquet")
            terr = np.load(f"{d}/territory.npy"); it = b.in_tissue.to_numpy().astype(bool)
            umi = np.bincount(X.bin.to_numpy(), weights=X.n.to_numpy().astype(float), minlength=len(b))
            r = dict(arm=arm, unit=u, labels_equal_Yalt=bool(np.array_equal(b.label.to_numpy(), bY.label.to_numpy())), types_equal_Yalt=bool(cc.equals(cY)))
            if arm == "Yone": r["X_equal_Yalt"] = bool(X.equals(XY))
            Nit = float(it.sum()); r["umi_tissue"] = float(umi[it].sum()); r["umi_out"] = float(umi[~it].sum()); r["rho_z"] = (r["umi_tissue"] - rho * Nit) / np.sqrt(rho * Nit)
            r["territory_ok"] = bool((terr[it] > 0).all() and (terr[~it] == 0).all() and terr.max() == len(cc))
            if arm == "Ynuc":
                xy = np.c_[b.x_um.to_numpy(), b.y_um.to_numpy()]; nb = np.flatnonzero(b.label.to_numpy() > 0)
                rg = np.digitize(cKDTree(xy[nb]).query(xy[it])[0], EDGES, right=True); ww = w[rg]; uu = umi[it]; expct = rho * ww / ww.mean(); zs = []
                for j in range(6):
                    m = rg == j; e = expct[m].sum(); zs.append(float((uu[m].sum() - e) / np.sqrt(e)))
                r["prof_z_max"] = float(np.max(np.abs(zs)))
            rows.append(r)
    G = pd.DataFrame(rows); os.makedirs(RES, exist_ok=True); G.to_csv(f"{RES}/gates_sim.csv", index=False)
    g = {"G-ONE": bool(G[G.arm == "Yone"].X_equal_Yalt.all() and G[G.arm == "Yone"].labels_equal_Yalt.all() and G[G.arm == "Yone"].types_equal_Yalt.all()),
         "G-ID": bool(G.labels_equal_Yalt.all() and G.types_equal_Yalt.all()), "G-RHO": bool((G.rho_z.abs() <= 4).all() and (G.umi_out == 0).all()),
         "G-PROF": bool((G[G.arm == "Ynuc"].prof_z_max <= 4).all()), "G-TERR": bool(G.territory_ok.all()),
         "n": {a: int((G.arm == a).sum()) for a in ARMSC}, "rho_z_max": float(G.rho_z.abs().max()), "prof_z_max": float(G[G.arm == "Ynuc"].prof_z_max.max())}
    json.dump(g, open(f"{RES}/gates_sim.json", "w"), indent=1); print(json.dumps(g)); return all(g[k] for k in ("G-ONE", "G-ID", "G-RHO", "G-PROF", "G-TERR"))


if __name__ == "__main__":
    if sys.argv[1] == "gates": sys.exit(0 if gates() else 1)
    W = int(sys.argv[1]); arms = sys.argv[2].split(","); assert all(a in ARMSC for a in arms)
    ii = list(range(10)) if len(sys.argv) < 4 or sys.argv[3] == "all" else [int(v) for v in sys.argv[3].split(",")]
    with Pool(W) as p:
        for r in p.imap_unordered(_one, [(a, i, 0) for a in arms for i in ii]): print(r, flush=True)
