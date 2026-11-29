"""tools/sonda/C2_sim_het.py - costruzione 2 (docs/costruzione/REGOLA_C2.md): il simulatore di oggi (Ynuc di C1) con i geni di ogni cellula
estratti da un profilo proprio della cellula (argomento cell_profile di S4_sim_arms.simulate). Geometria, tipi, UMI per cellula e quadratino di
ogni UMI restano quelli di Ynuc: il flusso casuale principale e' lo stesso (seme di Y in S4, come Ynuc), i geni si estraggono con un flusso
separato, seme default_rng([20261202, id del braccio, i]). Profili delle cellule vere: area successiva dello stesso tessuto in H2 (la stessa
da cui Yalt prende i tipi), cellule misurate (meta' dei quadratini del nucleo in in_reg) con tipo trasferito e >= 100 UMI nel nucleo allargato.
Bracci:
  Y0  : cell_profile assente (cancello G-ONE: rigenera Ynuc di C1 bit per bit)
  Ymix: profilo = pesi di miscela, sui profili medi dei tipi del banale (H2), di una cellula vera dello stesso tipo, stimati per massima
        verosimiglianza multinomiale (EM, 300 iterazioni) sui conteggi del suo nucleo allargato (il pezzo in prova)
  Ycp : profilo = conteggi normalizzati del nucleo allargato di quella cellula vera (braccio di riferimento: non entra senza Luca)
  Gm  : profilo = profilo medio del tipo x Gamma(1/phi, phi) indipendente per gene, phi per tessuto da PHI (controprova CP-GAM)
Uscite in $C2_ROOT/runs/<braccio>/H2_<tessuto>_<k>_k0/ come C1 (territory.npy compreso) piu' cell_truth.npz (W: pesi di Ymix, NaN altrove;
src: etichetta della cellula vera sorgente, -1 se assente) e C2_check.json. Cancelli: `gates`.
Uso: .venv/bin/python -B tools/sonda/C2_sim_het.py <W> <bracci,..> [i,..|all] | gates"""
import sys, os, json, numpy as np, pandas as pd, scipy.sparse as sp
from multiprocessing import Pool
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools/sonda"))
import S4_sim_arms as S, S6_sim_types as S6, C1_sim_nuc as C1
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
ROOT = os.environ.get("C2_ROOT", f"{M}/C2_costr"); S.ROOT = ROOT; RES = f"{REPO}/results/costruzione/C2"
SEED_PROF = 20261202; ARMSC = ("Y0", "Ymix", "Ycp", "Gm"); ARMC = {"Y0": 0, "Ymix": 1, "Ycp": 2, "Gm": 3}
PHI = {"stroma": 1.329, "tumour": 0.575}   # REGOLA_C2: phi per cui la dispersione stimata sull'uscita ritrova V (diagnostica, giro v3)
UMI_MIN_POOL = 100; EM_ITERS = 300
for _a in ARMSC: S.ARMS[_a] = dict(S.ARMS["Y"]); S.ARM_ID[_a] = S.ARM_ID["Y"]


def measured(bins):
    reg = bins.in_reg.to_numpy(); nuc = bins["label"].to_numpy().astype(np.int64)
    ids, inv = np.unique(nuc[nuc > 0], return_inverse=True)
    nb_all = np.bincount(inv, minlength=len(ids)); nb_reg = np.bincount(inv, weights=reg[nuc > 0].astype(float), minlength=len(ids))
    return ids[nb_reg >= 0.5 * nb_all]


def em_weights(y, A, iters=EM_ITERS):
    """pesi di miscela w (somma 1) che massimizzano la verosimiglianza multinomiale di y con profilo A @ w (A: geni x tipi)."""
    K = A.shape[1]; w = np.full(K, 1.0 / K)
    for _ in range(iters):
        m = A @ w; w = w * (A.T @ (y / np.maximum(m, 1e-300))) / y.sum()
    return w


def pools(i, types, P, need_w):
    """cellule vere dell'area successiva per tipo: ids, righe (conteggi del nucleo allargato), pesi di miscela (solo se need_w)."""
    tissue, k = S.UNITS[i]; d = f"{S.S3}/runs/V/H2_{tissue}_{k % 5 + 1}"
    bins = pd.read_parquet(f"{d}/bins.parquet"); genes = open(f"{d}/genes.tsv").read().split()
    T = pd.read_parquet(f"{d}/X.parquet"); X = sp.csr_matrix((T.n.to_numpy().astype(float), (T.bin.to_numpy(), T.gene.to_numpy())), shape=(len(bins), len(genes)))
    exp = np.load(f"{d}/exp_labels_expanded.npy"); cs = measured(bins); pos = pd.Series(np.arange(len(cs)), index=cs); sel = np.isin(exp, cs)
    I = sp.csr_matrix((np.ones(sel.sum()), (pos.reindex(exp[sel]).to_numpy(), np.flatnonzero(sel))), shape=(len(cs), len(bins))); C = (I @ X).tocsr()
    u = np.asarray(C.sum(axis=1)).ravel(); tl = pd.read_parquet(f"{d}/labels_transferred.parquet").set_index("label").cell_type.reindex(cs).to_numpy()
    out = {}
    for j, t in enumerate(types):
        w = np.flatnonzero((tl == t) & (u >= UMI_MIN_POOL)); rows = [C.getrow(c) for c in w]
        W = np.array([em_weights(r.data, P[:, r.indices].T) for r in rows]) if (need_w and len(rows)) else None
        out[j] = dict(ids=cs[w], rows=rows, W=W)
    return d, genes, out


def make_hook(arm, i, P, pool, truth):
    rng2 = np.random.default_rng([SEED_PROF, ARMC[arm], i]); phi = PHI[S.UNITS[i][0]]
    def hook(ww, t, nn):
        out = []
        for c, n in zip(ww, nn):
            if n == 0: continue
            pt = pool.get(int(t)) if pool is not None else None; idx = None
            if arm == "Gm":
                p = P[t] * rng2.gamma(1.0 / phi, phi, P.shape[1])
            elif pt is None or len(pt["ids"]) == 0:
                p = P[t]; truth["fallback"] += 1
            elif arm == "Ymix":
                j = int(rng2.integers(len(pt["ids"]))); wv = pt["W"][j]; p = wv @ P; truth["W"][int(c)] = wv; truth["src"][int(c)] = int(pt["ids"][j])
            else:
                j = int(rng2.integers(len(pt["ids"]))); row = pt["rows"][j]; p = row.data; idx = row.indices; truth["src"][int(c)] = int(pt["ids"][j])
            p = p / p.sum(); g = rng2.multinomial(int(n), p); nz = np.flatnonzero(g)
            out.append(np.repeat(nz if idx is None else idx[nz], g[nz]))
        return np.concatenate(out).astype(np.int64) if out else np.zeros(0, np.int64)
    return hook


def run_c2(arm, i, k=0):
    tissue, kk = S.UNITS[i]; dst = f"{ROOT}/runs/{arm}/H2_{tissue}_{kk}_k{k}"
    if os.path.exists(f"{dst}/C2_check.json"): return f"present {dst}"
    z = np.load(f"{S.PAR}/params_{tissue}.npz"); types = list(z["types"]); P = z["profiles"]
    cxy, rt, sids, sdir = S6.source("Yalt", i, types)
    w = json.load(open(f"{C1.ROOT}/params/nuc_profile_{tissue}.json"))["w"]
    def bw(x, y, tb, label): return C1.ring_weight(x, y, tb, tb[label[tb] > 0], w)
    truth = {"W": {}, "src": {}, "fallback": 0}; pool = None; pdir = None
    if arm in ("Ymix", "Ycp"):
        pdir, genes_p, pool = pools(i, types, P, arm == "Ymix"); assert genes_p == list(z["genes"])
    hook = None if arm == "Y0" else make_hook(arm, i, P, pool, truth); keep = {}
    def sim(*a, **kw):
        out = C1.ORIG(*a, **kw, type_source=(cxy, rt), bin_weight=bw, keep_out=keep, cell_profile=hook); return out[:5] + (sids,) + out[6:]
    S.simulate = sim
    try: msg = S.run(arm, i, k)
    finally: S.simulate = C1.ORIG
    b = pd.read_parquet(f"{dst}/bins.parquet"); tb = np.flatnonzero(b.in_tissue.to_numpy()); terr = np.zeros(len(b), np.int64); terr[tb] = keep["cell_tb"]
    np.save(f"{dst}/territory.npy", terr); n = int(terr.max()); K = len(types)
    W = np.full((n, K), np.nan); src = np.full(n, -1, np.int64)
    for c, v in truth["W"].items(): W[c] = v
    for c, v in truth["src"].items(): src[c] = v
    np.savez_compressed(f"{dst}/cell_truth.npz", W=W, src=src, types=np.array(types))
    json.dump(dict(arm=arm, unit=os.path.basename(dst), type_source=sdir, profile_source=pdir, weights=w, seed_sim=[S.SEED_S4, S.ARM_ID[arm], i, k],
                   seed_prof=[SEED_PROF, ARMC[arm], i] if arm != "Y0" else None, phi=PHI[tissue] if arm == "Gm" else None, n_fallback=truth["fallback"],
                   pool_sizes={types[j]: int(len(v["ids"])) for j, v in pool.items()} if pool else None, n_cells=n), open(f"{dst}/C2_check.json", "w"), indent=1)
    return msg


def _one(a): return run_c2(*a)


def gates():
    """G-ONE (Y0 = Ynuc di C1 bit per bit), G-ID (tutti i bracci: nuclei, tipi, territori, UMI per quadratino = Ynuc; nessun UMI fuori tessuto),
    G-TRUTH (pesi di Ymix >= 0 con somma 1 e sorgente per ogni cellula con UMI; sorgente di Ycp; geni diversi da Ynuc nei tre bracci nuovi)."""
    rows = []
    for i, (t, k) in enumerate(S.UNITS):
        u = f"H2_{t}_{k}_k0"; yn = f"{C1.ROOT}/runs/Ynuc/{u}"; bY = pd.read_parquet(f"{yn}/bins.parquet"); XY = pd.read_parquet(f"{yn}/X.parquet")
        cY = pd.read_parquet(f"{yn}/cells.parquet"); tY = np.load(f"{yn}/territory.npy")
        uY = np.bincount(XY.bin.to_numpy(), weights=XY.n.to_numpy().astype(float), minlength=len(bY))
        for arm in ARMSC:
            d = f"{ROOT}/runs/{arm}/{u}"; b = pd.read_parquet(f"{d}/bins.parquet"); X = pd.read_parquet(f"{d}/X.parquet"); cc = pd.read_parquet(f"{d}/cells.parquet")
            terr = np.load(f"{d}/territory.npy"); it = b.in_tissue.to_numpy().astype(bool); umi = np.bincount(X.bin.to_numpy(), weights=X.n.to_numpy().astype(float), minlength=len(b))
            r = dict(arm=arm, unit=u, labels_equal=bool(np.array_equal(b.label.to_numpy(), bY.label.to_numpy())), types_equal=bool(cc.equals(cY)),
                     territory_equal=bool(np.array_equal(terr, tY)), umi_bin_equal=bool(np.array_equal(umi, uY)), umi_out=float(umi[~it].sum()), X_equal=bool(X.equals(XY)))
            ncell = np.bincount(terr[terr > 0], weights=umi[terr > 0], minlength=int(terr.max()) + 1)[1:]
            z = np.load(f"{d}/cell_truth.npz"); W, src = z["W"], z["src"]; has = ncell > 0
            if arm == "Ymix":
                r["truth_ok"] = bool(np.all(W[has] >= 0) and np.allclose(W[has].sum(axis=1), 1, atol=1e-9) and np.all(src[has] >= 0))
            elif arm == "Ycp":
                r["truth_ok"] = bool(np.all(src[has] >= 0))
            else:
                r["truth_ok"] = True
            r["fallback"] = json.load(open(f"{d}/C2_check.json"))["n_fallback"]; rows.append(r)
    G = pd.DataFrame(rows); os.makedirs(RES, exist_ok=True); G.to_csv(f"{RES}/gates_sim.csv", index=False); new = G[G.arm != "Y0"]
    g = {"G-ONE": bool(G[G.arm == "Y0"].X_equal.all()),
         "G-ID": bool(G.labels_equal.all() and G.types_equal.all() and G.territory_equal.all() and G.umi_bin_equal.all() and (G.umi_out == 0).all()),
         "G-TRUTH": bool(G.truth_ok.all() and (~new.X_equal).all()),
         "n": {a: int((G.arm == a).sum()) for a in ARMSC}, "fallback_total": int(G.fallback.sum())}
    json.dump(g, open(f"{RES}/gates_sim.json", "w"), indent=1); print(json.dumps(g)); return all(g[k] for k in ("G-ONE", "G-ID", "G-TRUTH"))


if __name__ == "__main__":
    if sys.argv[1] == "gates": sys.exit(0 if gates() else 1)
    W = int(sys.argv[1]); arms = sys.argv[2].split(","); assert all(a in ARMSC for a in arms)
    ii = list(range(10)) if len(sys.argv) < 4 or sys.argv[3] == "all" else [int(v) for v in sys.argv[3].split(",")]
    with Pool(W) as p:
        for r in p.imap_unordered(_one, [(a, i, 0) for a in arms for i in ii]): print(r, flush=True)
