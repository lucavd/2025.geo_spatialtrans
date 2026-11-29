"""tools/sonda/C3_sim_sub.py - costruzione 3 (docs/costruzione/REGOLA_C3.md): il simulatore di oggi (Ynuc di C1) con i tipi larghi divisi in
sottotipi stimati dai dati, ognuno con il suo profilo e la sua densita' di RNA.
Sottotipi (passo `fit`, una volta per area, uguali in tutti i bracci): area sorgente = area successiva dello stesso tessuto in H2 (la stessa di Yalt e
di C2); per ogni tipo, miscela di multinomiali (EM, K = 1..4, 5 partenze, BIC; ogni sottotipo con almeno 30 cellule) sulle cellule misurate con tipo
trasferito e >= 100 UMI nel nucleo allargato, geni con almeno 20 UMI nel tipo. Tutte le cellule misurate tipizzate si assegnano al sottotipo piu'
probabile. Profilo del sottotipo = somma dei conteggi dei nuclei allargati delle sue cellule, normalizzata (definizione del profilo del banale);
un tipo con K = 1 tiene il profilo del banale. Densita' = UMI / quadratini del nucleo allargato, del tipo o del sottotipo, relativa a tutte le cellule.
Cellula simulata: sottotipo estratto con le quote delle cellule sorgente del suo tipo (seme default_rng([20261203, 0, i]), uguale nei bracci);
geni con un flusso separato, seme default_rng([20261203, id del braccio, i]); densita' tramite l'argomento cell_scale di S4_sim_arms.simulate.
Bracci:
  Y0  : nessun argomento nuovo (cancello G-ONE: rigenera Ynuc di C1 bit per bit)
  Ysub: profilo e densita' del sottotipo (il pezzo in prova)
  Ysp : solo profilo del sottotipo; densita' uguale per tutti (ablazione; UMI per quadratino identici a Ynuc)
  Yden: solo densita' del tipo; profilo del banale (ablazione e controprova CP-SUB)
Uscite in $C3_ROOT/runs/<braccio>/H2_<tessuto>_<k>_k0/ come C2, piu' cell_truth.npz (sub, scale) e C3_check.json; sottotipi in $C3_ROOT/params/.
Uso: .venv/bin/python -B tools/sonda/C3_sim_sub.py fit | <W> <bracci,..> [i,..|all] | gates"""
import sys, os, json, numpy as np, pandas as pd, scipy.sparse as sp
from multiprocessing import Pool
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools/sonda"))
import S4_sim_arms as S, S6_sim_types as S6, C1_sim_nuc as C1
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
ROOT = os.environ.get("C3_ROOT", f"{M}/C3_costr"); S.ROOT = ROOT; RES = f"{REPO}/results/costruzione/C3"; PARD = f"{ROOT}/params"
SEED_SUB = 20261203; ARMSC = ("Y0", "Ysub", "Ysp", "Yden"); ARMC = {"Y0": 0, "Ysub": 1, "Ysp": 2, "Yden": 3}
UMI_MIN_FIT = 100; GENE_MIN = 20; K_MAX = 4; MIN_SUB = 30; EM_ITERS = 300; RESTARTS = 5; ALPHA = 0.5
for _a in ARMSC: S.ARMS[_a] = dict(S.ARMS["Y"]); S.ARM_ID[_a] = S.ARM_ID["Y"]


def measured(bins):
    reg = bins.in_reg.to_numpy(); nuc = bins["label"].to_numpy().astype(np.int64)
    ids, inv = np.unique(nuc[nuc > 0], return_inverse=True)
    nb_all = np.bincount(inv, minlength=len(ids)); nb_reg = np.bincount(inv, weights=reg[nuc > 0].astype(float), minlength=len(ids))
    return ids[nb_reg >= 0.5 * nb_all]


def source_cells(i):
    """area sorgente: cellule misurate, conteggi del nucleo allargato (csr), UMI, quadratini del nucleo allargato, tipo trasferito."""
    tissue, k = S.UNITS[i]; d = f"{S.S3}/runs/V/H2_{tissue}_{k % 5 + 1}"
    bins = pd.read_parquet(f"{d}/bins.parquet"); genes = open(f"{d}/genes.tsv").read().split()
    T = pd.read_parquet(f"{d}/X.parquet"); X = sp.csr_matrix((T.n.to_numpy().astype(float), (T.bin.to_numpy(), T.gene.to_numpy())), shape=(len(bins), len(genes)))
    exp = np.load(f"{d}/exp_labels_expanded.npy"); cs = measured(bins); pos = pd.Series(np.arange(len(cs)), index=cs); sel = np.isin(exp, cs)
    I = sp.csr_matrix((np.ones(sel.sum()), (pos.reindex(exp[sel]).to_numpy(), np.flatnonzero(sel))), shape=(len(cs), len(bins))); C = (I @ X).tocsr()
    u = np.asarray(C.sum(axis=1)).ravel(); nbx = np.asarray(I.sum(axis=1)).ravel()
    tl = pd.read_parquet(f"{d}/labels_transferred.parquet").set_index("label").cell_type.reindex(cs).to_numpy()
    return d, genes, cs, C, u, nbx, tl


def fit_mix(Xs, K, rng):
    """miscela di K multinomiali per EM (pseudoconteggio ALPHA); restituisce log-verosimiglianza, profili (K x geni), quote."""
    n = Xs.shape[0]; Xt = Xs.T.tocsr(); best = None
    for _ in range(RESTARTS if K > 1 else 1):
        R = rng.dirichlet(np.ones(K), n) if K > 1 else np.ones((n, 1)); prev = -np.inf
        for _it in range(EM_ITERS):
            Q = np.asarray(Xt @ R).T + ALPHA; Q /= Q.sum(axis=1, keepdims=True); pi = R.sum(axis=0) / n
            Lg = np.asarray(Xs @ np.log(Q).T) + np.log(np.maximum(pi, 1e-300)); mx = Lg.max(axis=1, keepdims=True)
            E = np.exp(Lg - mx); s = E.sum(axis=1, keepdims=True); ll = float((mx + np.log(s)).sum()); R = E / s
            if ll - prev <= 1e-9 * abs(ll): break
            prev = ll
        if best is None or ll > best[0]: best = (ll, Q, pi)
    return best


def fit_unit(i):
    out = f"{PARD}/sub_{i}.npz"
    if os.path.exists(out): return f"present {out}"
    tissue, k = S.UNITS[i]; z = np.load(f"{S.PAR}/params_{tissue}.npz"); types = list(z["types"]); P = z["profiles"]
    d, genes, cs, C, u, nbx, tl = source_cells(i); assert genes == list(z["genes"])
    typed = np.isin(tl, types); dens_all = float(u[typed].sum() / nbx[typed].sum())
    K = np.ones(len(types), np.int64); PROF = []; PROPS = []; DENS = []; DENS_T = np.full(len(types), np.nan); info = []
    for j, t in enumerate(types):
        rng = np.random.default_rng([SEED_SUB, 9, i, j]); w_all = np.flatnonzero(tl == t)
        if len(w_all) == 0:
            PROF.append(P[j][None, :]); PROPS.append(np.ones(1)); DENS.append(np.array([np.nan])); info.append(dict(type=t, n_all=0, K=1)); continue
        DENS_T[j] = u[w_all].sum() / nbx[w_all].sum(); wfit = w_all[u[w_all] >= UMI_MIN_FIT]; rec = dict(type=t, n_all=int(len(w_all)), n_fit=int(len(wfit)))
        Kb = 1; zall = np.zeros(len(w_all), np.int64)
        if len(wfit) >= 2 * MIN_SUB:
            Xf = C[wfit]; g = np.flatnonzero(np.asarray(Xf.sum(axis=0)).ravel() >= GENE_MIN); Xs = Xf[:, g]; bic = {}; fits = {}
            for kk in range(1, K_MAX + 1):
                ll, Q, pi = fit_mix(Xs, kk, rng); zz = np.argmax(np.asarray(Xs @ np.log(Q).T) + np.log(pi), axis=1)
                fits[kk] = (Q, pi, np.bincount(zz, minlength=kk)); bic[kk] = -2 * ll + (kk * (len(g) - 1) + kk - 1) * np.log(len(wfit))
            valid = [kk for kk in bic if kk == 1 or fits[kk][2].min() >= MIN_SUB]; Kb = min(valid, key=lambda kk: bic[kk])
            rec.update(n_genes_fit=int(len(g)), bic={str(kk): float(v) for kk, v in bic.items()}, min_size={str(kk): int(fits[kk][2].min()) for kk in fits})
            if Kb > 1:
                Q, pi, _ = fits[Kb]; zall = np.argmax(np.asarray(C[w_all][:, g] @ np.log(Q).T) + np.log(pi), axis=1)
                if np.bincount(zall, minlength=Kb).min() == 0: Kb = 1; zall[:] = 0
        K[j] = Kb; rec["K"] = int(Kb)
        if Kb == 1:
            PROF.append(P[j][None, :]); PROPS.append(np.ones(1)); DENS.append(np.array([DENS_T[j]]))
        else:
            pr = np.vstack([np.asarray(C[w_all[zall == s]].sum(axis=0)).ravel() for s in range(Kb)]); pr = pr / pr.sum(axis=1, keepdims=True)
            PROF.append(pr); PROPS.append(np.bincount(zall, minlength=Kb) / len(zall))
            DENS.append(np.array([u[w_all[zall == s]].sum() / nbx[w_all[zall == s]].sum() for s in range(Kb)]))
            rec.update(props=PROPS[-1].tolist(), dens=DENS[-1].tolist())
        info.append(rec)
    os.makedirs(PARD, exist_ok=True); off = np.r_[0, np.cumsum(K)]
    tmp = out + ".tmp.npz"
    np.savez_compressed(tmp, K=K, off=off, prof=np.vstack(PROF), props=np.concatenate(PROPS), dens=np.concatenate(DENS), dens_t=DENS_T, dens_all=dens_all, types=np.array(types))
    os.replace(tmp, out); json.dump(dict(unit=i, source=d, dens_all=dens_all, types=info), open(f"{PARD}/sub_{i}.json", "w"), indent=1, default=float)
    return f"fit {i} K=" + ",".join(f"{t}:{kk}" for t, kk in zip(types, K))


def load_sub(i):
    z = np.load(f"{PARD}/sub_{i}.npz"); K, off = z["K"], z["off"]; out = {}
    for j in range(len(K)):
        a, b = off[j], off[j + 1]; out[j] = dict(K=int(K[j]), prof=z["prof"][a:b], props=z["props"][a:b], dens=z["dens"][a:b], dens_t=float(z["dens_t"][j]))
    return out, float(z["dens_all"])


def run_c3(arm, i, k=0):
    tissue, kk = S.UNITS[i]; dst = f"{ROOT}/runs/{arm}/H2_{tissue}_{kk}_k{k}"
    if os.path.exists(f"{dst}/C3_check.json"): return f"present {dst}"
    z = np.load(f"{S.PAR}/params_{tissue}.npz"); types = list(z["types"]); P = z["profiles"]
    cxy, rt, sids, sdir = S6.source("Yalt", i, types)
    w = json.load(open(f"{C1.ROOT}/params/nuc_profile_{tissue}.json"))["w"]
    def bw(x, y, tb, label): return C1.ring_weight(x, y, tb, tb[label[tb] > 0], w)
    sub, dmean = load_sub(i); rng3 = np.random.default_rng([SEED_SUB, 0, i]); rng2 = np.random.default_rng([SEED_SUB, ARMC[arm], i]); st = {}
    def scale(ctype):
        n = len(ctype); sb = np.zeros(n, np.int64); sc = np.ones(n)
        for j in range(len(types)):
            idx = np.flatnonzero(ctype == j); sj = sub[j]
            if len(idx) == 0: continue
            if sj["K"] > 1: sb[idx] = rng3.choice(sj["K"], size=len(idx), p=sj["props"])
            if np.isnan(sj["dens_t"]): continue
            if arm == "Ysub": sc[idx] = sj["dens"][sb[idx]] / dmean
            elif arm == "Yden": sc[idx] = sj["dens_t"] / dmean
        st["sub"] = sb; st["scale"] = sc; return sc
    def hook(ww, t, nn):
        sj = sub[int(t)]; out = []
        for c, n_ in zip(ww, nn):
            if n_ == 0: continue
            p = sj["prof"][st["sub"][c]] if sj["K"] > 1 else P[t]
            g = rng2.multinomial(int(n_), p / p.sum()); nz = np.flatnonzero(g); out.append(np.repeat(nz, g[nz]))
        return np.concatenate(out).astype(np.int64) if out else np.zeros(0, np.int64)
    keep = {}; hk = hook if arm in ("Ysub", "Ysp") else None; scl = None if arm == "Y0" else scale
    def sim(*a, **kw):
        out = C1.ORIG(*a, **kw, type_source=(cxy, rt), bin_weight=bw, keep_out=keep, cell_profile=hk, cell_scale=scl); return out[:5] + (sids,) + out[6:]
    S.simulate = sim
    try: msg = S.run(arm, i, k)
    finally: S.simulate = C1.ORIG
    b = pd.read_parquet(f"{dst}/bins.parquet"); tb = np.flatnonzero(b.in_tissue.to_numpy()); terr = np.zeros(len(b), np.int64); terr[tb] = keep["cell_tb"]
    np.save(f"{dst}/territory.npy", terr); n = int(terr.max())
    np.savez_compressed(f"{dst}/cell_truth.npz", sub=st.get("sub", np.full(n, -1, np.int64)), scale=st.get("scale", np.ones(n)), types=np.array(types))
    json.dump(dict(arm=arm, unit=os.path.basename(dst), type_source=sdir, sub_params=f"{PARD}/sub_{i}.json", weights=w, seed_sim=[S.SEED_S4, S.ARM_ID[arm], i, k],
                   seed_sub=[SEED_SUB, 0, i], seed_genes=[SEED_SUB, ARMC[arm], i] if hk else None, n_cells=n), open(f"{dst}/C3_check.json", "w"), indent=1)
    return msg


def _one(a): return run_c3(*a)


def gates():
    """G-ONE (Y0 = Ynuc di C1 bit per bit); G-ID (nuclei, tipi, territori = Ynuc; nessun UMI fuori tessuto; Ysp: UMI per quadratino = Ynuc;
    Ysub e Yden: UMI totali entro 1 % di Ynuc); G-TRUTH (sottotipo e fattore salvati per ogni cellula, sottotipi uguali nei tre bracci, fattore
    di Ysp = 1, geni di Ysub e Ysp diversi da Ynuc)."""
    rows = []
    for i, (t, k) in enumerate(S.UNITS):
        u = f"H2_{t}_{k}_k0"; yn = f"{C1.ROOT}/runs/Ynuc/{u}"; bY = pd.read_parquet(f"{yn}/bins.parquet"); XY = pd.read_parquet(f"{yn}/X.parquet")
        cY = pd.read_parquet(f"{yn}/cells.parquet"); tY = np.load(f"{yn}/territory.npy")
        uY = np.bincount(XY.bin.to_numpy(), weights=XY.n.to_numpy().astype(float), minlength=len(bY)); subs = {}
        for arm in ARMSC:
            d = f"{ROOT}/runs/{arm}/{u}"; b = pd.read_parquet(f"{d}/bins.parquet"); X = pd.read_parquet(f"{d}/X.parquet"); cc = pd.read_parquet(f"{d}/cells.parquet")
            terr = np.load(f"{d}/territory.npy"); it = b.in_tissue.to_numpy().astype(bool); umi = np.bincount(X.bin.to_numpy(), weights=X.n.to_numpy().astype(float), minlength=len(b))
            zt = np.load(f"{d}/cell_truth.npz"); n = int(terr.max()); subs[arm] = zt["sub"]
            r = dict(arm=arm, unit=u, labels_equal=bool(np.array_equal(b.label.to_numpy(), bY.label.to_numpy())), types_equal=bool(cc.equals(cY)),
                     territory_equal=bool(np.array_equal(terr, tY)), umi_bin_equal=bool(np.array_equal(umi, uY)), umi_out=float(umi[~it].sum()),
                     umi_total_rel=float(umi.sum() / uY.sum() - 1), X_equal=bool(X.equals(XY)), truth_len=bool(len(zt["sub"]) == n and len(zt["scale"]) == n),
                     scale_one=bool(np.all(zt["scale"] == 1.0)), scale_pos=bool(np.all(zt["scale"] > 0)))
            rows.append(r)
        for arm in ("Ysp", "Yden"): rows[-1 if arm == "Yden" else -2]["sub_equal_Ysub"] = bool(np.array_equal(subs[arm], subs["Ysub"]))
    G = pd.DataFrame(rows); os.makedirs(RES, exist_ok=True); G.to_csv(f"{RES}/gates_sim.csv", index=False)
    a = lambda m: G[G.arm.isin(m)]
    g = {"G-ONE": bool(a(["Y0"]).X_equal.all()),
         "G-ID": bool(G.labels_equal.all() and G.types_equal.all() and G.territory_equal.all() and (G.umi_out == 0).all() and a(["Y0", "Ysp"]).umi_bin_equal.all()
                      and (a(["Ysub", "Yden"]).umi_total_rel.abs() <= 0.01).all()),
         "G-TRUTH": bool(G.truth_len.all() and G.scale_pos.all() and a(["Ysp"]).scale_one.all() and a(["Ysp", "Yden"]).sub_equal_Ysub.all() and (~a(["Ysub", "Ysp"]).X_equal).all()),
         "n": {x: int((G.arm == x).sum()) for x in ARMSC}, "umi_total_rel_max": float(a(["Ysub", "Yden"]).umi_total_rel.abs().max())}
    json.dump(g, open(f"{RES}/gates_sim.json", "w"), indent=1); print(json.dumps(g)); return all(g[x] for x in ("G-ONE", "G-ID", "G-TRUTH"))


if __name__ == "__main__":
    if sys.argv[1] == "gates": sys.exit(0 if gates() else 1)
    if sys.argv[1] == "fit":
        with Pool(5) as p:
            for r in p.imap_unordered(fit_unit, range(10)): print(r, flush=True)
        sys.exit(0)
    W = int(sys.argv[1]); arms = sys.argv[2].split(","); assert all(x in ARMSC for x in arms)
    ii = list(range(10)) if len(sys.argv) < 4 or sys.argv[3] == "all" else [int(v) for v in sys.argv[3].split(",")]
    with Pool(W) as p:
        for r in p.imap_unordered(_one, [(x, i, 0) for x in arms for i in ii]): print(r, flush=True)
