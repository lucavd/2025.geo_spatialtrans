"""tools/sonda/C2_diag_het.py - C2, diagnostica descrittiva prima della regola: eterogeneita' dell'espressione dentro il tipo.
Per area (5 tumore, 5 stroma) e braccio: V (H2 vero, S3), Ynuc (C1), AE (S4, profili veri per cellula) e varianti diagnostiche di Ynuc con
gli stessi quadratini, gli stessi UMI per quadratino e la stessa cellula per quadratino (territory.npy), geni riestratti:
  G<phi>: profilo della cellula = profilo del tipo x Gamma(1/phi, phi) per gene, phi in PHIS;
  Ymix: profilo = pesi di miscela sui profili medi dei tipi di una cellula vera dello stesso tipo dell'area successiva;
  Ycp: profilo = conteggi del nucleo allargato di una cellula vera dello stesso tipo (>= 100 UMI) dell'area successiva di H2 (k+1 ciclico).
Gm: gamma con phi per tessuto (PHI_M) tale che lo stimatore sull'uscita ritrovi la dispersione di V.
M-3 esatta (codice di F3_3_common.measures) e M-6 approssimata (argmax del quadratino, vicini a destra e sotto) per tutti i bracci.
Misure: dispersione a momenti oltre Poisson sui nuclei allargati per tipo trasferito (cellule misurate, >= 20 UMI, tipi con >= 30 cellule),
per fascia di espressione; margine di log-verosimiglianza primo - secondo tipo (per 100 UMI); M-5 approssimata = argmax multinomiale del
quadratino da 8 um sul riferimento HLCA contro il tipo del nucleo, sui quadratini con nucleo >= 4 quadratini che RCTD ha tenuto in Ynuc;
M-5 di RCTD dove la catena e' girata (solo per validare l'approssimazione). Controlli: conteggi per quadratino da 8 um ricostruiti = 
blocks_counts.mtx (V); etichette trasferite ricalcolate = labels_transferred.parquet (Ynuc); UMI per quadratino delle varianti = Ynuc.
Uso: .venv-b2c/bin/python -B tools/sonda/C2_diag_het.py <W> <out_csv>"""
import sys, os, json, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio
from multiprocessing import Pool
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools")); import F3_3_common as L
L.REF = "/mnt/micron/geo_spatialtrans/S3_sonda/ref"; G = "/mnt/micron/geo_spatialtrans"
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
PHIS = [0.1, 0.25, 0.5, 1.0]; SEED = 20261201
PHI_M = {"stroma": round(0.917 / 0.69, 3), "tumour": round(0.454 / 0.79, 3)}   # Gm: phi per cui lo stimatore sull'uscita ritrova V (giro v3)
DIRS = {"V": G + "/S3_sonda/runs/V/H2_{t}_{k}", "Ynuc": G + "/C1_costr/runs/Ynuc/H2_{t}_{k}_k0", "AE": G + "/S4_sonda/runs/AE/H2_{t}_{k}_k0"}
STRATA = [(1e-4, 1e-3), (1e-3, 1e-2), (1e-2, 1.0)]

def load(d):
    bins, genes, X = L.load_area(d); exp = np.load(f"{d}/exp_labels_expanded.npy"); return bins, list(genes), X.tocsr(), exp

def measured(bins):
    reg = bins.in_reg.to_numpy(); nuc = bins["label"].to_numpy().astype(np.int64)
    ids, inv = np.unique(nuc[nuc > 0], return_inverse=True)
    nb_all = np.bincount(inv, minlength=len(ids)); nb_reg = np.bincount(inv, weights=reg[nuc > 0].astype(float), minlength=len(ids))
    return ids[nb_reg >= 0.5 * nb_all]

def cell_counts(X, exp, labels):
    pos = pd.Series(np.arange(len(labels)), index=labels); sel = np.isin(exp, labels)
    I = sp.csr_matrix((np.ones(sel.sum()), (pos.reindex(exp[sel]).to_numpy(), np.flatnonzero(sel))), shape=(len(labels), X.shape[0]))
    return (I @ X).tocsr()

def block_counts(bins, X, blocks):
    key = pd.Series(np.arange(len(blocks)), index=pd.MultiIndex.from_arrays([blocks.r8.to_numpy(), blocks.c8.to_numpy()]))
    b = key.reindex(pd.MultiIndex.from_arrays([bins.row.to_numpy() // 4, bins.col.to_numpy() // 4])).to_numpy()
    ok = ~np.isnan(b); I = sp.csr_matrix((np.ones(ok.sum()), (b[ok].astype(int), np.flatnonzero(ok))), shape=(len(blocks), X.shape[0]))
    return (I @ X).tocsr()

def dispersion(C, ctype, types):
    u = np.asarray(C.sum(axis=1)).ravel(); out = {}; num = np.zeros(len(STRATA) + 1); den = np.zeros(len(STRATA) + 1)
    for t in types:
        w = np.flatnonzero((ctype == t) & (u >= 20))
        if len(w) < 30: continue
        Ct = C[w]; ut = u[w]; p = np.asarray(Ct.sum(axis=0)).ravel() / ut.sum()
        for j, (lo, hi) in enumerate(STRATA + [(1e-4, 1.0)]):
            g = (p >= lo) & (p < hi)
            if not g.any(): continue
            Cg = Ct[:, g]; pg = p[g]
            sy2 = float(Cg.multiply(Cg).sum()); syup = float(ut @ (Cg @ pg)); su2p2 = float((ut ** 2).sum() * (pg ** 2).sum()); sy = float(Cg.sum())
            num[j] += sy2 - 2 * syup + su2p2 - sy; den[j] += su2p2
    for j in range(len(STRATA)): out[f"phi_s{j + 1}"] = num[j] / den[j] if den[j] > 0 else np.nan
    out["phi_all"] = num[-1] / den[-1] if den[-1] > 0 else np.nan
    return out

def margin(C, gi, Llog):
    u = np.asarray(C.sum(axis=1)).ravel(); ok = u >= 20; ll = np.asarray(C[ok][:, gi] @ Llog.T); s = np.sort(ll, axis=1)
    m = s[:, -1] - s[:, -2]; return float(np.median(m)), float(np.median(100 * m / u[ok]))

def proxy_m5(Bc, gi, Llog, types, blocks_ok, nuc_type_of_block):
    ll = np.asarray(Bc[blocks_ok][:, gi] @ Llog.T); first = np.array(types, dtype=object)[ll.argmax(axis=1)]
    nt = nuc_type_of_block[blocks_ok]; h = pd.notna(nt) & np.isin(nt, types)
    return float((first[h] == nt[h]).mean()), int(h.sum())

def mix_weights(CN, uN, tlN, P, ptypes, iters=300):
    """Ymix: per cellula vera (>= 100 UMI) i pesi di miscela sui profili medi dei tipi (massima verosimiglianza multinomiale, EM);
    pool per tipo trasferito."""
    K = P.shape[0]; pool = {}
    for j, t in enumerate(ptypes):
        W = []
        for c in np.flatnonzero((tlN == t) & (uN >= 100)):
            row = CN.getrow(c); y = row.data; A = P[:, row.indices].T; w = np.full(K, 1.0 / K)
            for _ in range(iters):
                m = A @ w; w = w * (A.T @ (y / np.maximum(m, 1e-300))) / y.sum()
            W.append(w)
        pool[j] = np.array(W) if W else np.eye(K)[[j]]
    return pool

def m3(C, ctype, genes):
    mk = pd.read_csv(f"{L.REF}/markers_L.csv"); types = sorted(mk.cell_type.unique()); gidx = pd.Series(np.arange(len(genes)), index=genes)
    mk = mk[mk.gene.isin(gidx.index)]; Mm = np.zeros((len(genes), len(types)))
    for k, ty in enumerate(types): Mm[gidx.reindex(mk.gene[mk.cell_type == ty]).dropna().astype(int).to_numpy(), k] = 1
    MU = np.asarray(C @ Mm); tot = MU.sum(axis=1); own = np.full(C.shape[0], np.nan)
    for k, ty in enumerate(types): own[ctype == ty] = MU[ctype == ty, k]
    typed = np.isin(ctype, types) & (tot >= 5); fo = 1 - own / np.where(tot > 0, tot, np.nan)
    return float(np.nanmean(fo[typed]))

def m6_proxy(Bb, gi, Llog, types, rb):
    ok = (rb.spot_class.notna() & (rb.spot_class != "reject")).to_numpy()
    ll = np.asarray(Bb[:, gi] @ Llog.T); first = np.array(types, dtype=object)[ll.argmax(axis=1)]
    key = (rb.r8.astype(str) + " " + rb.c8.astype(str)).to_numpy(); ft = pd.Series(np.where(ok, first, None), index=key)
    nb = np.concatenate([ft.reindex((rb.r8.astype(str) + " " + (rb.c8 + 1).astype(str)).to_numpy()).to_numpy(),
                         ft.reindex(((rb.r8 + 1).astype(str) + " " + rb.c8.astype(str)).to_numpy()).to_numpy()])
    sf = np.concatenate([ft.to_numpy(), ft.to_numpy()]); pp = pd.notna(nb) & pd.notna(sf); return float((nb[pp] == sf[pp]).mean())

def regen(i, arm, phi, bins, genes, Xy, cells_y, P, ptypes, real_prof, mix_pool=None):
    """geni riestratti per le cellule di Ynuc; stessi quadratini e UMI per quadratino."""
    rng = np.random.default_rng([SEED, 1 + PHIS.index(phi) if phi else {"Ymix": 8, "Ycp": 9, "Gm": 7}[arm], i])
    terr = np.load(f"{DIRS['Ynuc'].format(t=UNITS[i][0], k=UNITS[i][1])}/territory.npy").astype(np.int64)
    m_b = np.asarray(Xy.sum(axis=1)).ravel().astype(np.int64); assert terr.shape == m_b.shape and m_b[terr <= 0].sum() == 0
    ncell = int(terr.max()); ncnt = np.bincount(terr, weights=m_b, minlength=ncell + 1)[1:].astype(np.int64)
    tix = {t: j for j, t in enumerate(ptypes)}; ct = cells_y.set_index("label").cell_type.reindex(np.arange(1, ncell + 1)).map(tix).to_numpy()
    cc_all, gg_all = [], []
    for c in np.flatnonzero(ncnt > 0):
        if arm == "Ymix":
            pool = mix_pool[int(ct[c])]; w = pool[rng.integers(len(pool))]; p = w @ P; p = p / p.sum(); g = rng.multinomial(ncnt[c], p); gi = np.flatnonzero(g); mm = g[gi]
        elif arm == "Ycp":
            pool = real_prof[int(ct[c])]; row = pool[rng.integers(len(pool))]; p = row.data / row.data.sum(); g = rng.multinomial(ncnt[c], p); gi = row.indices[g > 0]; mm = g[g > 0]
        else:
            ph = PHI_M[UNITS[i][0]] if arm == "Gm" else phi; p = P[int(ct[c])] * rng.gamma(1.0 / ph, ph, P.shape[1]); p = p / p.sum(); g = rng.multinomial(ncnt[c], p); gi = np.flatnonzero(g); mm = g[gi]
        cc_all.append(np.full(int(mm.sum()), c, np.int64)); gg_all.append(np.repeat(gi, mm))
    cc = np.concatenate(cc_all); gg = np.concatenate(gg_all); o = np.lexsort((rng.random(len(cc)), cc)); gg = gg[o]
    ob = np.argsort(terr, kind="stable"); ob = ob[terr[ob] > 0]; rows = np.repeat(ob, m_b[ob]); assert len(rows) == len(gg)
    X = sp.csr_matrix((np.ones(len(rows)), (rows, gg)), shape=Xy.shape); X.sum_duplicates()
    assert np.array_equal(np.asarray(X.sum(axis=1)).ravel().astype(np.int64), m_b)
    return X.tocsr()

def one(i):
    tissue, k = UNITS[i]; rows = []
    dV = DIRS["V"].format(t=tissue, k=k); bins, genes, XV, expV = load(dV); types, gi, Llog, _ = L.ref_profiles("L", genes)
    dY = DIRS["Ynuc"].format(t=tissue, k=k); binsY, genesY, XY, expY = load(dY); assert genesY == genes
    rbY = pd.read_csv(f"{dY}/rctd_blocks.csv"); okY = (rbY.spot_class.notna() & (rbY.spot_class != "reject") & (rbY.nuc_bins >= 4)).to_numpy()
    chk = {}
    # controllo: conteggi per quadratino da 8 um ricostruiti = blocks_counts.mtx (V)
    blV = pd.read_csv(f"{dV}/blocks.csv"); Bm = sio.mmread(f"{dV}/blocks_counts.mtx").tocsr().T.tocsr(); Bc = block_counts(bins, XV, blV)
    chk["blocks_equal_V"] = bool(abs(Bm - Bc).sum() == 0)
    # profili veri dell'area successiva per Ycp
    kn = k % 5 + 1; dN = DIRS["V"].format(t=tissue, k=kn); bN, gN, XN, eN = load(dN); csN = measured(bN); CN = cell_counts(XN, eN, csN)
    tlN = pd.read_parquet(f"{dN}/labels_transferred.parquet").set_index("label").cell_type.reindex(csN).to_numpy(); uN = np.asarray(CN.sum(axis=1)).ravel()
    z = np.load(f"{G}/S3_sonda/B/params_{tissue}.npz"); P = z["profiles"]; ptypes = list(z["types"]); assert list(z["genes"]) == genes
    mix_pool = mix_weights(CN, uN, tlN, P, ptypes)
    real_prof = {}
    for j, t in enumerate(ptypes):
        w = np.flatnonzero((tlN == t) & (uN >= 100)); real_prof[j] = [CN.getrow(c) for c in w] if len(w) else [sp.csr_matrix(P[j][None, :] * 1000)]
    cells_y = pd.read_parquet(f"{dY}/cells.parquet")
    arms = [("V", None, dV, bins, XV, expV), ("Ynuc", None, dY, binsY, XY, expY)]
    dA = DIRS["AE"].format(t=tissue, k=k)
    if os.path.exists(f"{dA}/rctd_blocks.csv"): bA, gA, XA, eA = load(dA); arms.append(("AE", None, dA, bA, XA, eA))
    for phi in PHIS: arms.append((f"G{phi}", phi, None, binsY, None, expY))
    arms.append(("Ycp", None, None, binsY, None, expY)); arms.append(("Ymix", None, None, binsY, None, expY)); arms.append(("Gm", None, None, binsY, None, expY))
    for name, phi, d, b, X, e in arms:
        if X is None: X = regen(i, name, phi, b, genes, XY, cells_y, P, ptypes, real_prof, mix_pool)
        cs = measured(b); C = cell_counts(X, e, cs)
        if d is not None and os.path.exists(f"{d}/labels_transferred.parquet"):
            tl = pd.read_parquet(f"{d}/labels_transferred.parquet").set_index("label").cell_type
            if name == "Ynuc":
                tl2, _ = L.transfer_labels(X, e, cs, "L", genes); a = tl.reindex(cs).to_numpy(); bb = tl2.cell_type.to_numpy()
                chk["transfer_equal_Ynuc"] = bool(np.all((pd.isna(a) & pd.isna(bb)) | (a == bb)))
            ctype = tl.reindex(cs).to_numpy()
        else:
            tl2, _ = L.transfer_labels(X, e, cs, "L", genes); ctype = tl2.cell_type.to_numpy(); tl = pd.Series(ctype, index=cs)
        r = {"tissue": tissue, "k": k, "arm": name, "phi": phi, "n_cells": int(len(cs))}
        if name not in ("V", "AE"):
            st = cells_y.set_index("label").cell_type.reindex(cs).to_numpy(); hh = pd.notna(ctype); r["share_tl_eq_sim_type"] = float((ctype[hh] == st[hh]).mean())
        r.update(dispersion(C, ctype, types)); r["margin_med"], r["margin_per100_med"] = margin(C, gi, Llog)
        rbX = pd.read_csv(f"{d}/rctd_blocks.csv") if d is not None else rbY   # quadratini e nuclei del braccio stesso (V, AE); varianti: Ynuc
        okX = (rbX.spot_class.notna() & (rbX.spot_class != "reject") & (rbX.nuc_bins >= 4)).to_numpy()
        Bb = block_counts(b, X, rbX); ntb = np.where(rbX.nuc_bins.to_numpy() >= 4, tl.reindex(rbX.nuc_label.to_numpy()).to_numpy(), None)
        r["M5_proxy"], r["n_blocks_proxy"] = proxy_m5(Bb, gi, Llog, types, okX, ntb)
        r["M3_exact"] = m3(C, ctype, genes); r["M6_proxy"] = m6_proxy(Bb, gi, Llog, types, rbX)
        if d is not None:
            rbo = pd.read_csv(f"{d}/rctd_blocks.csv"); oko = (rbo.spot_class.notna() & (rbo.spot_class != "reject")).to_numpy()
            ky = (rbo.r8.astype(str) + " " + rbo.c8.astype(str)).to_numpy(); fto = pd.Series(np.where(oko, rbo["first"].to_numpy(), None), index=ky)
            nbo = np.concatenate([fto.reindex((rbo.r8.astype(str) + " " + (rbo.c8 + 1).astype(str)).to_numpy()).to_numpy(), fto.reindex(((rbo.r8 + 1).astype(str) + " " + rbo.c8.astype(str)).to_numpy()).to_numpy()])
            sfo = np.concatenate([fto.to_numpy(), fto.to_numpy()]); ppo = pd.notna(nbo) & pd.notna(sfo); r["M6_rctd"] = float((nbo[ppo] == sfo[ppo]).mean())
        if d is not None:
            rb = pd.read_csv(f"{d}/rctd_blocks.csv"); ok = (rb.spot_class.notna() & (rb.spot_class != "reject")).to_numpy()
            nt = pd.Series(np.where(rb.nuc_bins.to_numpy() >= 4, tl.reindex(rb.nuc_label).to_numpy(), None)); hn = ok & nt.notna().to_numpy() & nt.isin(types).to_numpy()
            r["M5_rctd"] = float((rb["first"].to_numpy()[hn] == nt.to_numpy()[hn]).mean()); r["M4_rctd"] = float((rb.spot_class[ok] == "singlet").mean())
            ll = np.asarray(Bb[hn][:, gi] @ Llog.T); r["proxy_eq_rctd_first"] = float((np.array(types, dtype=object)[ll.argmax(1)] == rb["first"].to_numpy()[hn]).mean())
        r.update(chk); rows.append(r); print(json.dumps({kk: (round(v, 4) if isinstance(v, float) else v) for kk, v in r.items()}), flush=True)
    return rows

if __name__ == "__main__":
    W, out = int(sys.argv[1]), sys.argv[2]
    with Pool(W) as pool: res = pool.map(one, range(len(UNITS)), chunksize=1)
    pd.DataFrame([r for rr in res for r in rr]).to_csv(out, index=False); print("written", out)
