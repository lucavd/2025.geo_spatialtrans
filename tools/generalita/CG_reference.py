"""tools/generalita/CG_reference.py - prova sul colon: riferimento RCTD e marcatori (docs/generalita/REGOLA_CG.md, «Riferimento della catena»).
Stessi passi e stesse costanti di tools/sonda/S3_reference.py (congelato, non importabile perche' e' uno script): UMI >= 20 sui geni comuni con
la sezione, tipi con almeno 25 cellule, al piu' 3000 cellule per tipo con numpy default_rng(SEED_REF), tipi in ordine alfabetico, marcatori =
primi 50 per lfc = log2((m_k + 0.1) / (media degli altri tipi + 0.1)) con m_k >= 1 (CP10k medio per tipo), due passate a blocchi di righe.
Cambia solo il lettore:
  --src hlca : HLCA core, ann_level_2, esclude tissue == 'nose', geni comuni con H2 (= H1). Controllo positivo: deve rifare S3_sonda/ref.
  --src flex : Chromium Flex CRC (Oliveira et al. 2025), Level1, tiene QCFilter == Keep e i pazienti di --patients, geni comuni con --features.
Uso: .venv/bin/python -B tools/generalita/CG_reference.py --src flex --out /mnt/micron/geo_spatialtrans/CG_run/ref \
       --features <filtered_feature_bc_matrix.h5 di P2 SR 3.0.0> --patients P3CRC,P3NAT,P4CRC"""
import sys, os, json, time, argparse, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio, h5py
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools/sonda")); import S3_common as C
A = "L"; N_MAX, MIN_CELLS, TOP, UMI_MIN, CH = 3000, 25, 50, 20, 20000
FLEX = f"{C.M}/S2.2/atlas/crc"; HLCA = f"{C.M}/ref_lung/HLCA_core_066943a2.h5ad"

def load_hlca():
    import anndata as ad
    ids2, nm2 = C.features(f"{C.bdir('H2', '002')}/filtered_feature_bc_matrix.h5"); ids1, _ = C.features(f"{C.bdir('H1', '002')}/filtered_feature_bc_matrix.h5")
    assert np.array_equal(ids1, ids2), "H1 and H2 feature lists differ"
    obs = ad.read_h5ad(HLCA, backed="r").obs[["ann_level_2", "tissue", "dataset", "assay"]].copy()
    with h5py.File(HLCA, "r") as h:
        rv = h["raw/var"]; rid = rv[rv.attrs["_index"]][:].astype(str); ip = h["raw/X/indptr"][:]; ng = int(h["raw/X"].attrs["shape"][1])
    ty = obs.ann_level_2.astype(str).to_numpy(); excl = (obs.tissue.astype(str) == "nose").to_numpy()
    meta = lambda pick: {"cell_id": [f"HLCA_{i}" for i in pick], "roi_id": "HLCA", "obs_name": obs.index.to_numpy()[pick], "dataset": obs.dataset.astype(str).to_numpy()[pick]}
    info = {"source": HLCA, "md5": C.md5(HLCA), "label": "ann_level_2", "n_cells_total": int(len(obs)), "n_nose_excluded": int(excl.sum())}
    return dict(F=HLCA, X="raw/X", ids2=ids2, nm2=nm2, rid=rid, ip=ip, ng=ng, ty=ty, excl=excl, meta=meta, info=info, info_tail={"n_genes_hlca": int(ng)})

def load_flex(features, patients):
    F = f"{FLEX}/crc_count_filtered_feature_bc_matrix.h5"; ids2, nm2 = C.features(features)
    with h5py.File(F, "r") as h:
        g = h["matrix"]; bc = g["barcodes"][:].astype(str); rid = g["features/id"][:].astype(str); ip = g["indptr"][:]; ng = int(g["shape"][0])
    m = pd.read_csv(f"{FLEX}/SingleCell_MetaData.csv.gz").set_index("Barcode").reindex(bc)
    assert m.Level1.notna().all() and len(bc) == len(set(bc)), "metadata do not cover every barcode"
    ty = m.Level1.astype(str).to_numpy(); pat = m.Patient.astype(str).to_numpy()
    excl = ~((m.QCFilter.astype(str).to_numpy() == "Keep") & np.isin(pat, patients))
    meta = lambda pick: {"cell_id": [f"FLEX_{i}" for i in pick], "roi_id": "FLEX", "obs_name": bc[pick], "dataset": pat[pick]}
    info = {"source": F, "md5": C.md5(F), "md5_meta": C.md5(f"{FLEX}/SingleCell_MetaData.csv.gz"), "label": "Level1", "patients": list(patients),
            "features": features, "n_cells_total": int(len(bc)), "n_excluded": int(excl.sum())}
    return dict(F=F, X="matrix", ids2=ids2, nm2=nm2, rid=rid, ip=ip, ng=ng, ty=ty, excl=excl, meta=meta, info=info, info_tail={"n_genes_flex": int(ng)})

def build(L, out):
    os.makedirs(out, exist_ok=True); t0 = time.time(); F, X, ids2, rid, ip, ng = L["F"], L["X"], L["ids2"], L["rid"], L["ip"], L["ng"]
    gpos = pd.Series(np.arange(len(ids2)), index=ids2); gi = gpos.reindex(rid).to_numpy()
    common_ids = [g for g in ids2 if g in set(rid)]; cpos = pd.Series(np.arange(len(common_ids)), index=common_ids)
    cmap = np.full(ng, -1, np.int64); okc = ~np.isnan(gi); cmap[np.flatnonzero(okc)] = cpos.reindex(rid[okc]).to_numpy()
    G = len(common_ids); ty_all = L["ty"]; n = len(ty_all); excl = L["excl"]
    def rows(h, r0, r1):
        d = h[f"{X}/data"][ip[r0]:ip[r1]]; ix = h[f"{X}/indices"][ip[r0]:ip[r1]]; c = cmap[ix]; k = c >= 0
        rr = np.repeat(np.arange(r1 - r0), np.diff(ip[r0:r1 + 1]))
        return sp.csr_matrix((d[k].astype(np.float64), (rr[k], c[k])), shape=(r1 - r0, G))
    umi = np.zeros(n)
    with h5py.File(F, "r") as h:
        for r0 in range(0, n, CH):
            r1 = min(n, r0 + CH); umi[r0:r1] = np.asarray(rows(h, r0, r1).sum(axis=1)).ravel()
    keep = (~excl) & (umi >= UMI_MIN)
    vc = pd.Series(ty_all[keep]).value_counts(); types = sorted(vc[vc >= MIN_CELLS].index); keep &= np.isin(ty_all, types)
    S = np.zeros((len(types), G)); cnt = np.zeros(len(types)); tix = pd.Series(np.arange(len(types)), index=types)
    with h5py.File(F, "r") as h:
        for r0 in range(0, n, CH):
            r1 = min(n, r0 + CH); kk = keep[r0:r1]
            if not kk.any(): continue
            Xc = rows(h, r0, r1)[kk]; N = sp.diags(1e4 / umi[r0:r1][kk]) @ Xc; t = tix.reindex(ty_all[r0:r1][kk]).to_numpy()
            Ind = sp.csr_matrix((np.ones(len(t)), (t, np.arange(len(t)))), shape=(len(types), len(t)))
            S += np.asarray((Ind @ N).todense()); cnt += np.bincount(t, minlength=len(types))
    means = S / cnt[:, None]
    rng = np.random.default_rng(C.SEED_REF); pick = []
    for ty in types:
        ix = np.flatnonzero(keep & (ty_all == ty)); pick.append(np.sort(rng.choice(ix, size=min(N_MAX, len(ix)), replace=False)))
    pick = np.sort(np.concatenate(pick))
    with h5py.File(F, "r") as h:
        Xr = sp.vstack([rows(h, int(i), int(i) + 1) for i in pick]).tocsr()
    assert np.allclose(np.asarray(Xr.sum(axis=1)).ravel(), umi[pick])
    md = L["meta"](pick)
    cells = pd.DataFrame({"cell_id": md["cell_id"], "cell_type": ty_all[pick], "umi": umi[pick], "roi_id": md["roi_id"],
                          "label": pick, "obs_name": md["obs_name"], "dataset": md["dataset"]})
    sio.mmwrite(f"{out}/ref_{A}_counts.mtx", Xr.T.tocsc().astype(np.int64))
    cells.to_csv(f"{out}/ref_{A}_cells.csv", index=False)
    pd.Series(common_ids).to_csv(f"{out}/ref_{A}_genes.tsv", index=False, header=False)
    name_of = pd.Series(L["nm2"], index=ids2); rows_m = []
    for k, ty in enumerate(types):
        other = np.delete(means, k, axis=0).mean(axis=0)
        lfc = np.log2((means[k] + 0.1) / (other + 0.1)); lfc[means[k] < 1] = -np.inf
        for r, g in enumerate(np.argsort(-lfc)[:TOP]):
            if np.isfinite(lfc[g]): rows_m.append({"cell_type": ty, "gene": common_ids[g], "gene_name": name_of[common_ids[g]], "rank": r + 1, "lfc": float(lfc[g]), "mean_type": float(means[k, g])})
    pd.DataFrame(rows_m).to_csv(f"{out}/markers_{A}.csv", index=False)
    info = dict(L["info"]); info.update({"n_pool": int(keep.sum()), "types_pool": {t: int(v) for t, v in vc.items()}, "types_ref": types, "n_ref": int(len(pick)),
                 "n_ref_by_type": cells.cell_type.value_counts().to_dict(), "n_genes_common": G, "n_genes_visium": int(len(ids2))})
    info.update(L["info_tail"]); info.update({"seed": C.SEED_REF, "sec": round(time.time() - t0, 1)})
    json.dump(info, open(f"{out}/ref_{A}.json", "w"), indent=1); print(json.dumps(info), flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--src", choices=["hlca", "flex"], required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--features"); ap.add_argument("--patients", default="P3CRC,P3NAT,P4CRC"); a = ap.parse_args()
    assert os.path.realpath(a.out) != os.path.realpath(C.REF), "refusing to overwrite the frozen lung reference"
    build(load_hlca() if a.src == "hlca" else load_flex(a.features, a.patients.split(",")), a.out)
