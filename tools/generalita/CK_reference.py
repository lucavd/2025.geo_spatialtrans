"""tools/generalita/CK_reference.py - costruzione 12: riferimenti RCTD di rene umano e fegato di ratto e cancello G-REF
(docs/costruzione/REGOLA_C11.md, «Riferimento dei tipi» e «Cancelli»). Corpo comune = CG_reference.build (costanti e seme di S3_reference.py:
UMI >= 20 sui geni comuni, tipi con almeno 25 cellule, al piu' 3000 cellule per tipo, marcatori = primi 50 per lfc con media >= 1 CP10k).
Cambiano solo i lettori:
  --src lake       : Lake et al. 2023 (doi 10.1038/s41586-023-05769-3), parte a singolo nucleo su CELLxGENE (collezione bcb61471, dataset
                     07854d9c), solo disease == normal, etichette subclass.l1, conteggi di raw/X (interi e non negativi, verificati su tutti i
                     valori; altrimenti si ferma), geni per ID Ensembl (indice di raw/var); dataset = donor_id.
  --src pouyabahar : Pouyabahar et al. 2023 (doi 10.1016/j.isci.2023.108213), mappa TLH della UCSC Cell Browser (rat-liver-atlas/tlh: 4 ratti,
                     23 036 cellule, 17 cluster); cluster -> 6 tipi degli autori da CK_liver_clusters.tsv; dataset = sample_name (ratto).
                     Conteggi GREZZI (decisione di Luca, 2026-12-07): matrici di GEO GSE220075 (GSM6784658-61, «strained», senza barcode ne'
                     feature), righe nell'ordine del file delle feature della stessa serie (GSM7699565, stesso riferimento custom_6.0.98, Cell
                     Ranger 3.1.0), cellule UCSC appaiate alle goccioline per contenuto (--match, sotto). Geni grezzi tradotti in ID di ratto
                     per simbolo con le feature della sezione; simboli doppi (nel pannello o fra i geni grezzi) o mancanti tolti. HDF5 CSR
                     cellule x geni (gruppo X) in CK_run/atlas/liver/tlh_raw_csr.h5, solo cellule appaiate.
  --src pouyabahar_sct : la stessa mappa con conteggi = round(expm1(matrice UCSC)) (scarto massimo registrato); la matrice UCSC e' fatta di
                     conteggi corretti da SCTransform, non grezzi (erratum di C12): resta solo per memoria, in CK_run/liver/ref_sct.
  --src hlca       : controllo positivo, CG_reference.load_hlca: deve rifare S3_sonda/ref (md5 identici).
  --match          : appaiamento per contenuto, per ratto: profilo binario dei geni non nulli di ogni cellula UCSC (= nFeature_RNA) portato
                     sulle righe grezze per simbolo (nomi di Read10X: make.unique, poi '_' -> '-', come in contamination_removal.R degli
                     autori; simboli non mappabili saltati); una gocciolina e' candidata se contiene tutti i geni non nulli della cellula;
                     appaiamento accettato solo se la candidata e' unica e non e' reclamata da due cellule. Controllo negativo: stesso
                     procedimento con l'ordine dei geni rimescolato (seme SEED_SHUF). Scrive geo/match.csv e geo/match.json.
  --gate FILE      : cancello G-REF dai tre riferimenti costruiti (legge solo i file dei riferimenti e i metadati delle fonti).
Dalle sezioni sigillate si leggono solo /matrix/features/id e /matrix/features/name (S3_common.features); mai barcodes, data, indices.
Uso: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python -B tools/generalita/CK_reference.py --src lake --out /mnt/micron/geo_spatialtrans/CK_run/kidney/ref
     .venv/bin/python -B tools/generalita/CK_reference.py --gate results/generalita/CK/G-REF.json"""
import sys, os, json, gzip, hashlib, argparse, numpy as np, pandas as pd, scipy.sparse as sp, h5py
sys.path.insert(0, os.path.expanduser("~/2025.geo_spatialtrans/tools/generalita")); import CG_reference as CGR
C = CGR.C
CK = f"{C.M}/CK_run"; HOLD = f"{C.M}/data_holdout"; HERE = os.path.dirname(os.path.abspath(__file__))
FEAT = {t: f"{HOLD}/{s}/binned_outputs_x/binned_outputs/square_002um/filtered_feature_bc_matrix.h5"
        for t, s in (("kidney", "HumanKidney_FFPE_SR401"), ("liver", "RatLiver_6p5mm_SR410"))}
LAKE_DIR = f"{CK}/atlas/kidney"; LAKE = f"{LAKE_DIR}/lake2023_snRNA_07854d9c.h5ad"; LAKE_COLL = f"{LAKE_DIR}/collection_bcb61471.json"
LAKE_URL = "https://datasets.cellxgene.cziscience.com/5dc03d39-ac5f-49e1-8630-a64d2e6e293b.h5ad"
LAKE_API = "https://api.cellxgene.cziscience.com/curation/v1/collections/bcb61471-2a44-4d00-a0af-ff085512674c"
TLH_DIR = f"{CK}/atlas/liver"; TLH_URL = "https://cells.ucsc.edu/rat-liver-atlas/tlh"; TLH_H5 = f"{TLH_DIR}/tlh_counts_csr.h5"
TLH_SRC = ("exprMatrix.tsv.gz", "meta.tsv", "desc.json", "dataset.json"); CLUSTERS = f"{HERE}/CK_liver_clusters.tsv"
GEO_DIR = f"{TLH_DIR}/geo"; GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/samples"; RAW_H5 = f"{TLH_DIR}/tlh_raw_csr.h5"
GEO_MTX = {"rat_DA_01_reseq": "GSM6784658_RAT_SHAM_DA_M_10WK_004_strained_matrix.mtx.gz",  # reseq = DA_M_10WK_004 (contamination_removal.R, riga 7)
           "rat_DA_M_10WK_003": "GSM6784659_RAT_SHAM_DA_M_10WK_003_strained_matrix.mtx.gz",
           "rat_Lew_01": "GSM6784660_RAT_SHAM_LEW_M_13WK_001_strained_matrix.mtx.gz",
           "rat_Lew_02": "GSM6784661_RAT_SHAM_LEW_M_13WK_002_strained_matrix.mtx.gz"}
GEO_FEAT = f"{GEO_DIR}/GSM7699565_SingleNuc_DA_SHAM003_CST_3pr_v3_filtered_matrix_features.tsv.gz"
MATCH_CSV, MATCH_JSON = f"{GEO_DIR}/match.csv", f"{GEO_DIR}/match.json"
SEED_SHUF, MATCH_MIN, CH_MATCH, ERRATUM = 20261207, 0.99, 1000, ("UCSC matrix was SCTransform-corrected counts; raw GEO counts used "
                                                                 "(PI decision 2026-12-07)")
OUT = {"hlca": f"{CK}/ref_hlca_check", "lake": f"{CK}/kidney/ref", "pouyabahar": f"{CK}/liver/ref", "pouyabahar_sct": f"{CK}/liver/ref_sct"}
FILES_MD5 = ("ref_L_counts.mtx", "ref_L_cells.csv", "ref_L_genes.tsv", "markers_L.csv")  # come G-REF di CG; ref_L.json confrontato senza «sec»
INT_TOL, CH_INT, CH_TSV, MIN_TYPES_K, N_TYPES_L, MIN_GENES, MIN_MARKERS = 1e-6, 50_000_000, 500, 8, 6, 5000, 25

def feat_digest(ids, names):
    """md5 del contenuto della lista delle feature (ID e nomi): il file h5 della sezione non si legge per intero."""
    return hashlib.md5(("\n".join(ids) + "\n#\n" + "\n".join(names)).encode()).hexdigest()

def load_lake():
    import anndata as ad
    ids2, nm2 = C.features(FEAT["kidney"])
    obs = ad.read_h5ad(LAKE, backed="r").obs[["subclass.l1", "disease", "donor_id", "suspension_type"]].copy()
    with h5py.File(LAKE, "r") as h:
        assert "raw" in h and "X" in h["raw"], "raw/X absent: stop (reserve atlas is a decision of the lead)"
        rv = h["raw/var"]; rid = rv[rv.attrs["_index"]][:].astype(str); ip = h["raw/X/indptr"][:]; ng = int(h["raw/X"].attrs["shape"][1])
        D = h["raw/X/data"]; nonint, neg, dmax = 0, 0, 0.0
        for a in range(0, D.shape[0], CH_INT):
            d = D[a:a + CH_INT].astype(np.float64); r = np.abs(d - np.round(d))
            nonint += int((r > 0).sum()); neg += int((d < 0).sum()); dmax = max(dmax, float(r.max(initial=0.0)))
    assert nonint == 0 and neg == 0, f"raw/X is not integer counts ({nonint} non-integer, {neg} negative): stop"
    assert len(set(rid)) == len(rid) and len(ip) == len(obs) + 1, "raw/var index not unique or raw/X rows != obs"
    ty = obs["subclass.l1"].astype(str).to_numpy(); don = obs.donor_id.astype(str).to_numpy(); excl = obs.disease.astype(str).to_numpy() != "normal"
    meta = lambda pick: {"cell_id": [f"LAKE_{i}" for i in pick], "roi_id": "LAKE", "obs_name": obs.index.to_numpy()[pick], "dataset": don[pick]}
    info = {"source": LAKE, "url": LAKE_URL, "api": LAKE_API, "doi": "10.1038/s41586-023-05769-3", "md5": C.md5(LAKE), "md5_collection_json": C.md5(LAKE_COLL),
            "label": "subclass.l1", "keep": "disease == normal", "features": FEAT["kidney"], "features_digest": feat_digest(ids2, nm2),
            "n_cells_total": int(len(obs)), "n_excluded": int(excl.sum()), "n_normal": int((~excl).sum()), "n_donors_normal": int(pd.unique(don[~excl]).size),
            "suspension_normal": {k: int(v) for k, v in obs.suspension_type.astype(str)[~excl].value_counts().items()},
            "types_normal": {k: int(v) for k, v in pd.Series(ty[~excl]).value_counts().items()},
            "raw_nonint": nonint, "raw_neg": neg, "raw_maxdev": dmax, "n_rid_ensg": int(np.char.startswith(rid.astype(str), "ENSG").sum())}
    return dict(F=LAKE, X="raw/X", ids2=ids2, nm2=nm2, rid=rid, ip=ip, ng=ng, ty=ty, excl=excl, meta=meta, info=info, info_tail={"n_genes_lake": int(ng)})

def tlh_parse():
    """matrice UCSC della TLH (geni x cellule, log1p): simboli, cellule e valori non nulli (gene, cellula, round(expm1(x))), con lo scarto
    max |expm1(x) - round(expm1(x))| e il minimo dei non nulli."""
    src = f"{TLH_DIR}/exprMatrix.tsv.gz"
    with gzip.open(src, "rt") as fh: cells = np.array(fh.readline().rstrip("\n").split("\t")[1:])
    syms, gg, cc, kk, dmax, xmin, nnz = [], [], [], [], 0.0, np.inf, 0
    for ch in pd.read_csv(src, sep="\t", index_col=0, chunksize=CH_TSV, float_precision="round_trip"):
        assert np.array_equal(ch.columns.to_numpy().astype(str), cells), "column order changed inside the matrix"
        V = ch.to_numpy(np.float64); r, c = np.nonzero(V); x = V[r, c]; e = np.expm1(x); k = np.round(e)
        if len(x): dmax = max(dmax, float(np.abs(e - k).max())); xmin = min(xmin, float(x.min()))
        gg.append(r + len(syms)); cc.append(c); kk.append(k.astype(np.int64)); syms += ch.index.astype(str).tolist(); nnz += len(x)
    return np.array(syms), cells, np.concatenate(gg), np.concatenate(cc), np.concatenate(kk), dmax, xmin, nnz

def tlh_counts():
    """(solo memoria, --src pouyabahar_sct) matrice UCSC -> HDF5 CSR cellule x geni tradotti, conteggi round(expm1(x)); una volta sola.
    Lo scarto max si misura su tutti i valori non nulli, anche dei geni poi tolti."""
    md5s = {f: C.md5(f"{TLH_DIR}/{f}") for f in TLH_SRC}; ids2, nm2 = C.features(FEAT["liver"]); fd = feat_digest(ids2, nm2)
    if os.path.exists(TLH_H5):
        with h5py.File(TLH_H5, "r") as h: a = json.loads(h.attrs["info"])
        assert a["md5"] == md5s and a["features_digest"] == fd, "TLH sources or section features changed after the HDF5 was written"
        return a
    syms, cells, gg, cc, kk, dmax, xmin, nnz = tlh_parse()
    nm = pd.Series(nm2); dup_panel = nm.duplicated(keep=False).to_numpy(); id_of = pd.Series(ids2[~dup_panel], index=nm2[~dup_panel])
    sm = pd.Series(syms); dup_mat = sm.duplicated(keep=False).to_numpy(); in_dup_panel = np.isin(syms, nm2[dup_panel])
    missing = ~np.isin(syms, nm2); keepg = ~(dup_mat | in_dup_panel | missing)
    gk = np.flatnonzero(keepg); newg = np.full(len(syms), -1, np.int64); newg[gk] = np.arange(len(gk)); m = newg[gg] >= 0
    X = sp.csr_matrix((kk[m], (cc[m], newg[gg[m]])), shape=(len(cells), len(gk))); X.sum_duplicates(); X.sort_indices()
    tot_all = np.bincount(cc, weights=kk, minlength=len(cells)); nfeat = np.bincount(cc, minlength=len(cells))
    mt = pd.read_csv(f"{TLH_DIR}/meta.tsv", sep="\t", dtype=str).set_index("Cell").reindex(cells)
    nc = pd.to_numeric(mt.nCount_RNA.str.strip()).to_numpy(); nf = pd.to_numeric(mt.nFeature_RNA.str.strip()).to_numpy()
    a = {"md5": md5s, "url": TLH_URL, "features": FEAT["liver"], "features_digest": fd, "n_genes_matrix": int(len(syms)), "n_cells": int(len(cells)),
         "n_nonzero": int(nnz), "x_min_nonzero": xmin, "integer_maxdev": dmax, "n_genes_kept": int(len(gk)), "n_dropped_dup_matrix": int(dup_mat.sum()),
         "n_dropped_dup_panel": int((in_dup_panel & ~dup_mat).sum()), "n_dropped_missing": int((missing & ~dup_mat).sum()),
         "n_panel_names_duplicated": int(dup_panel.sum()), "umi_all_genes_median": float(np.median(tot_all)),
         "umi_all_genes_q05_q95": [float(v) for v in np.quantile(tot_all, [0.05, 0.95])],
         "meta_nCount_RNA_median": float(np.nanmedian(nc)), "frac_cells_nnz_eq_nFeature_RNA": float(np.mean(nfeat == nf)),
         "frac_cells_sum_eq_round_nCount_RNA": float(np.mean(np.abs(tot_all - nc) < 0.5))}
    tmp = TLH_H5 + ".part"
    with h5py.File(tmp, "w") as h:
        g = h.create_group("X"); g.attrs["shape"] = np.array(X.shape, np.int64); g.attrs["encoding-type"] = "csr_matrix"
        for nmk, arr in (("data", X.data.astype(np.int32)), ("indices", X.indices.astype(np.int32)), ("indptr", X.indptr.astype(np.int64))):
            g.create_dataset(nmk, data=arr, track_times=False)
        h.create_dataset("genes/id", data=id_of.reindex(syms[gk]).to_numpy().astype("S"), track_times=False)
        h.create_dataset("genes/symbol", data=syms[gk].astype("S"), track_times=False)
        h.create_dataset("cells/obs_name", data=cells.astype("S"), track_times=False); h.attrs["info"] = json.dumps(a)
    os.replace(tmp, TLH_H5); return a

def tlh_meta(cells):
    """meta.tsv della UCSC nell'ordine dato: cluster (17), tipo (6, da CK_liver_clusters.tsv), ratto, nCount_RNA, nFeature_RNA."""
    cl = pd.read_csv(CLUSTERS, sep="\t", dtype=str); assert cl.cluster.is_unique and cl.cell_type.nunique() == N_TYPES_L, "cluster table malformed"
    mt = pd.read_csv(f"{TLH_DIR}/meta.tsv", sep="\t", dtype=str).set_index("Cell").reindex(cells); clu = mt.cluster.str.strip()
    assert clu.notna().all() and set(clu) == set(cl.cluster), "cluster table does not match the cell browser clusters"
    return pd.DataFrame({"cluster": clu.to_numpy(), "cell_type": clu.map(cl.set_index("cluster").cell_type).to_numpy().astype(str),
                         "rat": mt.sample_name.str.strip().to_numpy().astype(str), "nCount_RNA": pd.to_numeric(mt.nCount_RNA.str.strip()).to_numpy(),
                         "nFeature_RNA": pd.to_numeric(mt.nFeature_RNA.str.strip()).to_numpy()}, index=pd.Index(cells, name="Cell"))

def tlh_loader(H5, extra):
    """dizionario L di CG_reference.build per un HDF5 CSR della TLH (cellule x geni con ID di ratto della sezione)."""
    ids2, nm2 = C.features(FEAT["liver"])
    with h5py.File(H5, "r") as h:
        cells = h["cells/obs_name"][:].astype(str); rid = h["genes/id"][:].astype(str); ip = h["X/indptr"][:]; ng = int(h["X"].attrs["shape"][1])
    m = tlh_meta(cells); ty = m.cell_type.to_numpy(); rat = m.rat.to_numpy(); excl = np.zeros(len(ty), bool)
    meta = lambda pick: {"cell_id": [f"TLH_{i}" for i in pick], "roi_id": "TLH", "obs_name": cells[pick], "dataset": rat[pick]}
    info = {"source": H5, "md5": C.md5(H5), "doi": "10.1016/j.isci.2023.108213", "label": "cluster -> cell_type (CK_liver_clusters.tsv)",
            "md5_clusters_tsv": C.md5(CLUSTERS), **extra, "n_cells_total": int(len(ty)), "n_excluded": 0, "n_rats": int(pd.unique(rat).size),
            "n_clusters": int(m.cluster.nunique()), "cells_by_cluster": {k: int(v) for k, v in m.cluster.value_counts().items()},
            "types_all": {k: int(v) for k, v in pd.Series(ty).value_counts().items()}}
    return dict(F=H5, X="X", ids2=ids2, nm2=nm2, rid=rid, ip=ip, ng=ng, ty=ty, excl=excl, meta=meta, info=info, info_tail={"n_genes_tlh": int(ng)})

def load_pouyabahar_sct():
    return tlh_loader(TLH_H5, {"tlh": tlh_counts(), "erratum": "SCTransform-corrected counts, kept for the record only"})

def r_make_unique(v):
    """make.unique di R (Read10X, gene.column = 2): i doppioni prendono .1, .2, ... nell'ordine in cui compaiono."""
    seen, cnt, first, out = set(v), {}, set(), []
    for x in v:
        if x not in first: first.add(x); out.append(x); continue
        k = cnt.get(x, 0)
        while True:
            k += 1; y = f"{x}.{k}"
            if y not in seen: break
        cnt[x] = k; seen.add(y); out.append(y)
    return out

def geo_features():
    f = pd.read_csv(GEO_FEAT, sep="\t", header=None, dtype=str); return f[0].to_numpy(), f[1].to_numpy()

G = {}  # stato condiviso con i processi figli (fork)

def _match_rat(rat):
    """un ratto: candidate = goccioline che contengono tutti i geni non nulli mappati della cellula (sovrapposizione == n mappati)."""
    import scipy.io as sio
    sel = np.flatnonzero(G["rat"] == rat); loc = np.full(len(G["rat"]), -1, np.int64); loc[sel] = np.arange(len(sel)); path = f"{GEO_DIR}/{GEO_MTX[rat]}"
    with gzip.open(path, "rt") as fh: field = fh.readline().split()[3]
    R = sio.mmread(path).tocsc(); assert R.shape[0] == G["n_raw"], "raw matrix rows != features file rows"
    d = R.data.astype(np.float64); maxdev = float(np.abs(d - np.round(d)).max()); neg = int((d < 0).sum()); del d
    tot = np.asarray(R.sum(axis=0)).ravel(); nnzd = np.diff(R.indptr)
    Rb = sp.csc_matrix((np.ones(R.nnz, np.int32), R.indices, R.indptr), shape=R.shape)
    res = {"rat": rat, "file": GEO_MTX[rat], "field": field, "shape": [int(v) for v in R.shape], "nnz": int(R.nnz), "maxdev": maxdev, "neg": neg}
    m = loc[G["cc"]] >= 0; keep = None
    for tag in ("true", "shuffled"):
        rows = G[f"rows_{tag}"][G["gg"][m]]; cl = loc[G["cc"][m]]; k = rows >= 0
        Cb = sp.csr_matrix((np.ones(int(k.sum()), np.int32), (cl[k], rows[k])), shape=(len(sel), G["n_raw"])); nm = np.diff(Cb.indptr)
        cand = np.flatnonzero(nnzd >= max(1, int(nm.min()))); Rc = Rb[:, cand].tocsr()
        ncand = np.zeros(len(sel), np.int64); drop = np.full(len(sel), -1, np.int64)
        for a in range(0, len(sel), CH_MATCH):
            b = min(len(sel), a + CH_MATCH); O = (Cb[a:b] @ Rc).tocoo(); hit = O.data == nm[a + O.row]; r_, c_ = O.row[hit], O.col[hit]
            ncand[a:b] = np.bincount(r_, minlength=b - a); one = ncand[a + r_] == 1; drop[a + r_[one]] = cand[c_[one]]
        ok = drop >= 0; vc = np.bincount(drop[ok], minlength=R.shape[1]); twice = ok & (vc[np.maximum(drop, 0)] > 1); uniq = ok & ~twice
        res[tag] = {"n_cells": int(len(sel)), "n_unique": int(uniq.sum()), "n_zero_candidates": int((ncand == 0).sum()),
                    "n_multi_candidates": int((ncand > 1).sum()), "n_claimed_twice": int(twice.sum()), "n_mapped_min": int(nm.min()),
                    "n_candidate_droplets": int(len(cand))}
        if tag == "true": keep = (np.where(uniq, drop, -1), ncand, nm)
    dr, ncand, nm = keep; mm = dr >= 0
    df = pd.DataFrame({"cell_idx": sel, "rat": rat, "droplet": dr, "n_candidates": ncand, "n_mapped": nm,
                       "raw_total": np.where(mm, tot[np.maximum(dr, 0)], -1).astype(np.int64), "raw_nnz": np.where(mm, nnzd[np.maximum(dr, 0)], -1)})
    return res, df

def match():
    """--match: appaiamento per contenuto delle 23 036 cellule UCSC alle goccioline grezze di GEO, con i controlli; scrive match.csv e match.json."""
    import multiprocessing as mp
    syms, cells, gg, cc, kk, dmax, xmin, nnz = tlh_parse(); fid, fnm = geo_features()
    seu = pd.Series(r_make_unique(list(fnm))).str.replace("_", "-", regex=False); oks = ~seu.duplicated(keep=False).to_numpy()
    row_of = pd.Series(np.flatnonzero(oks), index=seu[oks].to_numpy())
    rows_true = row_of.reindex(syms).fillna(-1).astype(np.int64).to_numpy()
    perm = np.random.default_rng(SEED_SHUF).permutation(len(fid)); rows_shuf = np.where(rows_true >= 0, perm[np.maximum(rows_true, 0)], -1)
    mt = tlh_meta(cells); assert set(mt.rat) == set(GEO_MTX), "rats of meta.tsv differ from the GEO samples"
    nnz_cell = np.bincount(cc, minlength=len(cells)); skipped = np.bincount(cc, weights=(rows_true[gg] < 0), minlength=len(cells))
    G.update(rat=mt.rat.to_numpy(), gg=gg, cc=cc, n_raw=len(fid), rows_true=rows_true, rows_shuffled=rows_shuf)
    with mp.get_context("fork").Pool(len(GEO_MTX)) as p: out = p.map(_match_rat, list(GEO_MTX))
    df = pd.concat([o[1] for o in out]).sort_values("cell_idx").reset_index(drop=True); assert np.array_equal(df.cell_idx, np.arange(len(cells)))
    df.insert(0, "Cell", cells); assert np.array_equal(df.rat.to_numpy(), mt.rat.to_numpy()); df = df.join(mt.drop(columns="rat").reset_index(drop=True)); df["ucsc_nnz"] = nnz_cell; df["n_skipped_unmapped"] = skipped.astype(np.int64)
    mm = df.droplet.to_numpy() >= 0; r = df.raw_total[mm] / df.nCount_RNA[mm]; n_shuf = sum(o[0]["shuffled"]["n_unique"] for o in out)
    s = {"share_unique": float(mm.mean()), "n_matched": int(mm.sum()), "n_cells": int(len(df)),
         "share_raw_total_ge_nCount": float((df.raw_total[mm] >= df.nCount_RNA[mm]).mean()),
         "share_raw_nnz_ge_nFeature": float((df.raw_nnz[mm] >= df.nFeature_RNA[mm]).mean()),
         "ratio_raw_total_over_nCount_q": dict(zip(["min", "q05", "median", "q95", "max"], [float(v) for v in np.quantile(r, [0, .05, .5, .95, 1])])),
         "shuffled_n_unique": int(n_shuf), "shuffled_share": float(n_shuf / len(df)),
         "unmatched_by_type": {k: int(v) for k, v in df.cell_type[~mm].value_counts().items()},
         "ucsc_nnz_eq_nFeature_share": float((nnz_cell == df.nFeature_RNA.to_numpy()).mean()),
         "n_ucsc_symbols": int(len(syms)), "n_ucsc_symbols_unmapped": int((rows_true < 0).sum()),
         "skipped_nonzeros_per_cell_median": float(np.median(skipped)), "raw_integer_maxdev": max(o[0]["maxdev"] for o in out),
         "raw_negative": int(sum(o[0]["neg"] for o in out))}
    s["pass"] = bool(s["share_unique"] >= MATCH_MIN and s["share_raw_total_ge_nCount"] == 1.0 and s["share_raw_nnz_ge_nFeature"] == 1.0
                     and s["shuffled_share"] < 1 - MATCH_MIN and s["raw_integer_maxdev"] == 0.0 and s["raw_negative"] == 0)
    res = {"method": "content match, REGOLA_C11 erratum (PI decision 2026-12-07)", "summary": s, "per_rat": [o[0] for o in out], "seed_shuffle": SEED_SHUF,
           "features_file": GEO_FEAT, "features_url": f"{GEO_URL}/GSM7699nnn/GSM7699565/suppl/{os.path.basename(GEO_FEAT)}", "md5_features": C.md5(GEO_FEAT),
           "md5_mtx": {f: C.md5(f"{GEO_DIR}/{f}") for f in GEO_MTX.values()},
           "urls_mtx": {f: f"{GEO_URL}/GSM6784nnn/{f[:10]}/suppl/{f}" for f in GEO_MTX.values()}, "md5_ucsc_matrix": C.md5(f"{TLH_DIR}/exprMatrix.tsv.gz")}
    df.to_csv(MATCH_CSV, index=False); json.dump(res, open(MATCH_JSON, "w"), indent=1); print(json.dumps(s), flush=True)

def tlh_raw():
    """HDF5 CSR cellule x geni con i conteggi grezzi di GEO delle sole cellule appaiate (ordine UCSC); geni grezzi tradotti per simbolo con le
    feature della sezione (simboli doppi fra i geni grezzi o nel pannello, o mancanti, tolti); una volta sola."""
    import scipy.io as sio
    mj = json.load(open(MATCH_JSON)); assert mj["summary"]["pass"], "content match failed its controls: no raw reference"
    md5s = {"match_json": C.md5(MATCH_JSON), "match_csv": C.md5(MATCH_CSV), **mj["md5_mtx"], "features": C.md5(GEO_FEAT)}
    ids2, nm2 = C.features(FEAT["liver"]); fd = feat_digest(ids2, nm2)
    if os.path.exists(RAW_H5):
        with h5py.File(RAW_H5, "r") as h: a = json.loads(h.attrs["info"])
        same = {k: v for k, v in a["md5"].items() if k != "match_json"} == {k: v for k, v in md5s.items() if k != "match_json"}
        assert same and a["features_digest"] == fd, "GEO sources, match or section features changed after the HDF5 was written"  # match.json: --diag vi aggiunge numeri
        return a
    df = pd.read_csv(MATCH_CSV); df = df[df.droplet >= 0]; fid, fnm = geo_features()
    nm = pd.Series(nm2); dup_panel = nm.duplicated(keep=False).to_numpy(); id_of = pd.Series(ids2[~dup_panel], index=nm2[~dup_panel])
    dup_raw = pd.Series(fnm).duplicated(keep=False).to_numpy(); in_dup_panel = np.isin(fnm, nm2[dup_panel]); missing = ~np.isin(fnm, nm2)
    gk = np.flatnonzero(~(dup_raw | in_dup_panel | missing)); parts, dmax = [], 0.0
    for rat, f in GEO_MTX.items():
        R = sio.mmread(f"{GEO_DIR}/{f}").tocsc(); sub = df[df.rat == rat]
        P = R[:, sub.droplet.to_numpy()]; assert np.array_equal(np.asarray(P.sum(axis=0)).ravel(), sub.raw_total.to_numpy())
        d = P.data.astype(np.float64); dmax = max(dmax, float(np.abs(d - np.round(d)).max())); parts.append((sub.index.to_numpy(), P[gk, :].T.tocsr()))
    order = np.argsort(np.concatenate([p[0] for p in parts])); X = sp.vstack([p[1] for p in parts]).tocsr()[order]; X.sort_indices()
    df = df.sort_index(); cells = df.Cell.to_numpy()  # stesso ordine delle righe di X (indice di match.csv crescente = ordine UCSC)
    a = {"md5": md5s, "features": FEAT["liver"], "features_digest": fd, "match_share": mj["summary"]["share_unique"], "n_cells": int(X.shape[0]),
         "n_genes_raw": int(len(fid)), "n_genes_kept": int(len(gk)), "n_dropped_dup_raw": int(dup_raw.sum()),
         "n_dropped_dup_panel": int((in_dup_panel & ~dup_raw).sum()), "n_dropped_missing": int((missing & ~dup_raw & ~in_dup_panel).sum()),
         "integer_maxdev": dmax, "umi_all_genes_median": float(np.median(df.raw_total)), "umi_all_genes_q05_q95": [float(v) for v in np.quantile(df.raw_total, [.05, .95])]}
    tmp = RAW_H5 + ".part"
    with h5py.File(tmp, "w") as h:
        g = h.create_group("X"); g.attrs["shape"] = np.array(X.shape, np.int64); g.attrs["encoding-type"] = "csr_matrix"
        for nmk, arr in (("data", X.data.astype(np.int32)), ("indices", X.indices.astype(np.int32)), ("indptr", X.indptr.astype(np.int64))):
            g.create_dataset(nmk, data=arr, track_times=False)
        h.create_dataset("genes/id", data=id_of.reindex(fnm[gk]).to_numpy().astype("S"), track_times=False)
        h.create_dataset("genes/symbol", data=fnm[gk].astype("S"), track_times=False); h.create_dataset("genes/raw_id", data=fid[gk].astype("S"), track_times=False)
        h.create_dataset("cells/obs_name", data=cells.astype("S"), track_times=False); h.attrs["info"] = json.dumps(a)
    os.replace(tmp, RAW_H5); return a

def _diag_rat(rat):
    import scipy.io as sio
    R = sio.mmread(f"{GEO_DIR}/{GEO_MTX[rat]}").tocsc(); sub = G["df"][G["df"].rat == rat]; P = R[:, sub.droplet.to_numpy()].tocsr()
    tot = lambda mask: np.asarray(P[np.flatnonzero(mask), :].sum(axis=0)).ravel().astype(np.int64)
    return pd.DataFrame({"i": sub.index, "all": tot(np.ones(R.shape[0], bool)), "ucsc": tot(G["in_ucsc"]), "mt": tot(G["is_mt"]),
                         "not_ucsc": tot(~G["in_ucsc"]), "panel": tot(G["in_panel"])})

def ratio_diag():
    """--diag (senza ricostruire nulla): da dove viene raw_total / nCount_RNA ~ 2,7. Per le cellule appaiate: (a) totale grezzo sui soli geni
    della matrice UCSC / nCount_RNA; (b) quota dei conteggi grezzi su geni mitocondriali (nomi mt-*, senza distinzione di maiuscole) e su geni
    assenti dalla matrice UCSC; (c) totale grezzo sui geni comuni con il pannello (stessa traduzione di tlh_raw) / nCount_RNA. In match.json."""
    import multiprocessing as mp
    mj = json.load(open(MATCH_JSON)); df = pd.read_csv(MATCH_CSV); df = df[df.droplet >= 0]; fid, fnm = geo_features()
    with gzip.open(f"{TLH_DIR}/exprMatrix.tsv.gz", "rt") as fh: next(fh); syms = [ln.split("\t", 1)[0] for ln in fh]
    seu = pd.Series(r_make_unique(list(fnm))).str.replace("_", "-", regex=False); oks = ~seu.duplicated(keep=False).to_numpy()
    in_ucsc = np.isin(seu.to_numpy(), syms) & oks; is_mt = pd.Series(fnm).str.lower().str.startswith("mt-").to_numpy()
    ids2, nm2 = C.features(FEAT["liver"]); nm = pd.Series(nm2); dup_panel = nm.duplicated(keep=False).to_numpy()
    dup_raw = pd.Series(fnm).duplicated(keep=False).to_numpy(); in_panel = ~(dup_raw | np.isin(fnm, nm2[dup_panel]) | ~np.isin(fnm, nm2))
    G.update(df=df, in_ucsc=in_ucsc, is_mt=is_mt, in_panel=in_panel)
    with mp.get_context("fork").Pool(len(GEO_MTX)) as p: out = p.map(_diag_rat, list(GEO_MTX))
    t = pd.concat(out).set_index("i").loc[df.index]; assert np.array_equal(t["all"].to_numpy(), df.raw_total.to_numpy())
    nc = df.nCount_RNA.to_numpy(); q = lambda v: dict(zip(["q05", "median", "q95"], [float(x) for x in np.quantile(v, [.05, .5, .95])]))
    d = {"n_cells": int(len(df)), "n_genes_ucsc_rows": int(in_ucsc.sum()), "n_genes_mt": int(is_mt.sum()), "mt_genes": list(fnm[is_mt]),
         "n_mt_in_ucsc": int((is_mt & in_ucsc).sum()), "n_genes_panel": int(in_panel.sum()),
         "a_raw_ucsc_genes_over_nCount": q(t.ucsc.to_numpy() / nc), "b_share_raw_on_mt": q(t.mt.to_numpy() / t["all"].to_numpy()),
         "b_share_raw_on_genes_not_in_ucsc": q(t.not_ucsc.to_numpy() / t["all"].to_numpy()), "c_raw_panel_genes_over_nCount": q(t.panel.to_numpy() / nc),
         "raw_all_genes_over_nCount": q(t["all"].to_numpy() / nc)}
    mj["ratio_diagnostic"] = d; json.dump(mj, open(MATCH_JSON, "w"), indent=1); print(json.dumps({k: v for k, v in d.items() if k != "mt_genes"}), flush=True)

def load_pouyabahar():
    return tlh_loader(RAW_H5, {"raw": tlh_raw(), "match": json.load(open(MATCH_JSON))["summary"], "erratum": ERRATUM})

def gate(path):
    """G-REF (REGOLA_C11): controllo positivo HLCA, tipi, geni comuni, marcatori per tipo, interi del fegato; esito per tessuto."""
    chk = []
    def add(name, value, ok, need): chk.append({"check": name, "value": value, "required": need, "pass": bool(ok)})
    for f in FILES_MD5:
        a, b = C.md5(f"{OUT['hlca']}/{f}"), C.md5(f"{C.REF}/{f}"); add(f"hlca_md5_identical:{f}", {"rebuilt": a, "frozen": b}, a == b, "identical")
    ja, jb = [json.load(open(f"{d}/ref_L.json")) for d in (OUT["hlca"], C.REF)]; [j.pop("sec", None) for j in (ja, jb)]
    add("hlca_json_identical_except_sec", ja == jb, ja == jb, "identical")
    ok = {"hlca": all(c["pass"] for c in chk)}; facts = {}
    for t, s in (("kidney", "lake"), ("liver", "pouyabahar")):
        j = json.load(open(f"{OUT[s]}/ref_L.json")); mk = pd.read_csv(f"{OUT[s]}/markers_L.csv"); n0 = len(chk)
        per = mk.cell_type.value_counts().reindex(j["types_ref"], fill_value=0); nt = len(j["types_ref"])
        if t == "kidney": add("kidney_types", nt, nt >= MIN_TYPES_K, f">= {MIN_TYPES_K}")
        else: add("liver_types", nt, nt == N_TYPES_L, f"== {N_TYPES_L}")
        add(f"{t}_common_genes", j["n_genes_common"], j["n_genes_common"] >= MIN_GENES, f">= {MIN_GENES}")
        add(f"{t}_markers_per_type_min", {"min": int(per.min()), "by_type": {k: int(v) for k, v in per.items()}}, per.min() >= MIN_MARKERS, f">= {MIN_MARKERS}")
        if t == "liver":
            dv = j["raw"]["integer_maxdev"]; add("liver_integer_maxdev_raw", dv, dv <= INT_TOL, f"<= {INT_TOL}"); ms = j["match"]
            add("liver_match_share_unique", ms["share_unique"], ms["share_unique"] >= MATCH_MIN, f">= {MATCH_MIN}")
            add("liver_match_raw_total_ge_nCount_share", ms["share_raw_total_ge_nCount"], ms["share_raw_total_ge_nCount"] == 1.0, "== 1")
            add("liver_match_raw_nnz_ge_nFeature_share", ms["share_raw_nnz_ge_nFeature"], ms["share_raw_nnz_ge_nFeature"] == 1.0, "== 1")
            add("liver_match_shuffled_share", ms["shuffled_share"], ms["shuffled_share"] < 1 - MATCH_MIN, f"< {round(1 - MATCH_MIN, 6)}")
        ok[t] = ok["hlca"] and all(c["pass"] for c in chk[n0:])
        nrt = j["n_ref_by_type"]; facts[t] = {"n_types": nt, "types": j["types_ref"], "n_pool": j["n_pool"], "n_ref": j["n_ref"],
                                              "n_ref_by_type_min_max": [min(nrt.values()), max(nrt.values())], "types_pool": j["types_pool"],
                                              "n_genes_common": j["n_genes_common"], "n_genes_panel": j["n_genes_visium"]}
        if t == "kidney": facts[t].update({k: j[k] for k in ("n_normal", "n_donors_normal", "raw_nonint", "raw_neg", "md5", "url")})
        else:
            mj = json.load(open(MATCH_JSON))
            facts[t].update({"n_rats": j["n_rats"], "n_clusters": j["n_clusters"], "n_cells_matched": j["n_cells_total"], "md5_sources": j["raw"]["md5"],
                             "urls_mtx": mj["urls_mtx"], "features_url": mj["features_url"], "n_genes_raw": j["raw"]["n_genes_raw"],
                             "n_genes_kept": j["raw"]["n_genes_kept"], "match": j["match"], "ref_sct": OUT["pouyabahar_sct"]})
    res = {"gate": "G-REF", "rule": "docs/costruzione/REGOLA_C11.md", "erratum": ERRATUM, "checks": chk, "pass": ok, "facts": facts,
           "consequence": "liver test dropped, kidney runs alone" if ok["kidney"] and not ok["liver"] else None}
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True); json.dump(res, open(path, "w"), indent=1)
    print(json.dumps({"G-REF": ok}), flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--src", choices=["lake", "pouyabahar", "pouyabahar_sct", "hlca"]); ap.add_argument("--out")
    ap.add_argument("--gate"); ap.add_argument("--match", action="store_true"); ap.add_argument("--diag", action="store_true"); a = ap.parse_args()
    if a.gate: gate(a.gate); sys.exit(0)
    if a.match: match(); sys.exit(0)
    if a.diag: ratio_diag(); sys.exit(0)
    assert a.src and a.out, "--src and --out are required (or --gate FILE, or --match)"
    assert os.path.realpath(a.out) != os.path.realpath(C.REF), "refusing to overwrite the frozen lung reference"
    CGR.build({"hlca": CGR.load_hlca, "lake": load_lake, "pouyabahar": load_pouyabahar, "pouyabahar_sct": load_pouyabahar_sct}[a.src](), a.out)
