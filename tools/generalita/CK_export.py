"""tools/generalita/CK_export.py - prova sigillata su rene e fegato (docs/costruzione/REGOLA_C11.md, «Aree», «Bracci», «Cancelli» G-TILE):
esportazioni, banale e tessera di prova con il codice congelato invariato, dopo le sovrascritture di CK_common.patch_S3_common.
  s3 <crop|export|perm> <KEY>  tools/sonda/S3_export.py con exec, ARM esteso (KV/LV -> V, KT/LT -> T, KS/LS -> S; sostituzione contata, come
                               CG_export.py s3); S3_ROOT e S3_AREAS_<KEY> dall'ambiente; S3_ROOT sotto CK_ROOT. In CK_TISSUE=lung solo H2
                               (controllo positivo su un'area di sviluppo contro S3_sonda, guardia originale)
  alias                        runs/V/H2_tumour_<k> -> <KV>_tumour_<k> (collegamenti relativi) per i lettori congelati con prefisso H2_ fisso
  bparams                      tools/sonda/S3_Bparams.py con exec: solo il compartimento tumour (5 aree V) e B_params.json in <S3_ROOT>/B
                               (due sostituzioni contate); S3_ROOT sotto CK_ROOT
  simB <W> [i:s,..]            tools/sonda/S3_sim_B.sim(i, s, src, dst) invariata, semi [20261125, i, s], i = 0..4, s = 0, 1; src = cartella V,
                               dst = cartella B; parametri da S3_BPAR = <radice>/B (lung: CK_SIMB_V e CK_SIMB_OUT per il controllo positivo)
  tile                         tessera di prova di StarDist di F3.2 (250 um, centro = mediana dei quadratini da 8 um in tessuto, in pixel x
                               micron per pixel; results/F3.2/F3.2_selected_<sezione>.csv, riga test_tile) portata nella griglia dei quadratini
                               da 2 um (quadratino piu' vicino al centro, vertici pari): <CK_ROOT>/tile/areas_tile_<KV>.csv (formato di S3).
                               Legge solo le posizioni dei quadratini e i fattori di scala (nessuna espressione).
Uso: .venv/bin/python -B tools/generalita/CK_export.py <s3|alias|bparams|simB|tile> ..."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CK_common as CK
CK.check_layout(); a = sys.argv[1:]
def need_root(var):
    v = os.environ.get(var); assert v, f"{var} non impostata"; assert CK.under(v, CK.ROOT), f"{var} fuori da CK_ROOT: {v}"; CK.out(f"{v}/x"); return v
if a[0] == "s3":
    need_root("S3_ROOT"); sec = a[2]
    if CK.LUNG: assert sec == "H2", sec
    else: assert sec in CK.keys().values(), (sec, CK.TISSUE)
    if a[1] == "perm": assert CK.LUNG or CK.KEY_ARM[sec] == "V", sec
    C = CK.patch_S3_common()
    print(json.dumps({"tissue": CK.TISSUE, "S3_ROOT": os.environ["S3_ROOT"], f"S3_AREAS_{sec}": os.environ.get(f"S3_AREAS_{sec}"), "bdir002": C.bdir(sec, "002"),
                      "image": C.image(sec), "guard": getattr(C.guard, "ck", "orig")}), flush=True)
    CK.exec_frozen(CK.P_EXPORT, [a[1], sec]); print(json.dumps({"subst": CK.SUBST}), flush=True)
elif a[0] == "alias":
    assert not CK.LUNG; n = 0; KV = CK.keys()["V"]
    for i, (t, k) in enumerate(CK.UNITS):
        dst = CK.out(CK.alias_dir(i)); tgt = f"{KV}_{t}_{k}"; assert os.path.isdir(f"{CK.ROOT}/runs/V/{tgt}"), tgt
        if os.path.islink(dst): assert os.readlink(dst) == tgt, (dst, os.readlink(dst)); continue
        assert not os.path.exists(dst), dst; os.symlink(tgt, dst); n += 1
    print(json.dumps({"alias_new": n}))
elif a[0] == "bparams":
    r = need_root("S3_ROOT"); C = CK.patch_S3_common(); CK.writes_ok()
    for t, k in CK.UNITS: assert os.path.isdir(f"{r}/runs/V/H2_{t}_{k}"), f"{r}/runs/V/H2_{t}_{k}"
    CK.exec_frozen(CK.P_BPARAMS, []); print(json.dumps({"subst": CK.SUBST, "out": f"{r}/B"}), flush=True)
elif a[0] == "simB":
    bpar = os.environ.get("CK_SIMB_BPAR", CK.RT["BPAR"]) if CK.LUNG else CK.RT["BPAR"]
    os.environ["S3_BPAR"] = bpar; C = CK.patch_S3_common(); import S3_sim_B as SB
    assert SB.PAR == bpar, SB.PAR; W = int(a[1])
    sel = [tuple(int(v) for v in x.split(":")) for x in a[2].split(",")] if len(a) > 2 else [(i, s) for i in range(len(CK.UNITS)) for s in (0, 1)]
    if CK.LUNG:   # controllo positivo: sorgente V della conferma, uscita in una cartella di prova sotto CK_ROOT
        vroot = os.environ["CK_SIMB_V"]; oroot = os.environ["CK_SIMB_OUT"]; assert CK.under(oroot, CK.ROOT), oroot
        jobs = [(i, s, f"{vroot}/H2_{CK.UNITS[i][0]}_{CK.UNITS[i][1]}", f"{oroot}/H2_{CK.UNITS[i][0]}_{CK.UNITS[i][1]}_k{s}") for i, s in sel]
    else:
        jobs = [(i, s, CK.run_dir("V", i), CK.run_dir("B", i, s)) for i, s in sel]
    for j in jobs: CK.out(f"{j[3]}/x"); assert os.path.isdir(j[2]), j[2]
    from multiprocessing import Pool
    with Pool(max(1, min(W, len(jobs)))) as p:
        for r in p.starmap(SB.sim, jobs): print(r.split(" cells")[0] if isinstance(r, str) else "done", flush=True)
elif a[0] == "tile":
    assert not CK.LUNG
    import numpy as np, pandas as pd, pyarrow.parquet as pq
    from scipy.spatial import cKDTree
    KV = CK.keys()["V"]; lab = CK.SECLABEL[CK.TISSUE]
    F = pd.read_csv(f"{CK.REPO}/results/F3.2/F3.2_selected_{lab}.csv"); r = F[F.level == "test_tile"]; assert len(r) == 1, len(r); r = r.iloc[0]
    u = float(json.load(open(f"{CK.bdir_of(KV, '008')}/spatial/scalefactors_json.json"))["microns_per_pixel"])
    cx_um, cy_um = (r.x0 + r.x1) / 2.0, (r.y0 + r.y1) / 2.0; assert abs(r.x1 - r.x0 - 250.0) < 1e-9 and abs(r.y1 - r.y0 - 250.0) < 1e-9
    p8 = pq.read_table(f"{CK.bdir_of(KV, '008')}/spatial/tissue_positions.parquet", columns=["in_tissue", "pxl_row_in_fullres", "pxl_col_in_fullres"]).to_pandas()
    p8 = p8[p8.in_tissue == 1]; chk = (float(np.median(p8.pxl_col_in_fullres)) * u, float(np.median(p8.pxl_row_in_fullres)) * u)
    p2 = pq.read_table(f"{CK.bdir_of(KV, '002')}/spatial/tissue_positions.parquet", columns=["array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]).to_pandas()
    d, j = cKDTree(np.c_[p2.pxl_col_in_fullres.to_numpy(), p2.pxl_row_in_fullres.to_numpy()]).query([cx_um / u, cy_um / u])
    xc, yc = (float(p2.array_col.iloc[j]) + 0.5) * 2.0, (float(p2.array_row.iloc[j]) + 0.5) * 2.0
    x0, y0 = 2.0 * round((xc - 125.0) / 2.0), 2.0 * round((yc - 125.0) / 2.0)
    od = CK.out(f"{CK.ROOT}/tile/x").rsplit("/", 1)[0]
    pd.DataFrame([dict(section=KV, tissue=CK.COMP, k=1, x0=x0, y0=y0, side=250.0)]).to_csv(f"{od}/areas_tile_{KV}.csv", index=False)
    info = dict(source=f"results/F3.2/F3.2_selected_{lab}.csv (test_tile)", f32_box_um=[float(r.x0), float(r.y0), float(r.x1), float(r.y1)], um_per_px=u,
                centre_px=[cx_um / u, cy_um / u], centre_recomputed_um=list(chk), centre_recomputed_dev_um=float(max(abs(chk[0] - cx_um), abs(chk[1] - cy_um))),
                nearest_bin_px_dist=float(d), nearest_bin_array=[int(p2.array_row.iloc[j]), int(p2.array_col.iloc[j])], x0=x0, y0=y0, side=250.0,
                note="tessera di 250 um nella griglia dei quadratini (riferimento di S3_export: x = (array_col + 0.5) x 2 um), centrata sul quadratino da 2 um piu' vicino al centro della tessera di F3.2")
    CK.dump(info, f"{od}/tile.json"); print(json.dumps({"tile": f"{od}/areas_tile_{KV}.csv", "centre_dev_um": round(info["centre_recomputed_dev_um"], 6)}))
elif a[0] == "geom":
    # controllo geometrico senza espressione (richiesta del coordinatore in C12; non fa parte della regola di G-TILE): (1) orientamento: le
    # coordinate in pixel dei quadratini da 8 um (tissue_positions, le stesse che S3_export usa per il ritaglio e per portare le etichette dei
    # nuclei sui quadratini) cadono sul tessuto dell'H&E: AUC di (255 - luminosita' dell'H&E al centro del quadratino) fra in_tissue 1 e 0, con
    # le coordinate vere e specchiate (colonne, righe, entrambe, nel riquadro dei quadratini); (2) quota dei quadratini da 2 um in tessuto della
    # tessera coperti da un nucleo StarDist, accanto alle aree V del polmone (CF_run) e del colon (CG_run). Riferimenti: polmone H2 e colon P2.
    assert not CK.LUNG
    import numpy as np, pandas as pd, pyarrow.parquet as pq, tifffile, zarr
    from scipy.stats import rankdata
    STRIDE = 16
    def auc(pos, neg):
        r = rankdata(np.r_[pos, neg]); n1, n0 = len(pos), len(neg); return float((r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
    def orientation(b8, btf):
        p = pq.read_table(f"{b8}/spatial/tissue_positions.parquet", columns=["in_tissue", "pxl_row_in_fullres", "pxl_col_in_fullres"]).to_pandas()
        st = tifffile.imread(btf, aszarr=True)
        try:
            z = zarr.open(st, mode="r"); z = z["0"] if isinstance(z, zarr.Group) else z; img = np.asarray(z[::STRIDE, ::STRIDE])
        finally: st.close()
        dark = 255.0 - img[..., :3].astype(float).mean(-1); it = p.in_tissue.to_numpy() == 1
        r, c = p.pxl_row_in_fullres.to_numpy(), p.pxl_col_in_fullres.to_numpy(); rr, cc = (r.min() + r.max()) - r, (c.min() + c.max()) - c; out = {}
        for nm, (y, x) in {"identity": (r, c), "flip_cols": (r, cc), "flip_rows": (rr, c), "flip_both": (rr, cc)}.items():
            yi = np.clip(np.rint(y / STRIDE).astype(int), 0, dark.shape[0] - 1); xi = np.clip(np.rint(x / STRIDE).astype(int), 0, dark.shape[1] - 1)
            v = dark[yi, xi]; out[nm] = auc(v[it], v[~it])
        oth = max(out[k] for k in out if k != "identity")
        return dict(auc=out, n_bins=int(len(p)), n_in_tissue=int(it.sum()), margin=out["identity"] - oth, pass_=bool(out["identity"] >= 0.8 and out["identity"] - oth >= 0.02))
    def coverage(d):
        b = pd.read_parquet(f"{d}/bins.parquet", columns=["in_tissue", "label"]); it = b.in_tissue.to_numpy().astype(bool)
        return float((b.label.to_numpy()[it] > 0).mean()), int(it.sum())
    KV = CK.keys()["V"]; M_ = CK.M
    g = {"note": "nessuna espressione letta: posizioni dei quadratini, maschera in tessuto, H&E, etichette dei nuclei", "stride_px": STRIDE,
         "orientation": {CK.TISSUE: orientation(CK.bdir_of(KV, "008"), CK.image_of(KV)),
                         "lung_H2": orientation(f"{M_}/data_lung/H2/visium/binned/binned_outputs/square_008um", sorted(__import__("glob").glob(f"{M_}/data_lung/H2/visium/*_tissue_image.btf"))[0]),
                         "colon_P2": orientation(f"{M_}/data_bridge/CRC_P2_SR300/binned_outputs_x/binned_outputs/square_008um",
                                                 f"{M_}/data_real/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_tissue_image.btf")}}
    ref = {}
    for nm, pat in (("lung", f"{M_}/CF_run/runs/V/H2_{{t}}_{{k}}"), ("colon", f"{M_}/CG_run/runs/V/P2_{{t}}_{{k}}")):
        for t in ("tumour", "stroma"):
            for k in range(1, 6): ref[f"{nm}_{t}_{k}"] = coverage(pat.format(t=t, k=k))[0]
    lo, hi = min(ref.values()), max(ref.values()); td = f"{CK.ROOT}/tile/runs/V/{KV}_tumour_1"
    cov = coverage(td) if os.path.exists(f"{td}/bins.parquet") else (None, 0)
    g["nuclear_coverage"] = {"tile": cov[0], "tile_n_in_tissue": cov[1], "reference_V_areas": ref, "ref_min": lo, "ref_max": hi, "accepted": [0.5 * lo, 2.0 * hi],
                             "pass_": bool(cov[0] is not None and 0.5 * lo <= cov[0] <= 2.0 * hi)}
    g["pass"] = bool(g["orientation"][CK.TISSUE]["pass_"] and g["nuclear_coverage"]["pass_"])
    CK.dump(g, f"{CK.ROOT}/tile/geometry.json")
    print(json.dumps({"geometry": g["pass"], "auc": {k: {kk: round(vv, 3) for kk, vv in v["auc"].items()} for k, v in g["orientation"].items()},
                      "coverage_tile": None if cov[0] is None else round(cov[0], 3), "coverage_ref": [round(lo, 3), round(hi, 3)]}))
else:
    raise SystemExit(a[0])
