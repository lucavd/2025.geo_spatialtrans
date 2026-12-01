"""tools/conferma/CF_areas.py - conferma, aree (REGOLA_CF «Aree», scelte (a)-(c); scelte tecniche 3, 4, 10 di CHIARIMENTI_CF).
Geometria copiata da tools/conferma/CF_geom_explore.py (:22-91: candidati, omologa H1 con overlap.json, omologa X1 con orient_X1.json), regola di
tools/sonda/S3_areas.py per il resto (punteggio r :47-49, scelta :51-62, disgiunzione free() :52, parita' x poi y :54).
  devcheck  controllo positivo sulla meta' di sviluppo, solo maschere e registrazioni: candidati a (750, 0,9) = n_candidates di areas_H2.csv,
            m = m_um; omologhe delle 10 aree di V = areas_H1_hom.csv e areas_hom_X1.csv (angoli, frazione coperta, copertura, tissue_in_X)
  geom      solo geometria della meta' tenuta da parte (nessuna espressione): numero di candidati per livello e con i criteri di omologia
  select    (solo CF_MODE=hold) scelta di V' con l'espressione letta SOLO per i quadratini in tissue dei candidati che superano (b), livello per
            livello; riserva (c); T' e X1'; G-AREAS; CP-2 (r di T' con la matrice filtrata da 8 um di H1, come S3b_areas_T.score :18-29)
Criteri (b): T' frazione del quadrato vero coperta >= 0,95 e copertura in_tissue di H1 >= 0,8 (REGOLA_S3b G-O, G-C; S3b_areas_T.py:45-46);
X1' quadrato interamente in x > m_X1 + 50 e copertura di X1 >= 0,8 con la definizione di S5 (scelta 3): tissue_in_X = quota dei quadratini
da 8 um in tissue di H2 nel quadrato la cui immagine in X1 cade su un quadratino in tissue di X1 (S5_explore_orient.py:60-62, :70, :72).
Uscite (select): <CF_RES>/areas_H2c.csv, areas_H1c_hom.csv, areas_X1c_hom.csv, gates_areas.json, half_areas.json.
Uso: .venv/bin/python -B tools/conferma/CF_areas.py <devcheck|geom|select>"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
import numpy as np, pandas as pd, pyarrow.parquet as pq
from shapely.geometry import Polygon, box
import S3_common as C
C.SEC["X1"] = f"{C.M}/data_lung/X1/visium"                                    # come S5_common.py:8
E = ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1"]; S = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A3"]   # S3_areas.py:9
RELAX_S3 = [(1000.0, 0.9), (1000.0, 0.8), (750.0, 0.9), (750.0, 0.8)]; LEVELS = [2, 3]; LAT = 100.0               # scelta (a): solo 750 um
COLS = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
def tpath(s): return f"{C.bdir(s, '008')}/spatial/tissue_positions.parquet"
TP = {s: pq.read_table(tpath(s), columns=COLS).to_pandas() for s in ("H1", "H2", "X1")}
def split_m(tp): x8 = (tp.array_col.to_numpy() + 0.5) * 8.0; return float(np.median(x8[tp.in_tissue.to_numpy() == 1]))   # S3_common.split_m
m = {s: split_m(TP[s]) for s in TP}
def integral(G): I = np.zeros((G.shape[0] + 1, G.shape[1] + 1)); I[1:, 1:] = G.cumsum(0).cumsum(1); return I
def boxsum(I, r0, c0, n): return I[r0 + n, c0 + n] - I[r0, c0 + n] - I[r0 + n, c0] + I[r0, c0]
def grid(tp):
    R, Cc = int(tp.array_row.max()) + 1, int(tp.array_col.max()) + 1; T = np.zeros((R, Cc)); T[tp.array_row.to_numpy(), tp.array_col.to_numpy()] = tp.in_tissue.to_numpy(); return T, R, Cc
T2, R2, C2 = grid(TP["H2"]); It = integral(T2)
def rc0(x0, y0): return int(np.ceil(y0 / 8.0 - 0.5)), int(np.ceil(x0 / 8.0 - 0.5))                     # S3_areas.py:41,43
def candidates(side, cov, half):
    n = int(round(side / 8.0)); out = []
    for x0 in np.arange(0.0, C2 * 8.0 - side + 1e-9, LAT):
        if half == "dev" and not (x0 + side <= m["H2"] - CF.MARGIN + 1e-9): continue
        if half == "hold" and not (x0 > m["H2"] + CF.MARGIN): continue
        for y0 in np.arange(0.0, R2 * 8.0 - side + 1e-9, LAT):
            r0, c0 = rc0(x0, y0)
            if r0 + n > R2 or c0 + n > C2: continue
            cv = boxsum(It, r0, c0, n) / n ** 2
            if cv >= cov: out.append((float(x0), float(y0), side, float(cv)))
    return pd.DataFrame(out, columns=["x0", "y0", "side", "coverage"])
# omologa H1 (S3b, overlap.json invariato) e X1 (S5, orient_X1.json invariato): CF_geom_explore.py:52-69
I = json.load(open(CF.OVERLAP)); Wh1 = np.array(I["H2hires_to_H1hires_colrow"]); co = {s: np.array(I[s]["array_to_fullres"]).T for s in ("H1", "H2")}; sf = {s: I[s]["hires_scalef"] for s in ("H1", "H2")}
def um_to_hires(coef, s_, xy): r, c = xy[:, 1] / 8 - 0.5, xy[:, 0] / 8 - 0.5; P = np.c_[r, c, np.ones(len(r))] @ coef; return np.c_[P[:, 1], P[:, 0]] * s_
def hires_to_um(coef, s_, xy): A = coef[:2].T; b = coef[2]; rc = np.linalg.solve(A, (xy[:, ::-1] / s_ - b).T).T; return np.c_[(rc[:, 1] + 0.5) * 8, (rc[:, 0] + 0.5) * 8]
def h2_to_h1(xy): return hires_to_um(co["H1"], sf["H1"], (Wh1 @ np.c_[um_to_hires(co["H2"], sf["H2"], xy), np.ones(len(xy))].T).T[:, :2])
O = json.load(open(CF.ORIENT_X1)); WhX = np.array(O["H2hires_to_Xhires_colrow"]); coX = np.array(O["array_to_fullres"]).T; sfX = O["hires_scalef"]
def lstsq_coef(tp):
    t = tp[tp.in_tissue == 1]; A = np.c_[t.array_row, t.array_col, np.ones(len(t))]; Y = np.c_[t.pxl_row_in_fullres, t.pxl_col_in_fullres]; return np.linalg.lstsq(A, Y, rcond=None)[0]
coH2 = lstsq_coef(TP["H2"]); sfH2 = json.load(open(f"{C.bdir('H2', '008')}/spatial/scalefactors_json.json"))["tissue_hires_scalef"]   # come S5 load()
def h2_to_x1(xy): return hires_to_um(coX, sfX, (WhX @ np.c_[um_to_hires(coH2, sfH2, xy), np.ones(len(xy))].T).T[:, :2])
TX, RX, CX = grid(TP["X1"])
rr, cc = [a.ravel() for a in np.meshgrid(np.arange(R2), np.arange(C2), indexing="ij")]; xyg = np.c_[(cc + 0.5) * 8, (rr + 0.5) * 8]
qg = h2_to_x1(xyg); ci, ri = np.rint(qg[:, 0] / 8 - 0.5).astype(int), np.rint(qg[:, 1] / 8 - 0.5).astype(int)
okg = (ri >= 0) & (ri < RX) & (ci >= 0) & (ci < CX); tXg = np.zeros(len(rr), bool); tXg[okg] = TX[ri[okg], ci[okg]] == 1; t2g = T2[rr, cc] == 1
XY = {s: np.c_[(TP[s].array_col.to_numpy() + 0.5) * 8, (TP[s].array_row.to_numpy() + 0.5) * 8] for s in TP}; INT = {s: TP[s].in_tissue.to_numpy() for s in TP}
def box_cov(s, x0, y0, side):
    x, y = XY[s][:, 0], XY[s][:, 1]; ins = (x >= x0) & (x < x0 + side) & (y >= y0) & (y < y0 + side); return float(INT[s][ins].sum() / int(round(side / 8)) ** 2)
def homolog(x0, y0, side, f):
    sq = np.array([[x0, y0], [x0 + side, y0], [x0 + side, y0 + side], [x0, y0 + side]]); cm = f(np.array([[x0 + side / 2, y0 + side / 2]]))[0]
    X0 = 2 * np.round((cm[0] - side / 2) / 2); Y0 = 2 * np.round((cm[1] - side / 2) / 2); tr = Polygon(f(sq))
    return float(X0), float(Y0), float(tr.intersection(box(X0, Y0, X0 + side, Y0 + side)).area / tr.area), float(cm[0]), float(cm[1])
def annotate(df):
    rows = []
    for a in df.itertuples():
        h = homolog(a.x0, a.y0, a.side, h2_to_h1); x = homolog(a.x0, a.y0, a.side, h2_to_x1)
        ins = (xyg[:, 0] >= a.x0) & (xyg[:, 0] < a.x0 + a.side) & (xyg[:, 1] >= a.y0) & (xyg[:, 1] < a.y0 + a.side) & t2g
        rows.append(dict(H1_x0=h[0], H1_y0=h[1], H1_cx=h[3], H1_cy=h[4], H1_frac_true_covered=h[2], H1_coverage=box_cov("H1", h[0], h[1], a.side),
                         X1_x0=x[0], X1_y0=x[1], X1_frac_true_covered=x[2], X1_tissue_in_X=float(tXg[ins].mean()) if ins.any() else np.nan,
                         X1_in_holdout=bool(x[0] > m["X1"] + CF.MARGIN), X1_in_dev=bool(x[0] + a.side < m["X1"] - CF.MARGIN)))
    return pd.concat([df.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
def crit_b(A):
    return (A.H1_frac_true_covered >= 0.95) & (A.H1_coverage >= 0.8) & A.X1_in_holdout & (A.X1_tissue_in_X >= 0.8)
def free_of(row, chosen, side): return all(abs(row.x0 - q["x0"]) >= side or abs(row.y0 - q["y0"]) >= side for q in chosen)
def greedy_xy(A):
    ch = []
    for row in A.sort_values(["x0", "y0"]).itertuples():
        if free_of(row, ch, row.side): ch.append(dict(x0=row.x0, y0=row.y0, idx=row.Index))
    return [q["idx"] for q in ch]

def score_H2_hold(A):
    """e, s, r (REGOLA_S3 «Aree») per i candidati di A, con l'espressione dei SOLI quadratini in tissue dei loro quadrati (REGOLA_CF:39)."""
    assert CF.MODE == "hold"
    n = int(round(A.side.iloc[0] / 8.0)); mask = np.zeros((R2, C2), bool)
    for a in A.itertuples(): r0, c0 = rc0(a.x0, a.y0); mask[r0:r0 + n, c0:c0 + n] = True
    tp = TP["H2"]; sel = (tp.in_tissue.to_numpy() == 1) & mask[tp.array_row.to_numpy(), tp.array_col.to_numpy()]; b = tp[sel]
    xs = (b.array_col.to_numpy() + 0.5) * 8.0; CF.GUARD(xs, m["H2"])                                   # min x > m + 50
    h5 = f"{C.bdir('H2', '008')}/filtered_feature_bc_matrix.h5"; ids, names = C.features(h5); bc = C.barcodes(h5)
    col = pd.Series(np.arange(len(bc)), index=bc).reindex(b.barcode.to_numpy()).to_numpy(); assert not np.isnan(col).any()
    X, nr = C.read_cols(h5, col.astype(np.int64))
    nm = pd.Series(np.arange(len(names)), index=names); gE = [g for g in E if g in set(names)]; gS = [g for g in S if g in set(names)]
    G = {k: np.zeros((R2, C2)) for k in ("tot", "e", "s")}; r_, c_ = b.array_row.to_numpy(), b.array_col.to_numpy()
    G["tot"][r_, c_] = np.asarray(X.sum(1)).ravel(); G["e"][r_, c_] = np.asarray(X[:, nm[gE].to_numpy()].sum(1)).ravel(); G["s"][r_, c_] = np.asarray(X[:, nm[gS].to_numpy()].sum(1)).ravel()
    Ig = {k: integral(v) for k, v in G.items()}; out = []
    for a in A.itertuples():
        r0, c0 = rc0(a.x0, a.y0); t = boxsum(Ig["tot"], r0, c0, n); e = boxsum(Ig["e"], r0, c0, n) / t; s = boxsum(Ig["s"], r0, c0, n) / t
        out.append((e, s, float(np.log2((e + 1e-4) / (s + 1e-4)))))
    A = A.copy(); A["e"], A["s"], A["r"] = zip(*out)
    info = dict(n_bins_read=int(len(b)), n_ranges=int(nr), x_min_read_um=float(xs.min()), x_max_read_um=float(xs.max()), m_um=m["H2"], genes_E=gE, genes_S=gS,
                missing_E=sorted(set(E) - set(gE)), missing_S=sorted(set(S) - set(gS)))
    return A, info

def choose(cd, side):
    """S3_areas.py:51-62 invariato nella logica: tumore r massimo togliendo gli intersecanti, poi stroma r minimo fra i disgiunti."""
    chosen = []
    for tissue, asc in (("tumour", False), ("stroma", True)):
        srt = cd.sort_values(["r", "x0", "y0"], ascending=[asc, True, True]); k = 0
        for _, row in srt.iterrows():
            if k == 5: break
            if free_of(row, chosen, side):
                k += 1; flag = (row.e <= row.s) if tissue == "tumour" else (row.s <= row.e)
                chosen.append(dict(row, tissue=tissue, k=k, flag_wrong_side=bool(flag)))
    return chosen

def score_H1(sq):
    """come S3b_areas_T.score (:18-29) su H1 (letta per intero, REGOLA_S3b): copertura, e, s, r."""
    tp = TP["H1"]; h5 = f"{C.bdir('H1', '008')}/filtered_feature_bc_matrix.h5"; ids, names = C.features(h5); bc = C.barcodes(h5); out = []
    nm = pd.Series(np.arange(len(names)), index=names); gE = [g for g in E if g in nm.index]; gS = [g for g in S if g in nm.index]
    for x0, y0, side in sq:
        x, y = XY["H1"][:, 0], XY["H1"][:, 1]; inside = (x >= x0) & (x < x0 + side) & (y >= y0) & (y < y0 + side); n = int(round(side / 8)) ** 2
        cov = float(INT["H1"][inside].sum() / n); b = tp[inside & (INT["H1"] == 1)]
        col = pd.Series(np.arange(len(bc)), index=bc).reindex(b.barcode.to_numpy()).to_numpy(); X, _ = C.read_cols(h5, col.astype(np.int64))
        t = X.sum(); e = X[:, nm[gE].to_numpy()].sum() / t; s = X[:, nm[gS].to_numpy()].sum() / t
        out.append(dict(coverage=cov, e=float(e), s=float(s), r=float(np.log2((e + 1e-4) / (s + 1e-4)))))
    return pd.DataFrame(out)

def devcheck():
    V = pd.read_csv(f"{CF.REPO}/results/sonda/S3/areas_H2.csv"); H1r = pd.read_csv(f"{CF.REPO}/results/sonda/S3b/areas_H1_hom.csv")
    X1r = pd.read_csv(f"{C.M}/S5_sonda/explore/areas_hom_X1.csv"); Vh = annotate(V[["tissue", "k", "x0", "y0", "side"]].copy())
    pc = Vh.merge(H1r[["tissue", "k", "x0", "y0", "frac_true_covered", "coverage"]].add_prefix("r1_").rename(columns={"r1_tissue": "tissue", "r1_k": "k"}), on=["tissue", "k"])
    pc = pc.merge(X1r[["tissue", "k", "x0", "y0", "frac_true_covered", "tissue_in_X"]].add_prefix("rx_").rename(columns={"rx_tissue": "tissue", "rx_k": "k"}), on=["tissue", "k"])
    d = dict(n=len(pc), H1_corner=float(np.abs(np.r_[pc.H1_x0 - pc.r1_x0, pc.H1_y0 - pc.r1_y0]).max()), X1_corner=float(np.abs(np.r_[pc.X1_x0 - pc.rx_x0, pc.X1_y0 - pc.rx_y0]).max()),
             H1_frac=float(np.abs(pc.H1_frac_true_covered - pc.r1_frac_true_covered).max()), H1_cov=float(np.abs(pc.H1_coverage - pc.r1_coverage).max()),
             X1_frac=float(np.abs(pc.X1_frac_true_covered - pc.rx_frac_true_covered).max()), X1_tissue_in_X=float(np.abs(pc.X1_tissue_in_X - pc.rx_tissue_in_X).max()),
             n_candidates_750_09=int(len(candidates(750.0, 0.9, "dev"))), n_candidates_ref=int(V.n_candidates.iloc[0]), m_H2=m["H2"], m_ref=float(V.m_um.iloc[0]), m_X1=m["X1"])
    d["pass"] = bool(d["n"] == 10 and max(d[k] for k in ("H1_corner", "X1_corner", "H1_frac", "H1_cov", "X1_frac", "X1_tissue_in_X")) <= 1e-9
                     and d["n_candidates_750_09"] == d["n_candidates_ref"] and abs(d["m_H2"] - d["m_ref"]) < 1e-9)
    return d

def geom():
    rows = []
    for lev in LEVELS:
        side, cov = RELAX_S3[lev]; A = annotate(candidates(side, cov, "hold")); ok = A[crit_b(A)]
        rows.append(dict(relax_level=lev, side=side, cov=cov, n_candidates=int(len(A)), n_crit_b=int(len(ok)), max_disjoint_xy_crit_b=len(greedy_xy(ok)),
                         n_H1_GO=int((A.H1_frac_true_covered >= 0.95).sum()), n_H1_GC=int((A.H1_coverage >= 0.8).sum()), n_X1_holdout=int(A.X1_in_holdout.sum()),
                         n_X1_tissue_in_X_08=int((A.X1_tissue_in_X >= 0.8).sum())))
    return dict(m=m, levels=rows)

def select():
    assert CF.MODE == "hold", "select solo in hold"
    info = {"m": m, "levels": []}; out = None; scored = {}
    for lev in LEVELS:
        side, cov = RELAX_S3[lev]; A = annotate(candidates(side, cov, "hold")); ok = A[crit_b(A)].reset_index(drop=True)
        if len(ok) == 0: info["levels"].append(dict(relax_level=lev, n_candidates=len(A), n_crit_b=0)); continue
        ok, rd = score_H2_hold(ok); scored[lev] = ok; ch = choose(ok, side)
        info["levels"].append(dict(relax_level=lev, n_candidates=int(len(A)), n_crit_b=int(len(ok)), chosen=len(ch), read=rd))
        if len(ch) == 10:
            out = pd.DataFrame(ch).assign(relax_level=lev, coverage_min=cov, n_candidates=int(len(A)), n_crit_b=int(len(ok)), reserve=False); break
    if out is None:                                                          # riserva (c)
        ok = scored.get(2); assert ok is not None, "riserva (c): nessun candidato a (750, 0,9)"
        D = ok.loc[greedy_xy(ok)].reset_index(drop=True); assert len(D) >= 10, f"riserva (c): insieme disgiunto di {len(D)} < 10"
        t = D.sort_values(["r", "x0", "y0"], ascending=[False, True, True]).head(5); rest = D.drop(t.index)
        s = rest.sort_values(["r", "x0", "y0"], ascending=[True, True, True]).head(5); ch = []
        for tissue, df in (("tumour", t), ("stroma", s)):
            for k, (_, row) in enumerate(df.iterrows(), 1):
                ch.append(dict(row, tissue=tissue, k=k, flag_wrong_side=bool((row.e <= row.s) if tissue == "tumour" else (row.s <= row.e))))
        out = pd.DataFrame(ch).assign(relax_level=2, coverage_min=0.9, n_candidates=-1, n_crit_b=int(len(ok)), reserve=True, n_disjoint_reserve=int(len(D)))
    out = out.sort_values(["tissue", "k"], key=lambda s_: s_.map({"tumour": 0, "stroma": 1}) if s_.name == "tissue" else s_).reset_index(drop=True)
    out["section"] = "H2"; out["m_um"] = m["H2"]; out["xmax_area_um"] = out.x0 + out.side; out["label"] = [f"H2c_{t}_{k}" for t, k in zip(out.tissue, out.k)]
    cols = ["section", "tissue", "k", "x0", "y0", "side", "coverage", "e", "s", "r", "flag_wrong_side", "relax_level", "coverage_min", "n_candidates", "m_um", "xmax_area_um", "label", "reserve"]
    out[cols + [c for c in out.columns if c not in cols]].to_csv(CF.out(f"{CF.RES}/areas_H2c.csv"), index=False)
    T = pd.DataFrame(dict(section="H1", tissue=out.tissue, k=out.k, x0=out.H1_x0, y0=out.H1_y0, side=out.side, cx_H1=out.H1_cx, cy_H1=out.H1_cy,
                          frac_true_covered=out.H1_frac_true_covered, V_x0=out.x0, V_y0=out.y0, V_r=out.r, label=[f"H1c_{t}_{k}" for t, k in zip(out.tissue, out.k)]))
    sc = score_H1(T[["x0", "y0", "side"]].to_numpy()); T = pd.concat([T, sc], axis=1); T["flag_low_coverage"] = T.coverage < 0.9; T["m_um"] = m["H1"]
    T.to_csv(CF.out(f"{CF.RES}/areas_H1c_hom.csv"), index=False)
    X = pd.DataFrame(dict(section="X1", tissue=out.tissue, k=out.k, x0=out.X1_x0, y0=out.X1_y0, side=out.side, frac_true_covered=out.X1_frac_true_covered,
                          tissue_in_X=out.X1_tissue_in_X, xmin_um=out.X1_x0, xmax_um=out.X1_x0 + out.side, in_X_holdout=out.X1_in_holdout, m_um=m["X1"],
                          label=[f"X1c_{t}_{k}" for t, k in zip(out.tissue, out.k)]))
    X.to_csv(CF.out(f"{CF.RES}/areas_X1c_hom.csv"), index=False)
    from scipy.stats import spearmanr
    disj = all(abs(a.x0 - b.x0) >= a.side or abs(a.y0 - b.y0) >= a.side for i_, a in out.iterrows() for j_, b in out.iterrows() if i_ < j_)
    g = {"G-AREAS": {"n_V": int(len(out)), "disjoint": bool(disj), "side_750": bool((out.side == 750.0).all()), "V_x0_min": float(out.x0.min()),
                     "T_frac_min": float(T.frac_true_covered.min()), "T_cov_min": float(T.coverage.min()), "T_n_below_0_9": int(T.flag_low_coverage.sum()),
                     "X1_x0_min": float(X.x0.min()), "X1_limit": m["X1"] + CF.MARGIN, "X1_tissue_in_X_min": float(X.tissue_in_X.min()),
                     "reserve": bool(out.reserve.iloc[0]), "relax_level": int(out.relax_level.iloc[0])}}
    G = g["G-AREAS"]; G["pass"] = bool(G["n_V"] == 10 and disj and G["side_750"] and G["V_x0_min"] > m["H2"] + CF.MARGIN and G["T_frac_min"] >= 0.95
                                       and G["T_cov_min"] >= 0.8 and G["X1_x0_min"] > G["X1_limit"] and G["X1_tissue_in_X_min"] >= 0.8)
    G["nota"] = "G-XR di S5 (correzione locale) si giudica dopo CF_export.py x1 reg"
    rho = spearmanr(T.V_r, T.r).correlation; sign = int(((T.r > 0) == (T.V_r > 0)).sum())
    g["CP-2"] = {"spearman": float(rho), "sign_agree": sign, "pass": bool(rho >= 0.7 and sign >= 8)}
    CF.dump(g, f"{CF.RES}/gates_areas.json"); CF.dump(info, f"{CF.RES}/half_areas.json")
    return g

if __name__ == "__main__":
    CF.check_layout(); a = sys.argv[1]
    if a == "devcheck": print(json.dumps(devcheck()))
    elif a == "geom": print(json.dumps(geom(), default=float))
    elif a == "select": print(json.dumps(select(), default=float))
    else: raise SystemExit(a)
