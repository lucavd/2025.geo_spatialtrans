"""cf_geom.py - conferma 1, controllo di fattibilita' GEOMETRICO (nessuna espressione letta).
Replica la geometria di tools/sonda/S3_areas.py (candidati), S3b_areas_T.py (omologa H1) e S5_explore_orient.py (omologa X1)
sulla meta' tenuta da parte di H2 (x0 > m + 50). File letti: SOLO quelli elencati in INPUTS (asserito sotto).
Uscite in /mnt/micron/geo_spatialtrans/CF_explore/."""
import os, sys, json, hashlib, numpy as np, pandas as pd, pyarrow.parquet as pq
from shapely.geometry import Polygon, box
M = "/mnt/micron/geo_spatialtrans"; REPO = os.path.expanduser("~/2025.geo_spatialtrans"); OUT = f"{M}/CF_explore"
SEC = {s: f"{M}/data_lung/{s}/visium/binned/binned_outputs/square_008um/spatial" for s in ("H1", "H2", "X1")}
INPUTS = {**{f"tp_{s}": f"{SEC[s]}/tissue_positions.parquet" for s in SEC}, **{f"sf_{s}": f"{SEC[s]}/scalefactors_json.json" for s in SEC},
          "overlap": f"{REPO}/results/sonda/S3b/overlap.json", "orient_X1": f"{M}/S5_sonda/explore/orient_X1.json",
          "orient_summary": f"{REPO}/results/sonda/S5/orient.json",
          "areas_H2": f"{REPO}/results/sonda/S3/areas_H2.csv", "areas_H1_hom": f"{REPO}/results/sonda/S3b/areas_H1_hom.csv",
          "areas_hom_X1": f"{M}/S5_sonda/explore/areas_hom_X1.csv"}
for p in INPUTS.values():
    assert not any(t in p for t in ("feature_bc_matrix", "X.parquet", "transcripts", "cell_feature_matrix", ".h5")), p
def md5(p):
    h = hashlib.md5(); f = open(p, "rb"); [h.update(b) for b in iter(lambda: f.read(1 << 22), b"")]; f.close(); return h.hexdigest()
MD5_BEFORE = {k: md5(p) for k, p in INPUTS.items()}
RELAX = [(1000.0, 0.9), (1000.0, 0.8), (750.0, 0.9), (750.0, 0.8)]; LAT = 100.0
COLS = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
def positions(s): return pq.read_table(INPUTS[f"tp_{s}"], columns=COLS).to_pandas()
def split_m(tp):  # S3_common.split_m
    x8 = (tp.array_col.to_numpy() + 0.5) * 8.0; return float(np.median(x8[tp.in_tissue.to_numpy() == 1]))
def integral(G):
    I = np.zeros((G.shape[0] + 1, G.shape[1] + 1)); I[1:, 1:] = G.cumsum(0).cumsum(1); return I
def boxsum(I, r0, c0, n): return I[r0 + n, c0 + n] - I[r0, c0 + n] - I[r0 + n, c0] + I[r0, c0]
TP = {s: positions(s) for s in SEC}; m = {s: split_m(TP[s]) for s in SEC}
def grid(tp):
    R, Cc = int(tp.array_row.max()) + 1, int(tp.array_col.max()) + 1; T = np.zeros((R, Cc))
    T[tp.array_row.to_numpy(), tp.array_col.to_numpy()] = tp.in_tissue.to_numpy(); return T, R, Cc
T2, R2, C2 = grid(TP["H2"]); It = integral(T2)
def candidates(side, cov, half):
    """come S3_areas.run (stesso reticolo da 0, stesso r0/c0, stessa copertura), ristretto alla meta' scelta."""
    n = int(round(side / 8.0)); out = []
    for x0 in np.arange(0.0, C2 * 8.0 - side + 1e-9, LAT):
        if half == "dev" and not (x0 + side <= m["H2"] - 50.0 + 1e-9): continue
        if half == "hold" and not (x0 > m["H2"] + 50.0): continue
        c0 = int(np.ceil(x0 / 8.0 - 0.5))
        for y0 in np.arange(0.0, R2 * 8.0 - side + 1e-9, LAT):
            r0 = int(np.ceil(y0 / 8.0 - 0.5))
            if r0 + n > R2 or c0 + n > C2: continue
            cv = boxsum(It, r0, c0, n) / n ** 2
            if cv >= cov: out.append((float(x0), float(y0), side, float(cv)))
    return pd.DataFrame(out, columns=["x0", "y0", "side", "coverage_H2"])
def greedy(df, order=("x0", "y0")):
    """massimo insieme disgiunto per scelta greedy nell'ordine dato; disgiunto = come free() di S3_areas (bordi a contatto ammessi)."""
    chosen = []
    for row in df.sort_values(list(order)).itertuples():
        if all(abs(row.x0 - q.x0) >= row.side or abs(row.y0 - q.y0) >= row.side for q in chosen): chosen.append(row)
    return [r.Index for r in chosen]
# --- omologa H1, metodo S3b (overlap.json invariato) ---
I = json.load(open(INPUTS["overlap"])); Wh1 = np.array(I["H2hires_to_H1hires_colrow"])
co = {s: np.array(I[s]["array_to_fullres"]).T for s in ("H1", "H2")}; sf = {s: I[s]["hires_scalef"] for s in ("H1", "H2")}
def um_to_hires(coef, s_, xy):
    r, c = xy[:, 1] / 8 - 0.5, xy[:, 0] / 8 - 0.5; P = np.c_[r, c, np.ones(len(r))] @ coef; return np.c_[P[:, 1], P[:, 0]] * s_
def hires_to_um(coef, s_, xy):
    A = coef[:2].T; b = coef[2]; rc = np.linalg.solve(A, (xy[:, ::-1] / s_ - b).T).T; return np.c_[(rc[:, 1] + 0.5) * 8, (rc[:, 0] + 0.5) * 8]
def h2_to_h1(xy): return hires_to_um(co["H1"], sf["H1"], (Wh1 @ np.c_[um_to_hires(co["H2"], sf["H2"], xy), np.ones(len(xy))].T).T[:, :2])
# --- omologa X1, metodo S5 (orient_X1.json invariato; affine di H2 ricalcolata come S5 load()) ---
O = json.load(open(INPUTS["orient_X1"])); WhX = np.array(O["H2hires_to_Xhires_colrow"]); coX = np.array(O["array_to_fullres"]).T; sfX = O["hires_scalef"]
def lstsq_coef(tp):
    t = tp[tp.in_tissue == 1]; A = np.c_[t.array_row, t.array_col, np.ones(len(t))]; Y = np.c_[t.pxl_row_in_fullres, t.pxl_col_in_fullres]
    return np.linalg.lstsq(A, Y, rcond=None)[0]
coH2_S5 = lstsq_coef(TP["H2"]); sfH2_S5 = json.load(open(INPUTS["sf_H2"]))["tissue_hires_scalef"]
coX_re = lstsq_coef(TP["X1"]); sfX_re = json.load(open(INPUTS["sf_X1"]))["tissue_hires_scalef"]
CHECK = dict(H2_coef_S5_vs_overlap_maxabs=float(np.abs(coH2_S5 - co["H2"]).max()), X1_coef_recomputed_vs_orient_maxabs=float(np.abs(coX_re - coX).max()),
             H2_sf_S5_vs_overlap=float(sfH2_S5 - sf["H2"]), X1_sf_recomputed_vs_orient=float(sfX_re - sfX), m_X1_recomputed=m["X1"], m_X1_orient=float(O["m_um"]),
             m_H1=m["H1"], m_H2=m["H2"])
def h2_to_x1(xy): return hires_to_um(coX, sfX, (WhX @ np.c_[um_to_hires(coH2_S5, sfH2_S5, xy), np.ones(len(xy))].T).T[:, :2])
# griglia di H2 portata in X1 per tissue_in_X (definizione di S5_explore_orient)
TX, RX, CX = grid(TP["X1"])
rr, cc = [a.ravel() for a in np.meshgrid(np.arange(R2), np.arange(C2), indexing="ij")]; xyg = np.c_[(cc + 0.5) * 8, (rr + 0.5) * 8]
qg = h2_to_x1(xyg); ci, ri = np.rint(qg[:, 0] / 8 - 0.5).astype(int), np.rint(qg[:, 1] / 8 - 0.5).astype(int)
okg = (ri >= 0) & (ri < RX) & (ci >= 0) & (ci < CX); tXg = np.zeros(len(rr), bool); tXg[okg] = TX[ri[okg], ci[okg]] == 1; t2g = T2[rr, cc] == 1
XY = {s: np.c_[(TP[s].array_col.to_numpy() + 0.5) * 8, (TP[s].array_row.to_numpy() + 0.5) * 8] for s in SEC}; INT = {s: TP[s].in_tissue.to_numpy() for s in SEC}
def box_cov(s, x0, y0, side):  # copertura come score() di S3b: quadratini con centro nel quadrato, in_tissue / (side/8)^2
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
                         X1_x0=x[0], X1_y0=x[1], X1_cx=x[3], X1_cy=x[4], X1_frac_true_covered=x[2], X1_coverage=box_cov("X1", x[0], x[1], a.side),
                         X1_tissue_in_X_S5=float(tXg[ins].mean()) if ins.any() else np.nan,
                         X1_in_holdout=bool(x[0] > m["X1"] + 50.0), X1_in_dev=bool(x[0] + a.side < m["X1"] - 50.0)))
    return pd.concat([df.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
def all_ok(A):
    return (A.H1_frac_true_covered >= 0.95) & (A.H1_coverage >= 0.8) & A.X1_in_holdout & (A.X1_coverage >= 0.9)
# --- 3. controllo positivo sulle 10 aree di sviluppo ---
V = pd.read_csv(INPUTS["areas_H2"]); Vh = annotate(V[["tissue", "k", "x0", "y0", "side"]].copy())
H1r = pd.read_csv(INPUTS["areas_H1_hom"]); X1r = pd.read_csv(INPUTS["areas_hom_X1"])
pc = Vh.merge(H1r[["tissue", "k", "x0", "y0", "frac_true_covered", "coverage"]].rename(columns=lambda c: c if c in ("tissue", "k") else f"ref_H1_{c}"), on=["tissue", "k"])
pc = pc.merge(X1r[["tissue", "k", "x0", "y0", "frac_true_covered", "tissue_in_X"]].rename(columns=lambda c: c if c in ("tissue", "k") else f"ref_X1_{c}"), on=["tissue", "k"])
dev = dict(H1_corner=float(np.abs(np.r_[pc.H1_x0 - pc.ref_H1_x0, pc.H1_y0 - pc.ref_H1_y0]).max()),
           X1_corner=float(np.abs(np.r_[pc.X1_x0 - pc.ref_X1_x0, pc.X1_y0 - pc.ref_X1_y0]).max()),
           H1_frac=float(np.abs(pc.H1_frac_true_covered - pc.ref_H1_frac_true_covered).max()), H1_cov=float(np.abs(pc.H1_coverage - pc.ref_H1_coverage).max()),
           X1_frac=float(np.abs(pc.X1_frac_true_covered - pc.ref_X1_frac_true_covered).max()), X1_tissue_in_X=float(np.abs(pc.X1_tissue_in_X_S5 - pc.ref_X1_tissue_in_X).max()))
# candidati di sviluppo: numero per rilassamento (il livello 2 deve dare n_candidates di areas_H2.csv)
dev_counts = {f"{int(s)}_{c}": int(len(candidates(s, c, "dev"))) for s, c in RELAX}
pos_ok = bool(dev["H1_corner"] <= 2 and dev["X1_corner"] <= 2 and dev_counts["750_0.9"] == int(V.n_candidates.iloc[0]) and abs(m["H2"] - float(V.m_um.iloc[0])) < 1e-9)
pc.to_csv(f"{OUT}/positive_control.csv", index=False)
# --- 1-2. meta' tenuta da parte di H2 ---
allc, summ = [], []
for lev, (side, cov) in enumerate(RELAX):
    cd = candidates(side, cov, "hold"); A = annotate(cd); A["relax_level"] = lev; A["coverage_min"] = cov
    A["all_homology_ok"] = all_ok(A)
    g = greedy(A); gy = greedy(A, ("y0", "x0")); A["greedy_disjoint"] = A.index.isin(g)
    ok = A[A.all_homology_ok]; gok = greedy(ok); gok_y = greedy(ok, ("y0", "x0")); A["greedy_disjoint_all_ok"] = A.index.isin(gok)
    summ.append(dict(relax_level=lev, side=side, cov=cov, n_candidates=int(len(A)), max_disjoint_greedy=len(g), max_disjoint_greedy_yx=len(gy),
                     n_H1_GO=int((A.H1_frac_true_covered >= 0.95).sum()), n_H1_GC=int((A.H1_coverage >= 0.8).sum()),
                     n_X1_holdout=int(A.X1_in_holdout.sum()), n_X1_cov=int((A.X1_coverage >= 0.9).sum()),
                     n_all_ok=int(len(ok)), max_disjoint_all_ok=len(gok), max_disjoint_all_ok_yx=len(gok_y),
                     X1_holdout_share=float(A.X1_in_holdout.mean()) if len(A) else np.nan))
    allc.append(A)
C_ = pd.concat(allc, ignore_index=True); S_ = pd.DataFrame(summ)
first = next((r for r in summ if r["max_disjoint_greedy"] >= 10), None)
C_.to_csv(f"{OUT}/holdout_candidates.csv", index=False); S_.to_csv(f"{OUT}/summary_relaxations.csv", index=False)
MD5_AFTER = {k: md5(p) for k, p in INPUTS.items()}
res = dict(m_H2=m["H2"], m_X1=m["X1"], m_H1=m["H1"], checks=CHECK, positive_control_dev=dev, dev_counts=dev_counts, ref_n_candidates_level2=int(V.n_candidates.iloc[0]),
           positive_control_ok=pos_ok, summary=summ, first_sufficient=first, md5_unchanged=MD5_BEFORE == MD5_AFTER, md5=MD5_BEFORE, inputs=INPUTS)
json.dump(res, open(f"{OUT}/result.json", "w"), indent=1, default=float)
print(json.dumps({k: res[k] for k in ("m_H2", "m_X1", "m_H1", "checks", "positive_control_dev", "dev_counts", "ref_n_candidates_level2", "positive_control_ok", "md5_unchanged")}, default=float))
print(S_.to_string(index=False))
# --- 4. figura ---
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 2, figsize=(16, 8.4), facecolor="white")
lv = first["relax_level"] if first else 3; Af = C_[C_.relax_level == lv]
for ax, col, ttl in ((axs[0], "greedy_disjoint", "greedy disjoint candidates (H2 only)"), (axs[1], "greedy_disjoint_all_ok", "greedy disjoint among all-homology-ok")):
    ax.imshow(T2, cmap="Greys", vmin=0, vmax=2.5, extent=(0, C2 * 8, R2 * 8, 0), interpolation="nearest")
    for xv, ls in ((m["H2"] - 50, "--"), (m["H2"] + 50, "--")): ax.axvline(xv, color="tab:purple", ls=ls, lw=1.2)
    for a in V.itertuples():
        ax.add_patch(plt.Rectangle((a.x0, a.y0), a.side, a.side, fill=False, lw=1.8, color="tab:red" if a.tissue == "tumour" else "tab:blue"))
        ax.text(a.x0 + 15, a.y0 + 70, f"{a.tissue[0].upper()}{a.k}", fontsize=7, color="k")
    for a in Af[Af[col]].itertuples():
        okc = "tab:green" if a.all_homology_ok else "tab:orange"
        ax.add_patch(plt.Rectangle((a.x0, a.y0), a.side, a.side, fill=False, lw=1.6, ls="-" if a.all_homology_ok else ":", color=okc))
    n_ = int(Af[col].sum()); ax.set_title(f"{ttl}: n = {n_}  (relax side {Af.side.iloc[0]:.0f} um, cov >= {Af.coverage_min.iloc[0]})", fontsize=10)
    ax.set_xlabel("x = (array_col + 0.5) * 8 [um]"); ax.set_ylabel("y = (array_row + 0.5) * 8 [um]")
from matplotlib.lines import Line2D
h = [Line2D([], [], color="tab:red", lw=2, label="dev areas, tumour (areas_H2.csv)"), Line2D([], [], color="tab:blue", lw=2, label="dev areas, stroma"),
     Line2D([], [], color="tab:green", lw=2, label="hold-out candidate, all homology criteria ok"), Line2D([], [], color="tab:orange", lw=2, ls=":", label="hold-out candidate, fails >= 1 criterion"),
     Line2D([], [], color="tab:purple", ls="--", label=f"m - 50, m + 50 (m = {m['H2']:.0f} um)")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=5, fontsize=8, frameon=False); fig.suptitle("H2 in_tissue mask (8 um bins), hold-out feasibility, no expression read", fontsize=11)
fig.tight_layout(rect=(0, 0.075, 1, 0.97)); fig.savefig(f"{OUT}/fig_holdout_feasibility.png", dpi=110, facecolor="white")
