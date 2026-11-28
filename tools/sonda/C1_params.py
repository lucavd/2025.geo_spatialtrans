"""tools/sonda/C1_params.py - costruzione 1 (docs/costruzione/REGOLA_C1.md): profilo della densita' degli UMI per distanza dal nucleo,
tarato su H2 come gli altri parametri del banale (tools/sonda/S3_Bparams.py): per tessuto, sommando numeratori e denominatori sulle 5 aree
di V, quadratini in_reg, distanza (um) dal centro del quadratino di nucleo (StarDist) piu' vicino, anelli RING (bordi EDGES);
w_r = (UMI per quadratino nell'anello r) / (UMI per quadratino in_reg). Lo stesso da T (H1), solo descrittivo.
Previsione a tabella vuota (prima della catena): sui quadratini e sui nuclei allargati di Yalt (S6), intensita' attesa per quadratino
lambda_b = rho * w(b) / media_in_tissue(w); M-1 e M-2 attesi, poi D(Ynuc_pred) con le altre misure di Yalt e lo stimatore di S6_D invariato.
Uscite: $C1_ROOT/params/nuc_profile_<tissue>.json, results/costruzione/C1/nuc_profile.json, results/costruzione/C1/prediction.json.
Uso: .venv/bin/python -B tools/sonda/C1_params.py"""
import os, sys, json, numpy as np, pandas as pd
from scipy.spatial import cKDTree
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools/sonda")
M = "/mnt/micron/geo_spatialtrans"; ROOT = os.environ.get("C1_ROOT", f"{M}/C1_costr"); RES = "results/costruzione/C1"
EDGES = [0.1, 2.9, 4.5, 6.5, 10.0]; RING = ["nuc", "d2", "d4", "d6", "d10", "far"]
os.makedirs(f"{ROOT}/params", exist_ok=True); os.makedirs(RES, exist_ok=True)

def ring_of(xy_all, nuc_mask, xy_q):
    dist, _ = cKDTree(xy_all[nuc_mask]).query(xy_q); return np.digitize(dist, EDGES, right=True)

def area_rings(d):
    b = pd.read_parquet(f"{d}/bins.parquet"); T = pd.read_parquet(f"{d}/X.parquet")
    umi = np.bincount(T.bin.to_numpy(), weights=T.n.to_numpy().astype(float), minlength=len(b))
    reg = b.in_reg.to_numpy().astype(bool); xy = np.c_[b.x_um.to_numpy(), b.y_um.to_numpy()]
    rg = ring_of(xy, b.label.to_numpy() > 0, xy[reg]); u = umi[reg]
    return np.bincount(rg, weights=u, minlength=6), np.bincount(rg, minlength=6).astype(float), u.sum(), float(reg.sum())

def profile(pat, tissue):
    U = np.zeros(6); N = np.zeros(6); Ut = Nt = 0.0; per = []
    for k in range(1, 6):
        u, n, ut, nt = area_rings(pat.format(t=tissue, k=k)); U += u; N += n; Ut += ut; Nt += nt
        per.append(((u / n) / (ut / nt)).tolist())
    w = (U / N) / (Ut / Nt)
    return {"rings": RING, "edges_um": EDGES, "w": w.tolist(), "frac_bins": (N / Nt).tolist(), "per_area_w": per}

def weights_for(b, w):
    """w(b) per quadratino in tissue di un'area simulata o vera: anello della distanza dal quadratino di nucleo piu' vicino."""
    it = b.in_tissue.to_numpy().astype(bool); xy = np.c_[b.x_um.to_numpy(), b.y_um.to_numpy()]
    out = np.zeros(len(b)); out[it] = np.asarray(w)[ring_of(xy, b.label.to_numpy() > 0, xy[it])]; return out, it

def predict(d, rho, w):
    b = pd.read_parquet(f"{d}/bins.parquet"); exp = np.load(f"{d}/exp_labels_expanded.npy"); reg = b.in_reg.to_numpy().astype(bool)
    wb, it = weights_for(b, w); lam = np.where(it, rho * wb / wb[it].mean(), 0.0)
    nuc = b.label.to_numpy().astype(np.int64); ids, inv = np.unique(nuc[nuc > 0], return_inverse=True)
    nb_all = np.bincount(inv, minlength=len(ids)); nb_reg = np.bincount(inv, weights=reg[nuc > 0].astype(float), minlength=len(ids))
    cs = ids[nb_reg >= 0.5 * nb_all]; m = np.isin(exp, cs); pos = pd.Series(np.arange(len(cs)), index=cs).reindex(exp[m]).to_numpy()
    m2 = np.bincount(pos, weights=lam[m], minlength=len(cs)).mean()
    return float(lam[reg & (exp > 0)].sum() / lam[reg].sum()), float(m2)

if __name__ == "__main__":
    par3 = json.load(open("results/sonda/S3/B_params.json")); out = {}
    for t in ("tumour", "stroma"):
        pV = profile(M + "/S3_sonda/runs/V/H2_{t}_{k}", t); pT = profile(M + "/S3b_sonda/runs/T/H1_{t}_{k}", t)
        out[t] = {"V": pV, "T_descriptive": pT}; json.dump(dict(pV, tissue=t, source="V (H2), 5 areas, in_reg"), open(f"{ROOT}/params/nuc_profile_{t}.json", "w"), indent=1)
        print(t, "w_V", np.round(pV["w"], 3), "w_T", np.round(pT["w"], 3), flush=True)
    json.dump(out, open(f"{RES}/nuc_profile.json", "w"), indent=1)
    import S6_D as S6
    import S3c_D as SC
    U6 = pd.read_csv("results/sonda/S6/area_values.csv"); P = U6[U6.arm == "Yalt"].copy(); rows = []
    for j, r in P.iterrows():
        d = f"{M}/S6_sonda/runs/Yalt/{r.unit}_k0"; rho = par3[r.A]["rho_per_bin"]
        m1f, m2f = predict(d, rho, np.ones(6)); m1, m2 = predict(d, rho, out[r.A]["V"]["w"])
        rows.append(dict(unit=r.unit, A=r.A, M1_Yalt=r.M1, M1_flat_pred=m1f, M1_pred=m1, M2_Yalt=r.M2, M2_flat_pred=m2f, M2_pred=m2))
        P.loc[j, "M1"] = m1; P.loc[j, "M2"] = r.M2 * m2 / m2f
    P["arm"] = "Ynuc_pred"; R = pd.DataFrame(rows); R.to_csv(f"{RES}/prediction_units.csv", index=False)
    data, drop, Vs = SC.load(S6.T3, S6.H3); S6.add(data, pd.read_csv(S6.T4), S6.OLD); S6.add(data, U6, S6.NEW); S6.add(data, P, ("Ynuc_pred",))
    arms = list(SC.ARMS) + list(S6.OLD) + list(S6.NEW) + ["Ynuc_pred"]
    D = {g: {k: float(v) for k, v in SC.D_of(data, arms, ts).items() if k in ("B", "T", "Yalt", "Ynuc_pred")} for g, ts in SC.GROUPS.items()}
    pm = {A: dict(zip(data[A]["meas"], np.round(SC.ssqrt(SC.q_paired(data[A]["X"]["Ynuc_pred"], data[A]["X"]["V"], data[A]["h"])), 3).tolist())) for A in SC.TIS}
    res = {"D_pred": D, "voices_pred": pm, "max_abs_flat_minus_Yalt_M1": float((R.M1_flat_pred - R.M1_Yalt).abs().max()),
           "by_tissue_mean": R.groupby("A")[["M1_Yalt", "M1_flat_pred", "M1_pred", "M2_Yalt", "M2_flat_pred", "M2_pred"]].mean().round(4).to_dict()}
    json.dump(res, open(f"{RES}/prediction.json", "w"), indent=1); print(json.dumps(res, indent=1))
