"""tools/costruzione/C10_mix.py - C10 (docs/costruzione/REGOLA_C10.md): per area, profilo degli UMI per anello di distanza dal nucleo
(S1, stessa formula di area_rings di tools/sonda/C1_params.py, verificata area per area) e quota di UMI di marcatori di altri tipi per anello
(S2: tipo della cellula del nucleo piu' vicino da labels_transferred.parquet, marcatori di M-3 da <ref>/markers_L.csv); mescolamento noto
sul simulato (CP-MIX, dosi DOSES, raggio MIX_R); differenze appaiate per area k, bootstrap sulle 5 aree (B = 2000, seme 20261123,
intervallo (ii) del metro con f = sqrt(n/(n-1)) t(0.975, n-1) / 1.96).
Uscite in results/costruzione/C10/: area_stats.csv, summary.json.
Uso: .venv/bin/python -B tools/costruzione/C10_mix.py dry      (una sola area di Ysub del colon, prova del codice)
     .venv/bin/python -B tools/costruzione/C10_mix.py run      (tutte le aree, poi summary)
     .venv/bin/python -B tools/costruzione/C10_mix.py summary"""
import os, sys, json, time, numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from scipy.spatial import cKDTree
from multiprocessing import Pool
os.chdir(os.path.expanduser("~/2025.geo_spatialtrans")); sys.path.insert(0, "tools/sonda")
from C1_params import EDGES, RING, area_rings, ring_of
M = "/mnt/micron/geo_spatialtrans"; RES = "results/costruzione/C10"; os.makedirs(RES, exist_ok=True)
NB, SEED, MIX_SEED, WORKERS = 2000, 20261123, 20261207, 8
DOSES = [0.0, 0.1, 0.2, 0.3, 0.5]; MIX_R = 10.0; OUT = [3, 4, 5]   # anelli d4, d6, d10: da 2,9 a 10 um
TIS = ("tumour", "stroma"); KS = range(1, 6)
REF = {"lung": f"{M}/S3_sonda/ref/markers_L.csv", "colon": f"{M}/CG_run/ref/markers_L.csv"}
ARMS = {"lung": {"V": "CF_run/runs/V/H2_{t}_{k}", "Ysub": "CF_run/runs/Ysub/H2_{t}_{k}_k0",
                 "Vreg": "C8_run/lung/runs/Vreg/H2_{t}_{k}", "Yreg": "C8_run/lung/runs/Yreg/H2_{t}_{k}_k0",
                 "B0": "CF_run/runs/B/H2_{t}_{k}_k0", "B1": "CF_run/runs/B/H2_{t}_{k}_k1"},
        "colon": {"V": "CG_run/runs/V/P2_{t}_{k}", "Ysub": "CG_run/runs/Ysub/H2_{t}_{k}_k0",
                  "Vreg": "C8_run/colon/runs/Vreg/P2_{t}_{k}", "Yreg": "C8_run/colon/runs/Yreg/H2_{t}_{k}_k0",
                  "B0": "CG_run/runs/B/P2_{t}_{k}_k0", "B1": "CG_run/runs/B/P2_{t}_{k}_k1"}}
PAIRS = {"main": ("Vreg", "Ysub"), "sens": ("V", "Yreg"), "prof": ("V", "Ysub"), "seed": ("B0", "B1"), "banal": ("Vreg", "B")}
F_II = float(np.sqrt(5 / 4) * stats.t.ppf(0.975, 4) / 1.96)

def load(d):
    b = pd.read_parquet(f"{d}/bins.parquet"); T = pd.read_parquet(f"{d}/X.parquet")
    genes = pd.read_csv(f"{d}/genes.tsv", header=None)[0].astype(str).to_numpy(); assert len(set(genes)) == len(genes)
    X = sp.csr_matrix((T.n.to_numpy().astype(float), (T.bin.to_numpy(), T.gene.to_numpy())), shape=(len(b), len(genes)))
    lt = pd.read_parquet(f"{d}/labels_transferred.parquet")
    return b, genes, X, pd.Series(lt.cell_type.to_numpy(), index=lt.label.to_numpy())

def marker_matrix(genes, mk):
    """come F3_3_common.measures (M-3): una colonna per tipo, 1 sui suoi marcatori presenti fra i geni dell'area."""
    types = sorted(mk.cell_type.unique()); gi = pd.Series(np.arange(len(genes)), index=genes); mk = mk[mk.gene.isin(gi.index)]
    Mm = np.zeros((len(genes), len(types)))
    for j, ty in enumerate(types): Mm[gi.reindex(mk.gene[mk.cell_type == ty]).to_numpy().astype(int), j] = 1
    return types, Mm

def geometry(b):
    """quadratini in_reg: anello (ring_of di C1) e etichetta del quadratino di nucleo piu' vicino."""
    reg = b.in_reg.to_numpy().astype(bool); xy = np.c_[b.x_um.to_numpy(), b.y_um.to_numpy()]; lab = b.label.to_numpy().astype(np.int64)
    nm = lab > 0; ring = ring_of(xy, nm, xy[reg]); _, j = cKDTree(xy[nm]).query(xy[reg])
    return reg, xy[reg], ring, lab[nm][j]

def stats_of(Xr, ring, owner, ct, types, Mm):
    """S1 (w per anello) e S2 (1 - UMI dei marcatori del proprio tipo / UMI di tutti i marcatori, per anello, sommati sui quadratini)."""
    u = np.asarray(Xr.sum(axis=1)).ravel(); U = np.bincount(ring, weights=u, minlength=6); N = np.bincount(ring, minlength=6).astype(float)
    w = (U / N) / (u.sum() / len(u))
    ti = pd.Series(np.arange(len(types)), index=types).reindex(ct.reindex(owner).to_numpy()).to_numpy(); ok = ~np.isnan(ti)
    MU = np.asarray(Xr @ Mm); tot = MU.sum(axis=1); own = np.zeros(len(u)); own[ok] = MU[np.flatnonzero(ok), ti[ok].astype(int)]
    num = np.bincount(ring[ok], weights=own[ok], minlength=6); den = np.bincount(ring[ok], weights=tot[ok], minlength=6)
    r = {f"w_{RING[i]}": w[i] for i in range(6)}
    r.update({f"S2_{RING[i]}": 1 - num[i] / den[i] for i in range(6)})
    r["S2_out"] = 1 - num[OUT].sum() / den[OUT].sum(); r["G"] = r["S2_out"] - r["S2_nuc"]
    r["typed_share"] = float(ok.mean()); r["marker_umi_out"] = float(den[OUT].sum())
    return r

def mix(Xr, xy, owner, p, rng):
    """CP-MIX: ogni UMI con probabilita' p va in un quadratino in_reg a distanza <= MIX_R con nucleo piu' vicino diverso (10 tentativi,
    poi resta dov'era); i tipi delle cellule restano quelli della catena."""
    C = Xr.tocoo(); n = rng.binomial(C.data.astype(np.int64), p); keep = C.data - n
    src = np.repeat(C.row, n); gene = np.repeat(C.col, n)
    g = np.floor((xy - xy.min(axis=0)) / 2.0 + 0.5).astype(np.int64); kk = g[:, 0] * 1_000_000 + g[:, 1]
    assert len(np.unique(kk)) == len(kk); key = pd.Series(np.arange(len(xy)), index=kk)
    dst = np.full(len(src), -1); todo = np.arange(len(src))
    for _ in range(10):
        if not len(todo): break
        r = MIX_R * np.sqrt(rng.random(len(todo))); a = 2 * np.pi * rng.random(len(todo))
        q = np.floor((xy[src[todo]] + np.c_[r * np.cos(a), r * np.sin(a)] - xy.min(axis=0)) / 2.0 + 0.5).astype(np.int64)
        j = key.reindex(q[:, 0] * 1_000_000 + q[:, 1]).to_numpy(); ok = ~np.isnan(j); jj = np.where(ok, j, 0).astype(int)
        ok &= owner[jj] != owner[src[todo]]; dst[todo[ok]] = jj[ok]; todo = todo[~ok]
    dst[todo] = src[todo]
    return sp.csr_matrix((keep, (C.row, C.col)), shape=Xr.shape) + sp.csr_matrix((np.ones(len(src)), (dst, gene)), shape=Xr.shape)

def job(a):
    tissue, arm, t, k = a; d = f"{M}/" + ARMS[tissue][arm].format(t=t, k=k); t0 = time.time()
    b, genes, X, ct = load(d); types, Mm = marker_matrix(genes, pd.read_csv(REF[tissue]))
    reg, xy, ring, owner = geometry(b); Xr = X[np.flatnonzero(reg)]
    U, N, ut, nt = area_rings(d); w_c1 = (U / N) / (ut / nt)
    base = stats_of(Xr, ring, owner, ct, types, Mm)
    assert np.allclose([base[f"w_{x}"] for x in RING], w_c1, rtol=1e-12, atol=0, equal_nan=True), (d, "S1 diverso da C1")
    rows = [{"tissue": tissue, "arm": arm, "t": t, "k": k, "dose": np.nan, **base}]
    if arm == "Ysub":
        for p in DOSES:
            rng = np.random.default_rng([MIX_SEED, ["lung", "colon"].index(tissue), TIS.index(t), k, int(round(p * 100))])
            rows.append({"tissue": tissue, "arm": "Ysub_mix", "t": t, "k": k, "dose": p, **stats_of(mix(Xr, xy, owner, p, rng), ring, owner, ct, types, Mm)})
    print(f"{tissue} {arm} {t} {k} {time.time() - t0:.1f}s", flush=True); return rows

def boot(real, sim):
    """differenza appaiata media sulle 5 aree, intervallo (ii) del metro."""
    d = np.asarray(real) - np.asarray(sim); assert len(d) == 5
    rng = np.random.default_rng(SEED); bs = d[rng.integers(0, 5, size=(NB, 5))].mean(axis=1); m = d.mean()
    lo, hi = np.quantile(bs, [0.025, 0.975]); return {"delta": m, "lo": m - F_II * (m - lo), "hi": m + F_II * (hi - m)}

def summary():
    A = pd.read_csv(f"{RES}/area_stats.csv"); out = {"F_II": F_II, "pairs": {}, "cp_mix": {}, "dose_hat": {}, "controls": {}}
    base = A[A.dose.isna()].copy(); B = base[base.arm.isin(["B0", "B1"])].groupby(["tissue", "t", "k"]).mean(numeric_only=True).reset_index()
    B["arm"] = "B"; base = pd.concat([base, B], ignore_index=True)
    def col(tissue, arm, t, c): x = base[(base.tissue == tissue) & (base.arm == arm) & (base.t == t)].sort_values("k"); return x[c].to_numpy()
    for tissue in ARMS:
        for t in TIS:
            for nm, (ra, sa) in PAIRS.items():
                key = f"{tissue}/{t}/{nm}"; out["pairs"][key] = {c: boot(col(tissue, ra, t, c), col(tissue, sa, t, c))
                                                                 for c in ["S2_out", "G", "S2_nuc"] + [f"w_{x}" for x in RING[:5]]}
            mx = A[(A.tissue == tissue) & (A.arm == "Ysub_mix") & (A.t == t)]
            f = mx.groupby("dose").S2_out.mean(); out["cp_mix"][f"{tissue}/{t}"] = {
                "S2_out_by_dose": f.to_dict(), "monotone": bool(np.all(np.diff(f.to_numpy()) > 0)),
                "d30": boot(mx[mx.dose == 0.3].sort_values("k").S2_out, mx[mx.dose == 0.0].sort_values("k").S2_out),
                "dose0_equal_base": bool(np.allclose(mx[mx.dose == 0.0].sort_values("k").S2_out, col(tissue, "Ysub", t, "S2_out"), rtol=1e-12))}
            for ra in ("Vreg", "V"):
                v = col(tissue, ra, t, "S2_out").mean(); ph = float(np.interp(v, f.to_numpy(), f.index.to_numpy())) if f.min() <= v <= f.max() else None
                out["dose_hat"][f"{tissue}/{t}/{ra}"] = {"S2_out": v, "dose": ph, "below_dose0": bool(v < f.min()), "above_max": bool(v > f.max())}
    P = out["pairs"]; cm = out["cp_mix"]
    out["controls"]["CP-MIX"] = all(cm[x]["monotone"] and cm[x]["d30"]["lo"] > 0 for x in cm)
    out["controls"]["CN-0"] = all(cm[x]["dose0_equal_base"] for x in cm)
    out["controls"]["CN-SEED"] = all(P[f"{ti}/{t}/seed"]["S2_out"]["lo"] <= 0 <= P[f"{ti}/{t}/seed"]["S2_out"]["hi"] for ti in ARMS for t in TIS)
    out["controls"]["CP-PROF"] = {f"{ti}/{t}": [x for x in RING[:5] if not P[f"{ti}/{t}/prof"][f"w_{x}"]["lo"] <= 0 <= P[f"{ti}/{t}/prof"][f"w_{x}"]["hi"]]
                                  for ti in ARMS for t in TIS}
    s = {ti: P[f"{ti}/stroma/main"] for ti in ARMS}
    up = all(s[ti]["S2_out"]["lo"] > 0 and s[ti]["G"]["lo"] > 0 and out["dose_hat"][f"{ti}/stroma/Vreg"]["dose"] not in (None, 0.0) for ti in ARMS)
    down = all(s[ti]["S2_out"]["hi"] < 0 for ti in ARMS)
    stop = not (out["controls"]["CP-MIX"] and out["controls"]["CN-0"] and out["controls"]["CN-SEED"])
    out["esito"] = "stop" if stop else (1 if up else (3 if down else 2))
    json.dump(out, open(f"{RES}/summary.json", "w"), indent=1, default=float)
    print(json.dumps({"esito": out["esito"], "controls": out["controls"]}, default=str))

if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "dry":
        rows = job(("colon", "Ysub", "stroma", 1))
        print(pd.DataFrame(rows)[["arm", "dose", "w_nuc", "w_d4", "w_far", "S2_nuc", "S2_out", "G", "typed_share"]].round(4).to_string())
    elif cmd == "run":
        jobs = [(ti, arm, t, k) for ti in ARMS for arm in ARMS[ti] for t in TIS for k in KS]
        with Pool(WORKERS) as pool: rows = [r for rr in pool.map(job, jobs, chunksize=1) for r in rr]
        pd.DataFrame(rows).to_csv(f"{RES}/area_stats.csv", index=False); summary()
    elif cmd == "summary": summary()
