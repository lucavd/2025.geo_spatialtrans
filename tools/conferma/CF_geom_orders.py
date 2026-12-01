"""cf_geom_orders.py - quanto dipende dall'ordine la dimensione dell'insieme disgiunto massimale (sola geometria, da holdout_candidates.csv).
Greedy con la regola free() di S3_areas su 2000 ordini casuali, seme 20261201; per tutti i candidati e per quelli con tutti i criteri di omologia."""
import numpy as np, pandas as pd, json
D = "/mnt/micron/geo_spatialtrans/CF_explore"; C = pd.read_csv(f"{D}/holdout_candidates.csv"); rng = np.random.default_rng(20261201); NREP = 2000; out = []
def greedy_sizes(A):
    x, y, s = A.x0.to_numpy(), A.y0.to_numpy(), A.side.iloc[0]; n = len(A)
    conf = (np.abs(x[:, None] - x[None]) < s) & (np.abs(y[:, None] - y[None]) < s); sizes = []
    for _ in range(NREP):
        free = np.ones(n, bool); k = 0
        for i in rng.permutation(n):
            if free[i]: k += 1; free &= ~conf[i]
        sizes.append(k)
    return np.array(sizes)
for lev in range(4):
    for sub in ("all", "all_ok"):
        A = C[C.relax_level == lev]; A = A[A.all_homology_ok] if sub == "all_ok" else A
        z = greedy_sizes(A.reset_index(drop=True))
        out.append(dict(relax_level=lev, side=float(A.side.iloc[0]), cov=float(A.coverage_min.iloc[0]), subset=sub, n=len(A), n_orders=NREP, seed=20261201,
                        min=int(z.min()), median=float(np.median(z)), max=int(z.max()), share_ge10=float((z >= 10).mean())))
R = pd.DataFrame(out); R.to_csv(f"{D}/greedy_random_orders.csv", index=False); print(R.to_string(index=False))
