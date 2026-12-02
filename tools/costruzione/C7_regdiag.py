"""tools/costruzione/C7_regdiag.py - C7, diagnostica dell'anomalia della ricetta sul polmone (scarto di registrazione righe al limite
di 6 um in 15/24 tessere): per ogni tessera, correlazione incrociata fra i conteggi per quadratino da 2 um e la frazione di tessuto
della maschera H&E (stessa tessera, stessi quadratini validi), per spostamenti interi di -10..10 quadratini (-20..20 um).
Picco = spostamento che allinea meglio RNA e H&E, indipendente dal modello C2. Controllo: tessere di A23 (P2 SR 4.0.1) di R5 run3.
Descrittiva, nessuna misura M, nessun parametro scelto. Uso: .venv/bin/python -B tools/costruzione/C7_regdiag.py <out.csv>"""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, "tools"); import R5_common as C
K = 10
def one(path, key):
    z = np.load(path); y = z["U"].astype(float); f = C.bin_occupancy(z["f_sub"].astype(float))
    n0, n1 = min(y.shape[0], f.shape[0]), min(y.shape[1], f.shape[1]); y, f = y[:n0, :n1], f[:n0, :n1]
    v = (z["inarr_bin"] & z["inimg_bin"] & ~z["bubble_bin"])[:n0, :n1]
    best, out = None, {}
    for dr in range(-K, K + 1):
        for dc in range(-K, K + 1):
            ys = y[K + dr: n0 - K + dr, K + dc: n1 - K + dc]; fs = f[K: n0 - K, K: n1 - K]
            m = v[K + dr: n0 - K + dr, K + dc: n1 - K + dc] & v[K: n0 - K, K: n1 - K]
            r = np.corrcoef(ys[m], fs[m])[0, 1]; out[(dr, dc)] = r
            if best is None or r > best[2]: best = (dr, dc, r)
    return dict(key=key, tile=os.path.basename(path)[:-4], peak_dr_um=2.0 * best[0], peak_dc_um=2.0 * best[1], r_peak=best[2],
                r_zero=out[(0, 0)], tissue_frac=float(f[v].mean()))
rows = []
for key, pat in (("H2", "/mnt/micron/geo_spatialtrans/C7_run/recipe/tiles/H2/*.npz"), ("P2_SR300", "/mnt/micron/geo_spatialtrans/C7_run/recipe/tiles/P2/*.npz"),
                 ("A23_R5", "/mnt/micron/geo_spatialtrans/R5/run3/tiles/A23/*.npz")):
    for p in sorted(glob.glob(pat)): rows.append(one(p, key))
D = pd.DataFrame(rows); D.to_csv(sys.argv[1], index=False)
for k, g in D.groupby("key"):
    print(k, "n", len(g), "median peak dr", g.peak_dr_um.median(), "dc", g.peak_dc_um.median(),
          "|dr|>=6:", int((g.peak_dr_um.abs() >= 6).sum()), "r0 %.3f rpk %.3f" % (g.r_zero.median(), g.r_peak.median()))
