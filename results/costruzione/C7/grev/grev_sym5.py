# v5: centre of point symmetry of the high-passed cross-correlation map (nucleus mask x parity-normalised UMI).
# Estimator robust to ring-shaped (perinuclear) RNA patterns and to peak asymmetry.
# Convention: shift = pos(RNA) - pos(nucleus) in um; + row = RNA at larger row index; 1 bin = 2 um.
# CI: spatial block bootstrap (5x5 blocks of the area) of the cross-correlation map.
import sys, json, numpy as np, pandas as pd
from scipy import ndimage
from scipy.optimize import minimize
sys.path.insert(0, '/mnt/micron/geo_spatialtrans/C7_run/grev')
from grev_shift import load, shift_labels, OUT

ML = 15   # max lag, bins
RS = 6    # symmetry radius, bins
rng = np.random.default_rng(11)

def parity_norm(U):
    R, C = U.shape
    pr = (np.arange(R)[:, None] % 2)*2 + (np.arange(C)[None, :] % 2)
    m = np.array([U[pr == k].mean() for k in range(4)])
    return U / m[pr] * U.mean()

def block_maps(L, U, nb=5, hp=5):
    M = (L > 0).astype(float); M = M - ndimage.gaussian_filter(M, hp)
    V = parity_norm(U); V = V - ndimage.gaussian_filter(V, hp)
    R, C = M.shape; s = (2*R, 2*C)
    G = np.fft.rfft2(V, s=s)
    re = np.linspace(0, R, nb+1).astype(int); ce = np.linspace(0, C, nb+1).astype(int)
    maps = []
    for i in range(nb):
        for j in range(nb):
            Mb = np.zeros_like(M); Mb[re[i]:re[i+1], ce[j]:ce[j+1]] = M[re[i]:re[i+1], ce[j]:ce[j+1]]
            cc = np.fft.fftshift(np.fft.irfft2(np.conj(np.fft.rfft2(Mb, s=s))*G, s=s))
            maps.append(cc[R-ML:R+ML+1, C-ML:C+ML+1])
    return np.array(maps)

_rr, _cc = np.mgrid[-RS:RS+1, -RS:RS+1].astype(float)
_disk = (_rr**2 + _cc**2) <= RS**2
def asym(c, W):
    # mean squared difference between W(c+x) and W(c-x) over the disk, relative to variance in the disk
    a = ndimage.map_coordinates(W, [ML + c[0] + _rr[_disk], ML + c[1] + _cc[_disk]], order=3, mode='nearest')
    b = ndimage.map_coordinates(W, [ML + c[0] - _rr[_disk], ML + c[1] - _cc[_disk]], order=3, mode='nearest')
    return np.mean((a - b)**2) / (np.var(a) + 1e-30)

def sym_centre(W, lim=6.0):
    # coarse grid then Nelder-Mead
    g = np.arange(-lim, lim + 0.01, 0.5)
    best = min(((asym((x, y), W), x, y) for x in g for y in g))
    r = minimize(asym, [best[1], best[2]], args=(W,), method='Nelder-Mead', options=dict(xatol=0.01, fatol=1e-8))
    x = np.clip(r.x, -lim, lim)
    return x[0]*2.0, x[1]*2.0, float(r.fun)

def peak(W):
    i, j = np.unravel_index(np.argmax(W), W.shape)
    return (i-ML)*2.0, (j-ML)*2.0

def analyse(L, U, nboot=200):
    B = block_maps(L, U); W = B.sum(0)
    sr, sc, f = sym_centre(W); pr, pc = peak(W)
    bs = []
    for _ in range(nboot):
        i = rng.integers(0, len(B), len(B)); x = sym_centre(B[i].sum(0)); bs.append(x[:2])
    bs = np.array(bs) if nboot else np.full((1, 2), np.nan)
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    return dict(s_row=sr, s_col=sc, s_asym=f, s_row_lo=lo[0], s_row_hi=hi[0], s_col_lo=lo[1], s_col_hi=hi[1],
                s_row_se=float(bs[:, 0].std()), s_col_se=float(bs[:, 1].std()), peak_row=pr, peak_col=pc,
                w0_over_max=float(W[ML, ML]/W.max())), W, bs

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'areas':
        areas = [l.strip() for l in open(sys.argv[2]) if l.strip()]
        rows = []
        for d in areas:
            L, U, T = load(d)
            r, W, bs = analyse(L, U)
            tag = d.replace('/', '__')
            np.save(f'{OUT}/sym5W_{tag}.npy', W); np.save(f'{OUT}/sym5boot_{tag}.npy', bs)
            rec = dict(area=d, **r); rows.append(rec); print(json.dumps(rec), flush=True)
        pd.DataFrame(rows).to_csv(sys.argv[3], index=False)
    elif mode == 'sign':
        rows = []
        for d in sys.argv[2:]:
            L, U, T = load(d)
            for (dr, dc) in [(0, 0), (3, 0), (-3, 0), (0, 3), (0, -3)]:
                r, _, _ = analyse(shift_labels(L, dr, dc), U, nboot=0)
                rec = dict(area=d, label_shift_rows=dr, label_shift_cols=dc, expected_delta_row_um=-2*dr, expected_delta_col_um=-2*dc,
                           s_row=r['s_row'], s_col=r['s_col'], peak_row=r['peak_row'], peak_col=r['peak_col'])
                rows.append(rec); print(json.dumps(rec), flush=True)
        pd.DataFrame(rows).to_csv(f'{OUT}/sign_check5.csv', index=False)
