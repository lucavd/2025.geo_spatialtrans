"""tools/costruzione/C8_shiftest.py - costruzione 8 (docs/costruzione/REGOLA_C8.md, «Ricetta dello sfasamento» punto 1): stimatore dello
sfasamento fra nuclei e RNA della revisione indipendente di C7 (/mnt/micron/geo_spatialtrans/C7_run/grev/grev_sym5.py, funzioni load,
shift_labels di grev_shift.py; parity_norm, block_maps, asym, sym_centre, peak, analyse di grev_sym5.py), matematica copiata invariata;
cambiano solo i percorsi (cartelle assolute) e l'interfaccia. Centro di simmetria della correlazione incrociata passa-alto fra maschera dei
nuclei e UMI normalizzati per parita'; bootstrap su 5 x 5 blocchi dell'area (200 repliche, rng globale con seme 11 come nell'originale).
Convenzione: s = posizione(RNA) - posizione(nucleo) in um; + riga = RNA a indice di riga maggiore; 1 quadratino = 2 um.
shift_labels(L, dr, dc): l'etichetta che stava in (r, c) passa in (r + dr, c + dc); s cambia di (-2 dr, -2 dc).
Uso: .venv/bin/python -B tools/costruzione/C8_shiftest.py areas <out.csv> <dir1> [<dir2> ...]   (cartelle con bins.parquet e X.parquet)"""
import sys, json, numpy as np, pandas as pd
from scipy import ndimage
from scipy.optimize import minimize

ML = 15   # max lag, bins
RS = 6    # symmetry radius, bins
rng = np.random.default_rng(11)

def load(d):
    b = pd.read_parquet(f'{d}/bins.parquet', columns=['bin_id', 'row', 'col', 'label', 'in_tissue'])
    X = pd.read_parquet(f'{d}/X.parquet', columns=['bin', 'n'])
    u = X.groupby('bin')['n'].sum()
    b['umi'] = b['bin_id'].map(u).fillna(0).to_numpy()
    r0, c0 = b.row.min(), b.col.min()
    R = b.row.max() - r0 + 1; C = b.col.max() - c0 + 1
    L = np.zeros((R, C), np.int64); U = np.zeros((R, C)); T = np.zeros((R, C), bool)
    L[b.row - r0, b.col - c0] = b.label; U[b.row - r0, b.col - c0] = b.umi; T[b.row - r0, b.col - c0] = b.in_tissue
    return L, U, T

def shift_labels(L, dr, dc):
    # move labels by (dr,dc) bins: label previously at (r,c) is now at (r+dr,c+dc)
    L2 = np.zeros_like(L); R, C = L.shape
    rs = slice(max(dr, 0), R + min(dr, 0)); rd = slice(max(-dr, 0), R + min(-dr, 0))
    cs = slice(max(dc, 0), C + min(dc, 0)); cd = slice(max(-dc, 0), C + min(-dc, 0))
    L2[rs, cs] = L[rd, cd]
    return L2

def parity_norm(U):
    R, C = U.shape
    pr = (np.arange(R)[:, None] % 2) * 2 + (np.arange(C)[None, :] % 2)
    m = np.array([U[pr == k].mean() for k in range(4)])
    return U / m[pr] * U.mean()

def block_maps(L, U, nb=5, hp=5):
    M = (L > 0).astype(float); M = M - ndimage.gaussian_filter(M, hp)
    V = parity_norm(U); V = V - ndimage.gaussian_filter(V, hp)
    R, C = M.shape; s = (2 * R, 2 * C)
    G = np.fft.rfft2(V, s=s)
    re = np.linspace(0, R, nb + 1).astype(int); ce = np.linspace(0, C, nb + 1).astype(int)
    maps = []
    for i in range(nb):
        for j in range(nb):
            Mb = np.zeros_like(M); Mb[re[i]:re[i + 1], ce[j]:ce[j + 1]] = M[re[i]:re[i + 1], ce[j]:ce[j + 1]]
            cc = np.fft.fftshift(np.fft.irfft2(np.conj(np.fft.rfft2(Mb, s=s)) * G, s=s))
            maps.append(cc[R - ML:R + ML + 1, C - ML:C + ML + 1])
    return np.array(maps)

_rr, _cc = np.mgrid[-RS:RS + 1, -RS:RS + 1].astype(float)
_disk = (_rr ** 2 + _cc ** 2) <= RS ** 2
def asym(c, W):
    a = ndimage.map_coordinates(W, [ML + c[0] + _rr[_disk], ML + c[1] + _cc[_disk]], order=3, mode='nearest')
    b = ndimage.map_coordinates(W, [ML + c[0] - _rr[_disk], ML + c[1] - _cc[_disk]], order=3, mode='nearest')
    return np.mean((a - b) ** 2) / (np.var(a) + 1e-30)

def sym_centre(W, lim=6.0):
    g = np.arange(-lim, lim + 0.01, 0.5)
    best = min(((asym((x, y), W), x, y) for x in g for y in g))
    r = minimize(asym, [best[1], best[2]], args=(W,), method='Nelder-Mead', options=dict(xatol=0.01, fatol=1e-8))
    x = np.clip(r.x, -lim, lim)
    return x[0] * 2.0, x[1] * 2.0, float(r.fun)

def peak(W):
    i, j = np.unravel_index(np.argmax(W), W.shape)
    return (i - ML) * 2.0, (j - ML) * 2.0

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
                w0_over_max=float(W[ML, ML] / W.max())), W, bs

def areas(dirs, outp, nboot=200):
    rows = []
    for d in dirs:
        L, U, T = load(d); r, W, bs = analyse(L, U, nboot); rows.append(dict(area=d, n_nuc=int(len(np.unique(L[L > 0]))), **r))
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items() if k in ("area", "s_row", "s_col")}), flush=True)
    D = pd.DataFrame(rows); D.to_csv(outp, index=False); return D

if __name__ == '__main__':
    if sys.argv[1] == 'areas': areas(sys.argv[3:], sys.argv[2])
    else: raise SystemExit(sys.argv[1])
