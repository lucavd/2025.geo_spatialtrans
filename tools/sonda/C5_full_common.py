"""tools/sonda/C5_full_common.py - costruzione 5, parte 2 (docs/costruzione/REGOLA_C5.md, «Parte 2: check completo»): percorsi e unita' comuni.
Radice $C5F_ROOT (predefinita /mnt/micron/geo_spatialtrans/C5_full), risultati in $C5F_RES (predefinito results/costruzione/C5/full),
unita' $C5F_UNITS (indici 0-9 separati da virgola, o all). La stessa radice serve la prova (C5_full_dev) e il check completo."""
import os, json, hashlib, numpy as np, pandas as pd
M = "/mnt/micron/geo_spatialtrans"; REPO = os.path.expanduser("~/2025.geo_spatialtrans")
ROOT = os.environ.get("C5F_ROOT", f"{M}/C5_full"); RES = os.environ.get("C5F_RES", f"{REPO}/results/costruzione/C5/full")
C3 = f"{M}/C3_costr"; S3 = f"{M}/S3_sonda"; S9 = f"{M}/S9_sonda"; C5P1 = f"{M}/C5_costr/A5"
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
_u = os.environ.get("C5F_UNITS", "all"); IDX = list(range(10)) if _u == "all" else [int(v) for v in _u.split(",")]
ALL = IDX == list(range(10))
def unit(i): t, k = UNITS[i]; return f"H2_{t}_{k}"
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def dump(obj, p):
    os.makedirs(os.path.dirname(p), exist_ok=True); json.dump(obj, open(p + ".tmp", "w"), indent=1, default=float); os.replace(p + ".tmp", p)
def maxdiff(a, b, skip=(), path=""):
    """confronto ricorsivo di due oggetti JSON: (massima differenza assoluta sui numeri, lista delle differenze non numeriche); chiavi in skip ignorate."""
    if isinstance(a, dict) and isinstance(b, dict):
        md, bad = 0.0, []
        if set(a) - set(skip) != set(b) - set(skip): bad.append(f"{path}: chiavi {sorted(set(a) ^ set(b))}")
        for k in (set(a) & set(b)) - set(skip):
            m, bb = maxdiff(a[k], b[k], skip, f"{path}/{k}"); md = max(md, m); bad += bb
        return md, bad
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b): return 0.0, [f"{path}: lunghezza {len(a)} {len(b)}"]
        md, bad = 0.0, []
        for j, (x, y) in enumerate(zip(a, b)):
            m, bb = maxdiff(x, y, skip, f"{path}[{j}]"); md = max(md, m); bad += bb
        return md, bad
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str) or isinstance(b, str):
        return 0.0, ([] if a == b else [f"{path}: {a!r} != {b!r}"])
    x, y = float(a), float(b)
    if np.isnan(x) and np.isnan(y): return 0.0, []
    return float(abs(x - y)), []
