"""tools/costruzione/C7_common.py - costruzione 7 (docs/costruzione/REGOLA_C6.md, «Bracci», «Cancelli» G-MD5): radici, tessuti, aree, semi,
parametri dei bracci, liste per la catena congelata, manifesto md5, controllo d'identita' della prova a vuoto.
Tessuti: lung = le 10 aree Ysub della conferma (CF_run/runs/Ysub/H2_*_k0, etichette H2c_*, riferimento HLCA S3_sonda/ref, come CF_run.sh:
S3_REF=$REFL, CF_jobs.py hlca); colon = le 10 aree Ysub della generalita' (CG_run/runs/Ysub/H2_*_k0, etichette P2_*, riferimento CG_run/ref,
come CG_run.sh jobs_tsv). Indici i = 0..9 = tumore 1..5, stroma 1..5 (CF_common.UNITS, CG_common.UNITS).
Bracci (mode di tools/costruzione/C7_shift.py): Ysf (parametri del proprio tessuto, shift_bg), Ysf_tr (TUTTI i parametri dell'altro tessuto,
fondo b compreso, shift_bg), Ysf_half (come Ysf, w / 2), Ybg (proprio tessuto, bg); Ycopy solo nella prova a vuoto (stub di copia).
Seme dello spostamento: SEED0 + i, uguale fra bracci e fra tessuti per lo stesso indice (numeri casuali comuni).
Variabili: C7_ROOT (predefinito /mnt/micron/geo_spatialtrans/C7_run), C7_RES (predefinito results/costruzione/C7), C7_RECIPE (predefinito
results/costruzione/C7/recipe). Ogni scrittura sotto C7_ROOT o C7_RES (out()); mai sotto CF_run, CG_run, data_*, R5, S2.0.
Uso: .venv/bin/python -B tools/costruzione/C7_common.py layout | params <arms> | simlist <tissues> <arms> <units> <shift_py> |
     jobs <tissue> <arms> <units> <out_tsv> | md5 <tissues> <units> <out_txt> | gmd5 <before> <after> <out_json> |
     ident <tissue> <arm> <units> <out_json> | selftest"""
import os, sys, json, glob, hashlib
REPO = os.path.expanduser("~/2025.geo_spatialtrans"); M = "/mnt/micron/geo_spatialtrans"
ROOT = os.path.abspath(os.environ.get("C7_ROOT", f"{M}/C7_run"))
RES = os.path.abspath(os.path.join(REPO, os.environ.get("C7_RES", "results/costruzione/C7")))
RECIPE = os.path.abspath(os.path.join(REPO, os.environ.get("C7_RECIPE", "results/costruzione/C7/recipe")))
UNITS = [("tumour", k) for k in range(1, 6)] + [("stroma", k) for k in range(1, 6)]
SEED0 = 20261203
TISSUES = {
    "lung": dict(ysub=f"{M}/CF_run/runs/Ysub", ysub_meas=f"{M}/CF_run/measures/Ysub", pfx="H2c", ref=f"{M}/S3_sonda/ref",
                 res=f"{REPO}/results/conferma", djson=("D_conferma.json", ("L", "by", "tumour+stroma", "D", "Ysub")),
                 recipe="params_H2.json", other="colon"),
    "colon": dict(ysub=f"{M}/CG_run/runs/Ysub", ysub_meas=f"{M}/CG_run/measures/Ysub", pfx="P2", ref=f"{M}/CG_run/ref",
                  res=f"{REPO}/results/generalita", djson=("D_generalita.json", ("by", "tumour+stroma", "D", "Ysub")),
                  recipe="params_P2_SR300.json", other="lung"),
}
ARMS = {"Ysf": ("own", 1.0, "shift_bg"), "Ysf_tr": ("other", 1.0, "shift_bg"), "Ysf_half": ("own", 0.5, "shift_bg"), "Ybg": ("own", 1.0, "bg"),
        "Ycopy": ("own", 1.0, "shift_bg")}
KEYS = ("sigma_e", "D", "w", "ell", "b"); SIGMA_IN = 0.7
# file d'uscita del simulatore di Ysub (C3_sim_sub.py, ore 20:14 / 13:22 nelle cartelle) e file della catena (S3_chain.sh: F3.1_b2c.py,
# F3.1_rctd.R, S3_measures.py); ogni file di una cartella Ysub deve stare in uno dei due insiemi (check_dir)
SIM_FILES = ("bins.parquet", "C3_check.json", "cells.parquet", "cells_src.parquet", "cell_truth.npz", "export.json", "genes.tsv",
             "S4_check.json", "territory.npy", "X.parquet")
CHAIN_FILES = ("b2c_label.json", "b2c_label.log", "blocks.csv", "blocks_counts.mtx", "cells_label.parquet", "chain_times.tsv",
               "exp_labels_expanded.npy", "labels_transferred.parquet", "rctd_blocks.csv", "rctd.json", "rctd.log")
FROZEN = tuple(f"{M}/{d}" for d in ("CF_run", "CG_run", "R5", "S2.0", "data_real", "data_lung", "data_bridge", "S3_sonda"))

def dirname(i): t, k = UNITS[i]; return f"H2_{t}_{k}_k0"
def label(tissue, i): t, k = UNITS[i]; return f"{TISSUES[tissue]['pfx']}_{t}_{k}"
def seed(i): return SEED0 + int(i)
def src_dir(tissue, i): return f"{TISSUES[tissue]['ysub']}/{dirname(i)}"
def run_dir(tissue, arm, i): return f"{ROOT}/{tissue}/runs/{arm}/{dirname(i)}"
def params_path(tissue, arm): return f"{ROOT}/{tissue}/params/{arm}.json"
def units_of(s): return list(range(10)) if s == "all" else [int(v) for v in s.split(",")]

def under(p, base):
    p, b = os.path.abspath(p), os.path.abspath(base); return p == b or p.startswith(b.rstrip("/") + "/")
def check_layout():
    for x in (ROOT, RES):
        assert not any(under(x, f) for f in FROZEN), f"C7: {x} sotto una radice congelata"
        assert not under(x, f"{REPO}/results/conferma") and not under(x, f"{REPO}/results/generalita"), x
    return True
def out(p):
    p = os.path.abspath(p); assert under(p, ROOT) or under(p, RES), f"C7: scrittura fuori da C7_ROOT/C7_RES: {p}"
    assert not any(under(p, f) for f in FROZEN), p
    os.makedirs(os.path.dirname(p), exist_ok=True); return p
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def dump(obj, p):
    p = out(p); json.dump(obj, open(p + ".tmp", "w"), indent=1, default=float); os.replace(p + ".tmp", p)

def check_dir(d):
    """ogni file di una cartella Ysub e' del simulatore o della catena; i file del simulatore ci sono tutti."""
    fs = set(os.listdir(d)); extra = fs - set(SIM_FILES) - set(CHAIN_FILES); miss = set(SIM_FILES) - fs
    assert not extra and not miss, (d, sorted(extra), sorted(miss)); return True

# ---------- parametri ----------
def read_recipe(path):
    """mediana per parametro dal file della ricetta. Formati ammessi: {k: x}, {k: {"median": x, ...}}, {"median": {k: x}}, {"params": {...}}."""
    J = json.load(open(path)); outp = {}
    for k in KEYS:
        v = J.get(k, None)
        if v is None:
            for c in ("median", "medians", "params", "estimate"):
                if isinstance(J.get(c), dict) and k in J[c]: v = J[c][k]; break
        if isinstance(v, dict): v = v.get("median", v.get("value"))
        assert isinstance(v, (int, float)) and v == v, f"ricetta {path}: chiave {k} non letta ({v!r})"
        outp[k] = float(v)
    if "sigma_in" in J and isinstance(J["sigma_in"], (int, float)): assert abs(float(J["sigma_in"]) - SIGMA_IN) < 1e-12, J["sigma_in"]
    return outp

def arm_params(tissue, arm, recipe=None):
    """(params, meta) del braccio: parametri dal file della ricetta del tessuto proprio o dell'altro; w x fattore; sigma_in = 0,7."""
    recipe = recipe or RECIPE; src, fac, mode = ARMS[arm]
    t = tissue if src == "own" else TISSUES[tissue]["other"]; f = f"{recipe}/{TISSUES[t]['recipe']}"
    p = read_recipe(f); p["w"] = p["w"] * fac; p["sigma_in"] = SIGMA_IN
    meta = dict(tissue=tissue, arm=arm, mode=mode, params_from=t, recipe_file=f, recipe_md5=md5(f), w_factor=fac,
                rule="REGOLA_C6 «Bracci»" + ("; Ysf_tr: tutti i parametri dell'altro tessuto, fondo b compreso (scelta dichiarata)" if src == "other" else ""))
    return p, meta

def write_params(arms, recipe=None):
    rows = []
    for tissue in TISSUES:
        for arm in arms:
            p, meta = arm_params(tissue, arm, recipe)
            dump(p, params_path(tissue, arm)); dump(meta, params_path(tissue, arm).replace(".json", ".meta.json")); rows.append((tissue, arm, p))
    return rows

def simlist(tissues, arms, units, shift_py):
    """righe per il passo di simulazione: tissue arm i src dst params seed mode shift_py."""
    rows = []
    for t in tissues:
        for a in arms:
            mode = ARMS[a][2]
            for i in units:
                rows.append("\t".join(map(str, (t, a, i, src_dir(t, i), run_dir(t, a, i), params_path(t, a), seed(i), mode, shift_py))))
    return rows

def jobs(tissue, arms, units):
    """righe TSV per tools/sonda/S3_chain.sh: arm unit run_dir tissue side set k (come CF_jobs.py hlca / CG_common.jobs per Ysub)."""
    return [(a, label(tissue, i), run_dir(tissue, a, i), UNITS[i][0], "simr", a, "0") for a in arms for i in units]

# ---------- G-MD5 ----------
def manifest(tissues, units, extra=()):
    """file letti dai bracci e dagli esiti: cartelle Ysub intere (simulatore e catena), misure Ysub, riferimento della catena, tabelle, h e
    D congelati, file della ricetta, e i file in piu' dichiarati (C7_MD5_EXTRA: un percorso per riga, letti dal simulatore dello spostamento)."""
    fs = []
    for t in tissues:
        T = TISSUES[t]
        for i in units:
            d = src_dir(t, i); fs += [f"{d}/{x}" for x in sorted(os.listdir(d))]
            fs.append(f"{T['ysub_meas']}/{label(t, i)}.json")
        fs += sorted(glob.glob(f"{T['ref']}/*"))
        fs += [f"{T['res']}/{x}" for x in ("area_values_L.csv", "area_values_L_VTPB.csv", "h_L.csv", T["djson"][0])]
        r = f"{RECIPE}/{T['recipe']}"
        if os.path.exists(r): fs.append(r)
    fs += list(extra)
    return sorted(set(os.path.abspath(f) for f in fs))

def write_md5(tissues, units, outp):
    ex = []
    e = os.environ.get("C7_MD5_EXTRA", "")
    if e and os.path.exists(e): ex = [l.strip() for l in open(e) if l.strip() and not l.startswith("#")]
    fs = manifest(tissues, units, ex)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as ex_: hs = list(ex_.map(md5, fs))
    p = out(outp); open(p, "w").write("".join(f"{h}  {f}\n" for h, f in zip(hs, fs))); return len(fs)

def gmd5(before, after, outp):
    B = open(before).read().splitlines(); A = open(after).read().splitlines()
    g = {"n_files": len(B), "n_after": len(A), "identical": B == A and len(B) > 0, "diff": sorted(set(B) ^ set(A))[:50],
         "before": before, "after": after}
    g["pass"] = g["identical"]; dump(g, outp); return g

# ---------- prova a vuoto: identita' della catena ----------
TIMING = ("sec", "b2c_sec", "rctd_sec", "measures_sec")
def _cmp_json(a, b, skip=()):
    """confronto chiave per chiave; restituisce (chiavi diverse, scarto massimo sui numeri)."""
    diff, mx = [], 0.0
    for k in sorted(set(a) | set(b)):
        if k in skip: continue
        x, y = a.get(k), b.get(k)
        if x == y: continue
        if isinstance(x, (int, float)) and isinstance(y, (int, float)): mx = max(mx, abs(float(x) - float(y)))
        diff.append(k)
    return diff, mx

def ident(tissue, arm, units):
    """confronto bit per bit fra la cartella del braccio e quella di Ysub: file del simulatore e della catena (md5), JSON senza i tempi,
    misure M-1...M-6 (righe labels = tl e true) senza i tempi e le etichette arm/set."""
    res = {"tissue": tissue, "arm": arm, "units": []}
    for i in units:
        s, d = src_dir(tissue, i), run_dir(tissue, arm, i); u = {"unit": label(tissue, i), "src": s, "dst": d, "files": {}}
        for f in SIM_FILES + CHAIN_FILES:
            if f.endswith(".log") or f == "chain_times.tsv": continue
            a, b = f"{s}/{f}", f"{d}/{f}"
            if not os.path.exists(b): u["files"][f] = "missing"; continue
            if md5(a) == md5(b): u["files"][f] = "identical"; continue
            if f.endswith(".json"):
                dk, mx = _cmp_json(json.load(open(a)), json.load(open(b)), TIMING)
                u["files"][f] = "identical_except_timing" if not dk else f"different keys {dk} max_abs {mx:.3e}"
            else:
                u["files"][f] = "different"
                if f.endswith(".npy"):
                    import numpy as np
                    x, y = np.load(a), np.load(b); u.setdefault("npy_diff", {})[f] = dict(n_diff=int((x != y).sum()), n=int(x.size))
                if f.endswith(".csv"):
                    import pandas as pd
                    x, y = pd.read_csv(a), pd.read_csv(b); num = [c for c in x.columns if c in y.columns and pd.api.types.is_numeric_dtype(x[c])]
                    if x.shape == y.shape: u.setdefault("csv_diff", {})[f] = {c: float((x[c] - y[c]).abs().max()) for c in num if not x[c].equals(y[c])}
        ma = json.load(open(f"{TISSUES[tissue]['ysub_meas']}/{label(tissue, i)}.json"))
        mb_p = f"{ROOT}/{tissue}/measures/{arm}/{label(tissue, i)}.json"
        if not os.path.exists(mb_p): u["measures"] = "missing"
        else:
            mb = json.load(open(mb_p)); rows = []
            for ra in ma:
                rb = [r for r in mb if r["labels"] == ra["labels"]]; assert len(rb) == 1
                dk, mx = _cmp_json(ra, rb[0], TIMING + ("arm", "set"))
                mm = {m: (float(rb[0][m]) - float(ra[m])) for m in ("M1", "M2", "M3", "M4", "M5", "M6")}
                rows.append(dict(labels=ra["labels"], different_keys=dk, max_abs=mx, M_diff=mm, M_bit_identical=all(rb[0][m] == ra[m] for m in mm)))
            u["measures"] = rows
        ok_files = all(v in ("identical", "identical_except_timing") for v in u["files"].values())
        ok_meas = isinstance(u["measures"], list) and all(not r["different_keys"] for r in u["measures"])
        u["identical"] = bool(ok_files and ok_meas); res["units"].append(u)
    res["identical"] = bool(all(u["identical"] for u in res["units"])); return res

def selftest():
    """parametri dei bracci da una ricetta sintetica (valori di prova, non stime) in una cartella temporanea sotto ROOT."""
    import tempfile
    d = out(f"{ROOT}/selftest/recipe/x"); d = os.path.dirname(d)
    fake = {"lung": dict(sigma_e=1.0, D=2.0, w=0.10, ell=3.0, b=0.5), "colon": dict(sigma_e=4.0, D=5.0, w=0.04, ell=6.0, b=0.2)}
    json.dump(fake["lung"], open(f"{d}/params_H2.json", "w"))
    json.dump({"median": fake["colon"], "sigma_in": 0.7}, open(f"{d}/params_P2_SR300.json", "w"))
    ok = []
    for t in TISSUES:
        o = TISSUES[t]["other"]
        p, m = arm_params(t, "Ysf", d); ok.append(all(p[k] == fake[t][k] for k in KEYS) and p["sigma_in"] == 0.7 and m["mode"] == "shift_bg")
        p, m = arm_params(t, "Ysf_tr", d); ok.append(all(p[k] == fake[o][k] for k in KEYS) and m["params_from"] == o)
        p, m = arm_params(t, "Ysf_half", d); ok.append(p["w"] == fake[t]["w"] / 2 and all(p[k] == fake[t][k] for k in KEYS if k != "w"))
        p, m = arm_params(t, "Ybg", d); ok.append(m["mode"] == "bg" and p["b"] == fake[t]["b"])
    ok.append([seed(i) for i in range(10)] == list(range(SEED0, SEED0 + 10)))
    ok.append(len(set(dirname(i) for i in range(10))) == 10 and label("lung", 5) == "H2c_stroma_1" and label("colon", 0) == "P2_tumour_1")
    try: out(f"{M}/CF_run/x"); ok.append(False)
    except AssertionError: ok.append(True)
    return ok

if __name__ == "__main__":
    check_layout(); a = sys.argv[1:]; cmd = a[0]
    if cmd == "layout": print("C7", ROOT, RES, RECIPE)
    elif cmd == "params":
        for t, arm, p in write_params(a[1].split(",")): print(t, arm, json.dumps(p))
    elif cmd == "simlist": print("\n".join(simlist(a[1].split(","), a[2].split(","), units_of(a[3]), a[4])))
    elif cmd == "jobs":
        rows = jobs(a[1], a[2].split(","), units_of(a[3]))
        for r in rows: assert os.path.isdir(r[2]) and all(os.path.exists(f"{r[2]}/{f}") for f in SIM_FILES), r[2]
        open(out(a[4]), "w").write("".join("\t".join(r) + "\n" for r in rows)); print(a[4], len(rows), "righe")
    elif cmd == "md5": print(write_md5(a[1].split(","), units_of(a[2]), a[3]), "file")
    elif cmd == "gmd5": g = gmd5(a[1], a[2], a[3]); print("G-MD5", g["pass"], g["n_files"])
    elif cmd == "ident": r = ident(a[1], a[2], units_of(a[3])); dump(r, a[4]); print("IDENT", a[1], a[2], r["identical"])
    elif cmd == "selftest":
        ok = selftest(); print("SELFTEST", "PASS" if all(ok) else "FAIL", ok); sys.exit(0 if all(ok) else 1)
    else: raise SystemExit(cmd)
