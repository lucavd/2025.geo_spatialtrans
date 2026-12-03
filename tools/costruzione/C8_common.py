"""tools/costruzione/C8_common.py - costruzione 8 (docs/costruzione/REGOLA_C8.md): parametri dello sfasamento per area (senza l'area
stessa), spostamento delle etichette dei nuclei, liste per la simulazione e per la catena congelata, manifesto md5.
Riusa tools/costruzione/C7_common.py (radici, aree, etichette, md5, out, ident, gmd5) con radici di C8: C7_ROOT = $M/C8_run,
C7_RES = results/costruzione/C8 (impostate qui prima dell'import se non gia' definite).
Bracci (tipo della sorgente, segno, frazione, tessuti): Yreg (Ysub, -1, 1, polmone e colon), Yreg_half (Ysub, -1, 1/2, polmone), Vreg (V, +1, 1,
polmone e colon); prova a vuoto: Yreg0 (Ysub, (0, 0)), Vreg0 (V, (0, 0)), forzando la riscrittura di bins.parquet.
Quadratini dell'area i: (dr, dc) = segno x floor(frazione x s_i / 2 + 0,5) per asse, s_i = mediana delle stime della revisione di C7
(grev_area_shifts.csv, s_row, s_col) sulle altre 9 aree vere V dello stesso tessuto.
Uso: .venv/bin/python -B tools/costruzione/C8_common.py layout | params | apply <src> <dst> <dr> <dc> <kind:sim|real> [--force] |
     simlist <arms> <units> | jobs <tissue> <arms> <units> <out_tsv> | md5 <out_txt> | gmd5 <before> <after> <out_json> |
     ident <tissue> <arm> <units> <out_json>"""
import os, sys, json, math, shutil
M = "/mnt/micron/geo_spatialtrans"
os.environ.setdefault("C7_ROOT", f"{M}/C8_run"); os.environ.setdefault("C7_RES", "results/costruzione/C8")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C7_common as C7
import numpy as np, pandas as pd
ROOT, RES, REPO = C7.ROOT, C7.RES, C7.REPO
GREV = f"{REPO}/results/costruzione/C7/grev/grev_area_shifts.csv"
VDIR = {"lung": f"{M}/CF_run/runs/V", "colon": f"{M}/CG_run/runs/V"}
VPFX = {"lung": "H2", "colon": "P2"}            # nomi delle cartelle V: H2_tumour_1, P2_tumour_1
GREV_PFX = {"lung": "CF_run/runs/V/H2_", "colon": "CG_run/runs/V/P2_"}
DEV = f"{M}/S3_sonda/runs/V"                    # 10 aree di sviluppo di H2 (sonda), fuori dalle aree della conferma
V_FILES = ("bins.parquet", "cells.parquet", "export.json", "genes.tsv", "X.parquet")
ARMS = {"Yreg": ("sim", -1, 1.0, ("lung", "colon")), "Yreg_half": ("sim", -1, 0.5, ("lung",)), "Vreg": ("real", +1, 1.0, ("lung", "colon")),
        "Yreg0": ("sim", 0, 0.0, ("lung", "colon")), "Vreg0": ("real", 0, 0.0, ("lung", "colon"))}
DRY_ARMS = ("Yreg0", "Vreg0")

def vname(t, i): comp, k = C7.UNITS[i]; return f"{VPFX[t]}_{comp}_{k}"
def rnd(x): return int(math.floor(x + 0.5))

def grev_table(t, path=GREV):
    G = pd.read_csv(path); G = G[G.area.str.startswith(GREV_PFX[t])].copy()
    G["name"] = G.area.str.split("/").str[-1]; assert len(G) == 10 and G.name.nunique() == 10, (t, len(G)); return G.set_index("name")

def loo(t, path=GREV, exclude_self=True):
    """s_i (um) = mediana delle altre 9 aree vere dello stesso tessuto, per righe e colonne."""
    G = grev_table(t, path); out = {}
    for i in range(10):
        o = G.drop(index=vname(t, i)) if exclude_self else G
        out[i] = (float(np.median(o.s_row)), float(np.median(o.s_col)))
    return out

def shift_bins(t, arm, i, path=GREV):
    kind, sgn, frac, _ = ARMS[arm]
    if sgn == 0: return (0, 0)
    sr, sc = loo(t, path)[i]; return (sgn * rnd(frac * sr / 2.0), sgn * rnd(frac * sc / 2.0))

def src_dir(t, arm, i): return C7.src_dir(t, i) if ARMS[arm][0] == "sim" else f"{VDIR[t]}/{vname(t, i)}"
def run_dir(t, arm, i): return f"{ROOT}/{t}/runs/{arm}/{os.path.basename(src_dir(t, arm, i))}"

def shift_label_col(b, dr, dc):
    """etichetta in (r, c) -> (r + dr, c + dc); quadratini senza sorgente = 0. Solo la colonna label cambia."""
    key = b.row.to_numpy().astype(np.int64) * 1_000_000 + b.col.to_numpy().astype(np.int64)
    lab = pd.Series(b.label.to_numpy(), index=key)
    src = (b.row.to_numpy().astype(np.int64) - dr) * 1_000_000 + (b.col.to_numpy().astype(np.int64) - dc)
    new = lab.reindex(src).fillna(0).to_numpy().astype(b.label.dtype)
    out = b.copy(); out["label"] = new; return out

def apply(src, dst, dr, dc, kind, force=False):
    files = C7.SIM_FILES if kind == "sim" else V_FILES
    assert os.path.isdir(src) and not os.path.exists(dst), (src, dst)
    for f in files: assert os.path.exists(f"{src}/{f}"), f"{src}/{f}"
    os.makedirs(C7.out(f"{dst}/x").rsplit("/", 1)[0], exist_ok=True)
    for f in files:
        if f == "bins.parquet" and (dr, dc) != (0, 0) or f == "bins.parquet" and force:
            b = pd.read_parquet(f"{src}/{f}"); shift_label_col(b, int(dr), int(dc)).to_parquet(f"{dst}/{f}", index=False)
        else:
            shutil.copy2(f"{src}/{f}", f"{dst}/{f}"); assert C7.md5(f"{src}/{f}") == C7.md5(f"{dst}/{f}"), f
    rec = dict(src=src, dst=dst, dr=int(dr), dc=int(dc), kind=kind, force=bool(force), files=list(files)); C7.dump(rec, f"{dst}.apply.json"); return rec

def params():
    rows = []
    for arm, (kind, sgn, frac, tis) in ARMS.items():
        for t in tis:
            L = loo(t)
            for i in range(10):
                dr, dc = shift_bins(t, arm, i)
                rows.append(dict(tissue=t, arm=arm, i=i, unit=C7.label(t, i), area=vname(t, i), s_row_loo=L[i][0], s_col_loo=L[i][1], dr=dr, dc=dc,
                                 imposed_row_um=-2.0 * dr, imposed_col_um=-2.0 * dc, src=src_dir(t, arm, i), dst=run_dir(t, arm, i)))
    D = pd.DataFrame(rows); D.to_csv(C7.out(f"{RES}/params.csv"), index=False); return D

def simlist(arms, units):
    rows = []
    for a in arms:
        kind, _, _, tis = ARMS[a]
        for t in tis:
            for i in units:
                dr, dc = shift_bins(t, a, i)
                rows.append("\t".join(map(str, (t, a, i, src_dir(t, a, i), run_dir(t, a, i), dr, dc, kind, "--force" if a in DRY_ARMS else ""))))
    return rows

def jobs(t, arms, units):
    """righe per S3_chain.sh / C5_full_chain.sh: arm unit run_dir comp side set k (side: simr per i bracci da Ysub, real per quelli da V)."""
    out = []
    for a in arms:
        kind, _, _, tis = ARMS[a]
        if t not in tis: continue
        for i in units:
            out.append((a, C7.label(t, i), run_dir(t, a, i), C7.UNITS[i][0], "simr" if kind == "sim" else "real", a, "0" if kind == "sim" else "-"))
    return out

def manifest():
    fs = C7.manifest(list(C7.TISSUES), list(range(10)))
    for t in C7.TISSUES:
        for i in range(10):
            d = f"{VDIR[t]}/{vname(t, i)}"; fs += [f"{d}/{x}" for x in sorted(os.listdir(d))]
            fs += [f"{C7.TISSUES[t]['res']}/../conferma/area_values_L_VTPB.csv"] if False else []
    fs += [GREV] + [f"{DEV}/{d}/{x}" for d in sorted(os.listdir(DEV)) for x in ("bins.parquet", "X.parquet")]
    return sorted(set(os.path.abspath(f) for f in fs if not os.path.abspath(f).startswith(os.path.abspath(C7.RECIPE))))

def write_md5(outp):
    from concurrent.futures import ThreadPoolExecutor
    fs = manifest()
    with ThreadPoolExecutor(4) as ex: hs = list(ex.map(C7.md5, fs))
    open(C7.out(outp), "w").write("".join(f"{h}  {f}\n" for h, f in zip(hs, fs))); return len(fs)

if __name__ == "__main__":
    C7.check_layout(); a = sys.argv[1:]; cmd = a[0]
    if cmd == "layout": print("C8", ROOT, RES)
    elif cmd == "params": D = params(); print(D.groupby(["tissue", "arm"])[["dr", "dc"]].agg(lambda x: sorted(set(x))).to_string())
    elif cmd == "apply": print(json.dumps(apply(a[1], a[2], int(a[3]), int(a[4]), a[5], force="--force" in a)))
    elif cmd == "simlist": print("\n".join(simlist(a[1].split(","), C7.units_of(a[2]))))
    elif cmd == "jobs":
        rows = jobs(a[1], a[2].split(","), C7.units_of(a[3]))
        for r in rows: assert os.path.isdir(r[2]), r[2]
        open(C7.out(a[4]), "w").write("".join("\t".join(r) + "\n" for r in rows)); print(a[4], len(rows), "righe")
    elif cmd == "md5": print(write_md5(a[1]), "file")
    elif cmd == "gmd5": g = C7.gmd5(a[1], a[2], a[3]); print("G-MD5", g["pass"], g["n_files"])
    elif cmd == "ident": r = C7.ident(a[1], a[2], C7.units_of(a[3])); C7.dump(r, a[4]); print("IDENT", a[1], a[2], r["identical"])
    else: raise SystemExit(cmd)
