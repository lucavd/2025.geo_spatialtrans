"""tools/generalita/CG_areas.py - prova sul colon, aree (docs/generalita/REGOLA_CG.md, «Aree»): regola di S3 (tools/sonda/S3_areas.py, file
invariato) eseguita con exec dopo sostituzioni testuali contate (ognuna deve comparire una sola volta), come tools/conferma/CF_export.py xv:
  OUT -> <CG_RES>/areas; rilassamenti: solo i livelli 2 e 3 della lista originale, (750, 0,9) poi (750, 0,8) (scelta della conferma);
  espressione e candidati sulla sezione intera (nessuna meta' tenuta da parte), senza l'asserzione finale x <= m - 50; guardia = CG_common.no_guard.
  select   P2, P1, P5 (CG_MODE=colon): <CG_RES>/areas/areas_<sec>.csv e .json; poi G-AREAS in <CG_RES>/G-AREAS.json
  lungpos  controllo positivo: con la sola sostituzione di OUT (radice di prova) il file rifa' results/sonda/S3/areas_H2.csv (md5 identico)
  gate     solo G-AREAS sui file gia' scritti
Uso: .venv/bin/python -B tools/generalita/CG_areas.py <select|lungpos|gate>"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CG_common as CG
import numpy as np, pandas as pd
CG.check_layout(); a = sys.argv[1:]
P_AREAS = f"{CG.SONDA}/S3_areas.py"
REPL_OUT = ('OUT = f"{C.REPO}/results/sonda/S3"', 'OUT = __CG_OUT__')
REPL_COLON = [
    ("for lev, (side, cov) in enumerate(RELAX):", "for lev, (side, cov) in list(enumerate(RELAX))[2:]:"),
    ("dev = tp[(tp.in_tissue.to_numpy() == 1) & (x8 < m - 50.0)]", "dev = tp[tp.in_tissue.to_numpy() == 1]"),
    ("for x0 in np.arange(0.0, m - 50.0 - side + 1e-9, LAT):", "for x0 in np.arange(0.0, Cc * 8.0 - side + 1e-9, LAT):"),
    ('out["xmax_area_um"] = out.x0 + out.side; assert (out.xmax_area_um <= m - 50.0).all()', 'out["xmax_area_um"] = out.x0 + out.side'),
]
def source(colon):
    src = open(P_AREAS).read(); n = {}
    for old, new in [REPL_OUT] + (REPL_COLON if colon else []):
        n[old] = src.count(old); assert n[old] == 1, (old, n[old]); src = src.replace(old, new)
    return src, n
def run_areas(secs, outdir, colon):
    src, n = source(colon); CG.out(f"{outdir}/x")
    sys.argv = [P_AREAS] + list(secs)
    exec(compile(src, P_AREAS, "exec"), {"__name__": "__main__", "__file__": P_AREAS, "__CG_OUT__": outdir})
    return n
def gate(outdir):
    rows = []; ok_all = True
    for sec in ("P2", "P1", "P5"):
        A = pd.read_csv(f"{outdir}/areas_{sec}.csv"); info = json.load(open(f"{outdir}/areas_{sec}.json"))
        nt, ns = int((A.tissue == "tumour").sum()), int((A.tissue == "stroma").sum())
        disj = all(abs(A.x0[i] - A.x0[j]) >= A.side[i] or abs(A.y0[i] - A.y0[j]) >= A.side[i] for i in range(len(A)) for j in range(i + 1, len(A)))
        side_ok = bool((A.side == 750.0).all()); cov_ok = bool((A.coverage >= A.coverage_min).all()); lev = sorted(set(A.relax_level.astype(int)))
        r = dict(section=sec, n=int(len(A)), n_tumour=nt, n_stroma=ns, disjoint=bool(disj), side_750=side_ok, coverage_ok=cov_ok, relax_levels=lev,
                 coverage_min=sorted(set(A.coverage_min.astype(float))), n_flag_wrong_side=int(A.flag_wrong_side.sum()), m_um=info["m_um"],
                 n_bins_read=info["n_bins_read"], missing_E=info["missing_E"], missing_S=info["missing_S"])
        r["pass"] = bool(r["n"] == 10 and nt == 5 and ns == 5 and disj and side_ok and cov_ok and set(lev) <= {2, 3}); ok_all &= r["pass"]; rows.append(r)
    g = {"G-AREAS": {"pass": bool(ok_all), "n_sections_pass": int(sum(r["pass"] for r in rows)), "by_section": rows}}
    CG.dump(g, f"{CG.RES}/G-AREAS.json"); print(json.dumps({"G-AREAS": ok_all, "by_section": [(r["section"], r["pass"], r["relax_levels"]) for r in rows]}))
    return ok_all
if a[0] == "select":
    assert CG.MODE == "colon"; C = CG.patch_S3_common(); CG.writes_ok()
    od = f"{CG.RES}/areas"; todo = [s for s in ("P2", "P1", "P5") if not os.path.exists(f"{od}/areas_{s}.csv")]
    if todo: print("replacements", run_areas(todo, od, True), flush=True)
    sys.exit(0 if gate(od) else 3)
elif a[0] == "gate":
    sys.exit(0 if gate(f"{CG.RES}/areas") else 3)
elif a[0] == "lungpos":
    assert CG.MODE == "lung"; C = CG.patch_S3_common()
    import S3_common as C0; C0.guard = C0._cg_orig["guard"]                     # guardia originale: la meta' di sviluppo resta controllata
    od = f"{CG.ROOT}/lungpos/areas"; run_areas(["H2"], od, False)
    a1, a2 = f"{od}/areas_H2.csv", f"{CG.REPO}/results/sonda/S3/areas_H2.csv"; ok = CG.md5(a1) == CG.md5(a2)
    j1, j2 = json.load(open(f"{od}/areas_H2.json")), json.load(open(f"{CG.REPO}/results/sonda/S3/areas_H2.json"))
    g = {"areas_H2_csv_md5_equal": ok, "areas_H2_json_equal": j1 == j2, "md5": CG.md5(a1)}; g["pass"] = bool(ok and j1 == j2)
    CG.dump(g, f"{CG.ROOT}/lungpos/areas_check.json"); print(json.dumps(g)); sys.exit(0 if g["pass"] else 3)
else:
    raise SystemExit(a[0])
