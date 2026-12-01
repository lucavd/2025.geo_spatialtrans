"""tools/conferma/CF_gates.py - conferma: cancelli G-XR (registrazione locale di X1', come tools/sonda/S5_gates.py:10-17: scacchiera p95 <= 2 um,
mediana di |s| dopo la correzione <= 0,5 um, controllo positivo entro 0,3 um per asse, segno) e G-MD5 (md5 prima = dopo).
Uso: .venv/bin/python -B tools/conferma/CF_gates.py xr | md5 <before.txt> <after.txt>"""
import os, sys, glob, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
CF.check_layout(); a = sys.argv[1:]
if a[0] == "xr":
    xr = []
    for f in sorted(glob.glob(f"{CF.RT['S5']}/xen/X1_*/reg.json")):
        r = json.load(open(f)); xr.append({k: r[k] for k in ("unit", "checker_p95_um", "after_s_median_um", "wrongsign_s_median_um", "pos_ok", "sign_ok", "gxr_checker", "gxr_after", "gxr_pass")})
    g = {"n": len(xr), "n_pass": sum(x["gxr_pass"] for x in xr), "n_sign_ok": sum(x["sign_ok"] for x in xr), "per_area": xr}
    g["pass"] = bool(len(xr) == 10 and g["n_pass"] == 10 and g["n_sign_ok"] == 10); CF.dump(g, f"{CF.RES}/gate_xr.json"); print(json.dumps({k: v for k, v in g.items() if k != "per_area"}))
elif a[0] == "md5":
    B = open(a[1]).read().splitlines(); A = open(a[2]).read().splitlines(); diff = sorted(set(B) ^ set(A))
    g = {"before": a[1], "after": a[2], "n_files": len(B), "identical": bool(B == A and len(B) > 0), "n_diff_lines": len(diff), "diff": diff[:20]}
    g["pass"] = g["identical"]; CF.dump(g, f"{CF.RES}/G-MD5.json"); print(json.dumps({k: v for k, v in g.items() if k != "diff"}))
else:
    raise SystemExit(a[0])
