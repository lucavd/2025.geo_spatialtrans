"""tools/conferma/CF_ct.py - conferma, catena C (REGOLA_S9 «Catena C», invariata): tools/sonda/S9_celltypist.py cmd_unit sui bracci della
conferma, con le uscite di bin2cell e RCTD della catena HLCA lette in sola lettura dalle cartelle del modo (CF_common.patch_CT).
  unit <arm> <etichetta>  CT.cmd_unit con RUNDIR, TABLE1 = <CF_RES>/area_values_L.csv (righe arm/run = etichetta), OUT = <CF_ROOT>/C
  rerun                   cancello G-CT (come C5_full.sh:59): CT.cmd_unit("V", "H2_tumour_1") di S9 invariato in <CF_ROOT>/C_rerun
  table <out_csv>         tabella delle righe della catena C nel formato di S9_celltypist.cmd_table (COLS), da <CF_ROOT>/C/*/*.json
Uso: .venv-enact/bin/python -B tools/conferma/CF_ct.py <unit|rerun|table> ..."""
import os, sys, glob, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
import pandas as pd
CF.check_layout(); a = sys.argv[1:]
TABLE_L = f"{CF.RES}/area_values_L.csv"
if a[0] == "unit":
    CT = CF.patch_CT(TABLE_L); CF.out(f"{CT.OUT}/{a[1]}/x"); CT.cmd_unit(a[1], a[2])
elif a[0] == "rerun":
    import S9_celltypist as CT
    CF._set(CT, "OUT", CF.out(f"{CF.ROOT}/C_rerun/x")[:-2], "write"); CT.cmd_unit("V", "H2_tumour_1")
elif a[0] == "table":
    import S9_celltypist as CT
    rows = []
    for f in sorted(glob.glob(f"{CF.RT['C']}/*/*.json")):
        r = json.load(open(f)); r.pop("diag"); rows.append(r)
    U = pd.DataFrame(rows)[CT.COLS]
    for c_ in CT.META: U[c_] = U[c_].astype(str)
    U = U.sort_values(["arm", "A", "run"]).reset_index(drop=True); U.to_csv(CF.out(a[1]), index=False)
    print("table C:", U.groupby(["arm", "A"]).size().to_dict(), "missing M:", int(U[["M1", "M2", "M3", "M4", "M5", "M6"]].isna().sum().sum()))
else:
    raise SystemExit(a[0])
