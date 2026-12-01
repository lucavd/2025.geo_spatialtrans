"""tools/conferma/CF_jobs.py - conferma: liste per tools/sonda/S3_chain.sh (via C5_full_chain.sh) e copie delle esportazioni per la catena U.
  hlca <name> <arm,arm,..>   <CF_ROOT>/jobs/hlca_<name>.tsv, cartelle dei bracci del modo (formato di S3_jobs.py, S3b_run.sh:15-22, C5_full_prep.py:18)
  u <name> <arm,arm,..>      copie delle sole esportazioni (bins.parquet, X.parquet, genes.tsv, cells.parquet, export.json; B anche B_check.json,
                             come S9_U_prep.py:7,23 e C5_full_prep.py:7-17) in <CF_ROOT>/U/runs/<arm>/<cartella>, md5 sorgente = copia;
                             <CF_ROOT>/jobs/u_<name>.tsv e u_<name>_exports_md5.tsv
Unita' = CF_UNITS. Etichette: CF_common.label (H2c_/H1c_ in hold). Uso: .venv/bin/python -B tools/conferma/CF_jobs.py <hlca|u> <name> <arms>"""
import os, sys, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import CF_common as CF
CF.check_layout()
mode, name, arms = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
EXPORT = ["bins.parquet", "X.parquet", "genes.tsv", "cells.parquet", "export.json"]
if mode == "hlca":
    rows = CF.chain_rows(arms)
    for r in rows: assert os.path.exists(f"{r[2]}/export.json"), r[2]
    with open(CF.out(f"{CF.ROOT}/jobs/hlca_{name}.tsv"), "w") as f:
        for r in rows: f.write("\t".join(r) + "\n")
elif mode == "u":
    rows = CF.chain_rows(arms, copy_root=CF.RT["U"]); src = CF.chain_rows(arms); man = []
    for r, s in zip(rows, src):
        files = EXPORT + (["B_check.json"] if r[0] == "B" else [])
        for fn in files:
            a, b = f"{s[2]}/{fn}", CF.out(f"{r[2]}/{fn}")
            if not os.path.exists(b): shutil.copy2(a, b)
            ma, mb = CF.md5(a), CF.md5(b); assert ma == mb, (a, ma, mb); man.append("\t".join((r[1], a, b, ma, mb)))
    with open(CF.out(f"{CF.ROOT}/jobs/u_{name}.tsv"), "w") as f:
        for r in rows: f.write("\t".join(r) + "\n")
    open(CF.out(f"{CF.ROOT}/jobs/u_{name}_exports_md5.tsv"), "w").write("unit\tsrc\tcopy\tmd5_src\tmd5_copy\n" + "\n".join(man) + "\n")
else:
    raise SystemExit(mode)
print(mode, name, arms, len(rows), "righe")
