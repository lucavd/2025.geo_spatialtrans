"""tools/sonda/C5_full_prep.py - costruzione 5, parte 2: liste per tools/sonda/S3_chain.sh (formato di C3_run.sh) per la catena HLCA (F2, sulle
cartelle del Ysub rigenerato) e per la catena U (F4, LuCA): per U, cartelle $C5F_ROOT/U/runs/Ysub/<unita'>_k0 con COPIA delle sole esportazioni
(bins.parquet, X.parquet, genes.tsv, cells.parquet, export.json, come tools/sonda/S9_U_prep.py), md5 sorgente = copia.
Uso: .venv/bin/python -B tools/sonda/C5_full_prep.py"""
import os, sys, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import C5_full_common as F
EXPORT = ["bins.parquet", "X.parquet", "genes.tsv", "cells.parquet", "export.json"]
os.makedirs(f"{F.ROOT}/jobs", exist_ok=True); man = []
with open(f"{F.ROOT}/jobs/hlca.tsv", "w") as fh, open(f"{F.ROOT}/jobs/u.tsv", "w") as fu:
    for i in F.IDX:
        u = F.unit(i); t = F.UNITS[i][0]; d = f"{F.ROOT}/runs/Ysub/{u}_k0"; du = f"{F.ROOT}/U/runs/Ysub/{u}_k0"
        assert os.path.exists(f"{d}/C3_check.json"), d
        os.makedirs(du, exist_ok=True)
        for f in EXPORT:
            s, c = f"{d}/{f}", f"{du}/{f}"
            if not os.path.exists(c): shutil.copy2(s, c)
            ms, mc = F.md5(s), F.md5(c); assert ms == mc, (s, ms, mc); man.append(f"{u}\t{s}\t{c}\t{ms}\t{mc}")
        fh.write(f"Ysub\t{u}\t{d}\t{t}\tsimr\tYsub\t0\n"); fu.write(f"Ysub\t{u}\t{du}\t{t}\tsimr\tYsub\t0\n")
open(f"{F.ROOT}/jobs/u_exports_md5.tsv", "w").write("unit\tsrc\tcopy\tmd5_src\tmd5_copy\n" + "\n".join(man) + "\n")
print(f"prep: {len(F.IDX)} unita', {len(man)} file copiati e verificati")
