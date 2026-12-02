#!/usr/bin/env bash
# tools/costruzione/C7_recipe_run.sh <prep|chain|post> [nproc] - costruzione 7, binario Ricetta (PREREG: results/costruzione/C7/recipe/PREREG_recipe.md).
# prep: md5 prima, sezioni e tessere di H2 e P2 (SR 3.0.0) in parallelo (2 processi), esclusione per le aree di D.
# chain: K2 -> PH-5 -> C2 -> PH-6 per tessera (nproc processi a un thread, predefinito 12), rilanciabile.
# post: unione PH-6, tabelle e cancelli (C7_recipe_summary.py), md5 dopo.
set -euo pipefail
cd ~/2025.geo_spatialtrans
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
unset R5_MASK_R2 S20_F64 || true
PY=".venv/bin/python -B"; R=/mnt/micron/geo_spatialtrans/C7_run/recipe; L=$R/logs; mkdir -p $L
case "$1" in
  prep)
    [ -f results/costruzione/C7/recipe/md5_before.json ] || $PY tools/costruzione/C7_recipe.py md5 before > $L/md5_before.log 2>&1
    $PY tools/costruzione/C7_recipe.py links > $L/links.log 2>&1
    pids=""; for k in H2 P2; do ( [ -f $R/section/${k}_G3.json ] || $PY tools/costruzione/C7_recipe.py section $k > $L/section_$k.log 2>&1; \
      [ -f $R/tiles/${k}_exclusion.json ] || $PY tools/costruzione/C7_recipe.py tiles $k > $L/tiles_$k.log 2>&1 ) & pids="$pids $!"; done
    for p in $pids; do wait $p; done ;;
  chain)
    $PY tools/costruzione/C7_recipe.py chain ${2:-12} >> $L/chain.log 2>&1 ;;
  post)
    $PY tools/costruzione/C7_recipe.py merge > $L/merge.log 2>&1
    $PY tools/costruzione/C7_recipe_summary.py > $L/summary.log 2>&1
    $PY tools/costruzione/C7_recipe.py md5 after > $L/md5_after.log 2>&1 ;;
  *) echo "stage?"; exit 2 ;;
esac
echo "C7_recipe_run $1 done $(date -Is)" >> $L/status.log
