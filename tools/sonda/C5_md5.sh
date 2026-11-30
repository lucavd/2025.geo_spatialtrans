#!/usr/bin/env bash
# tools/sonda/C5_md5.sh - costruzione 5 (docs/costruzione/REGOLA_C5.md): md5 dei file letti dalla parte 1 (simulato Ysub di C3, banale B di S3,
# uscite salvate di ENACT e bin2cell di C3 e S8, parametri, tabelle di riferimento). Uso: bash tools/sonda/C5_md5.sh <file di uscita>
set -uo pipefail
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans
{ find $M/C3_costr/runs/Ysub $M/S3_sonda/runs/B -maxdepth 2 -type f \( -name bins.parquet -o -name X.parquet -o -name genes.tsv -o -name cells.parquet -o -name territory.npy -o -name cell_truth.npz -o -name B_check.json \)
  find $M/C3_costr/A5/Ysub $M/S8_sonda/B $M/S8_sonda/X1 -type f \( -name 'patch_0_0.csv' -o -name exp_b2c.npy -o -name cells.parquet \) -path '*' | grep -v '/chunks/'
  find $M/C3_costr/params -name 'sub_*.npz'; ls $M/S3_sonda/B/params_*.npz $M/S3_sonda/B/params_*.json
  ls results/sonda/S8/per_unit.csv results/sonda/S8/A5.json results/sonda/S9/A5_gain.json results/costruzione/C3/A5_Ysub.json; } | sort | xargs md5sum > "$1"
wc -l < "$1"
