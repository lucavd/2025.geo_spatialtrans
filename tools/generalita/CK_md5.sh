#!/usr/bin/env bash
# tools/generalita/CK_md5.sh - prova sigillata su rene e fegato, cancello G-MD5 (docs/costruzione/REGOLA_C11.md, «Cancelli»): md5 dei file letti
# dalla prova di un tessuto (sezione: matrici da 2 um, posizioni e fattori di scala da 2 e 8 um, H&E; riferimento <CK_ROOT>/ref e atlante
# <M>/CK_run/atlas/<tessuto>; aree e cancelli scritti prima della corsa; tessera di F3.2; file di sviluppo letti all'import dei moduli congelati).
# Uso: bash tools/generalita/CK_md5.sh <kidney|liver> <file di uscita>
set -uo pipefail
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans
T=$1; OUT=$2; R=results/generalita/CK
case $T in kidney) D=$M/data_holdout/HumanKidney_FFPE_SR401; LAB=HumanKidney_FFPE_SR401;; liver) D=$M/data_holdout/RatLiver_6p5mm_SR410; LAB=RatLiver_6p5mm_SR410;;
  *) echo "tessuto: kidney | liver"; exit 2;; esac
CKR=${CK_ROOT:-$M/CK_run/$T}
{ B=$D/binned_outputs_x/binned_outputs
  ls $B/square_002um/{raw,filtered}_feature_bc_matrix.h5 $B/square_0{02,08}um/spatial/{tissue_positions.parquet,scalefactors_json.json} $D/*_tissue_image.btf
  ls $CKR/ref/* 2>/dev/null; find $M/CK_run/atlas/$T -type f 2>/dev/null
  ls $R/$T/areas/* $R/G-REF.json $R/G-AREAS.json $R/G-FROZEN.json $R/G-TILE_$T.json results/F3.2/F3.2_selected_$LAB.csv results/sonda/S3b/overlap.json 2>/dev/null
} 2>/dev/null | grep -v '\.log$' | sort -u | xargs -r -P 4 -n 4 md5sum | sort -k2 > $OUT
wc -l < $OUT
