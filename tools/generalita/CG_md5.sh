#!/usr/bin/env bash
# tools/generalita/CG_md5.sh - prova sul colon, cancello G-MD5 (docs/generalita/REGOLA_CG.md): md5 dei file letti dalla prova (sezioni del colon,
# H&E, Flex, riferimento del colon, uscite della conferma e di sviluppo lette dal braccio Ylung e da G-FROZEN, dati del polmone letti da G-FROZEN).
# Uso: bash tools/generalita/CG_md5.sh <file di uscita>
set -uo pipefail
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans
{ for d in $M/data_bridge/CRC_P2_SR300 $M/data_holdout/CRC_P1_SR300 $M/data_holdout/CRC_P5_SR300; do
    ls $d/binned_outputs_x/binned_outputs/square_002um/{raw,filtered}_feature_bc_matrix.h5 $d/binned_outputs_x/binned_outputs/square_008um/filtered_feature_bc_matrix.h5 \
       $d/binned_outputs_x/binned_outputs/square_0{02,08}um/spatial/{tissue_positions.parquet,scalefactors_json.json}; done
  ls $M/data_holdout/CRC_P{1,5}_SR300/*_tissue_image.btf $M/data_real/Visium_HD_Human_Colon_Cancer/Visium_HD_Human_Colon_Cancer_tissue_image.btf
  ls $M/S2.2/atlas/crc/crc_count_filtered_feature_bc_matrix.h5 $M/S2.2/atlas/crc/SingleCell_MetaData.csv.gz $M/CG_run/ref/*
  ls $M/CF_run/C1/params/nuc_profile_*.json $M/CF_run/params/sub_0.* $M/CF_run/B/params_* $M/CF_run/runs/V/H2_*/{bins.parquet,X.parquet,genes.tsv,exp_labels_expanded.npy,labels_transferred.parquet,export.json}
  ls $M/CF_run/runs/Ysub/H2_tumour_1_k0/* $M/CF_run/measures/Ysub/H2c_tumour_1.json $M/CF_run/runs/B/H2_tumour_1_k0/*
  ls $M/S3_sonda/runs/V/H2_tumour_1/* $M/S3_sonda/runs/P/H2_tumour_1/* $M/S3_sonda/seg/H2_tumour_1/* $M/S3_sonda/ref/*
  ls $M/data_lung/H2/visium/binned/binned_outputs/square_0{02,08}um/{raw,filtered}_feature_bc_matrix.h5 $M/data_lung/H2/visium/*_tissue_image.btf
  ls results/sonda/S3/areas_H2.csv results/sonda/S3/areas_H2.json results/riesame/*.csv 2>/dev/null
} 2>/dev/null | grep -v '\.log$' | sort -u | xargs -P 4 -n 4 md5sum | sort -k2 > $1
wc -l < $1
