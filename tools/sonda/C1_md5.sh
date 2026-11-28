#!/usr/bin/env bash
# tools/sonda/C1_md5.sh - costruzione 1: md5 dei file letti (aree di V, parametri del banale, Yalt di S6, tabelle di S3b, S4, S6, S8, unita' X1 di S8).
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans
{ ls $M/S3_sonda/runs/V/H2_*/{bins.parquet,X.parquet,labels_transferred.parquet,exp_labels_expanded.npy,genes.tsv,export.json} $M/S3_sonda/B/params_* \
     $M/S6_sonda/runs/Yalt/H2_*_k0/{bins.parquet,X.parquet,cells.parquet,exp_labels_expanded.npy} $M/S8_sonda/X1/*/cells.parquet $M/S8_sonda/X1/*/unit.json \
     results/sonda/S3b/area_values.csv results/sonda/S3b/h.csv results/sonda/S4/area_values.csv results/sonda/S6/area_values.csv results/sonda/S6/D.json \
     results/sonda/S3c/D.json results/sonda/S8/per_unit.csv results/sonda/S8/A5.json results/sonda/S9/A5_gain.json; } | sort | xargs md5sum > $1
wc -l < $1
