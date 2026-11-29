#!/usr/bin/env bash
# tools/sonda/C3_md5.sh - costruzione 3: md5 dei file letti (quelli di C2, piu' risultati e catene di C2 lette dalla diagnostica e da C3_D).
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans
{ ls $M/S3_sonda/runs/V/H2_*/{bins.parquet,X.parquet,labels_transferred.parquet,exp_labels_expanded.npy,genes.tsv,export.json,rctd_blocks.csv,blocks_counts.mtx} $M/S3_sonda/B/params_* \
     $M/S6_sonda/runs/Yalt/H2_*_k0/{bins.parquet,X.parquet,cells.parquet,exp_labels_expanded.npy} $M/S8_sonda/X1/*/cells.parquet $M/S8_sonda/X1/*/unit.json \
     $M/C1_costr/runs/Ynuc/H2_*_k0/{bins.parquet,X.parquet,cells.parquet,territory.npy,exp_labels_expanded.npy,rctd_blocks.csv,labels_transferred.parquet} $M/C1_costr/params/nuc_profile_* \
     $M/S4_sonda/runs/AE/H2_*_k0/{X.parquet,rctd_blocks.csv} $M/C2_costr/runs/{Gm,Ycp,Ymix}/H2_*_k0/{rctd_blocks.csv,labels_transferred.parquet} \
     results/sonda/S3b/area_values.csv results/sonda/S3b/h.csv results/sonda/S4/area_values.csv results/sonda/S6/area_values.csv results/sonda/S6/D.json \
     results/sonda/S3c/D.json results/sonda/S8/per_unit.csv results/sonda/S8/A5.json results/sonda/S9/A5_gain.json \
     results/costruzione/C1/area_values.csv results/costruzione/C1/D.json results/costruzione/C1/A5.json results/costruzione/C2/area_values.csv results/costruzione/C2/D.json; } | sort | xargs md5sum > $1
wc -l < $1
