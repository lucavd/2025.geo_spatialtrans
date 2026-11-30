#!/usr/bin/env bash
# tools/sonda/C5_full_md5.sh - costruzione 5, parte 2 (docs/costruzione/REGOLA_C5.md, «Parte 2: check completo»), cancello G-MD5: md5 dei file letti
# dal check completo (sorgenti della simulazione di C3, uscite di C3 e di S9 usate come riferimento, riferimenti HLCA e LuCA, modello CellTypist, tabelle
# e risultati letti, uscite della parte 1, codice che C3_patch_sim.py potrebbe toccare). Uso: bash tools/sonda/C5_full_md5.sh <file di uscita>
set -uo pipefail
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans
{ ls $M/S3_sonda/runs/V/H2_*/{bins.parquet,X.parquet,genes.tsv,exp_labels_expanded.npy,labels_transferred.parquet,export.json,cells.parquet}
  ls $M/S3_sonda/runs/B/H2_tumour_1_k0/{bins.parquet,X.parquet,cells.parquet} $M/S3_sonda/B/params_* $M/C1_costr/params/nuc_profile_*
  ls $M/S3_sonda/ref/* $M/S9_sonda/U/ref/*
  find $M/C3_costr/params -type f -name 'sub_*'
  find $M/C3_costr/runs/Ysub -maxdepth 2 -type f \( -name X.parquet -o -name bins.parquet -o -name cells.parquet -o -name territory.npy -o -name cell_truth.npz \
       -o -name exp_labels_expanded.npy -o -name blocks.csv -o -name blocks_counts.mtx -o -name rctd_blocks.csv -o -name labels_transferred.parquet \
       -o -name cells_label.parquet -o -name b2c_label.json -o -name rctd.json \)
  find $M/C3_costr/measures/Ysub -type f -name '*.json'
  find $M/C3_costr/A5/Ysub $M/C5_costr/A5/Ysub -maxdepth 2 -type f \( -name unit.json -o -name cells.parquet \)
  ls $M/S9_sonda/C/V/H2_tumour_1* ~/.celltypist/data/models/Human_Lung_Atlas.pkl
  ls $M/data_lung/H2/visium/binned/binned_outputs/square_002um/filtered_feature_bc_matrix.h5 $M/data_lung/X1/xenium/Xenium_V1_Human_Lung_Cancer_FFPE_gene_panel.json
  ls results/sonda/S3b/area_values.csv results/sonda/S3b/h.csv results/sonda/S4/area_values.csv results/sonda/S6/area_values.csv results/sonda/S3c/D.json \
     results/sonda/S4/D.json results/sonda/S6/D.json results/costruzione/C1/area_values.csv results/costruzione/C2/area_values.csv results/costruzione/C2/D.json \
     results/costruzione/C3/area_values.csv results/costruzione/C3/D.json results/costruzione/C3/per_measure.csv results/costruzione/C3/A2_voices.csv \
     results/sonda/S9/U/area_values_U.csv results/sonda/S9/U/h_U.csv results/sonda/S9/C/area_values_C.csv results/sonda/S9/C/h_C.csv \
     results/sonda/S9/C/label_map_level2.csv results/sonda/S9/A4_U.json results/sonda/S9/A4_C.json
  ls results/costruzione/C5/A5.json 2>/dev/null
  ls tools/sonda/S4_sim_arms.py tools/F3.1_b2c.py tools/F3.1_rctd.R tools/F3_3_common.py; } | sort -u | xargs -P 4 -n 20 md5sum | sort -k2 > "$1"
wc -l < "$1"
