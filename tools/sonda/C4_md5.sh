#!/usr/bin/env bash
# tools/sonda/C4_md5.sh - costruzione 4: md5 dei file letti (quelli di C3 piu' il simulatore di C3, i suoi parametri, A5 e D di C3).
M=/mnt/micron/geo_spatialtrans; cd ~/2025.geo_spatialtrans; T=$(mktemp)
bash tools/sonda/C3_md5.sh $T > /dev/null
{ cat $T | awk '{print $2}'; ls $M/C3_costr/runs/Ysub/H2_*_k0/{bins.parquet,X.parquet,cells.parquet,territory.npy,cell_truth.npz,rctd_blocks.csv,labels_transferred.parquet} \
     $M/C3_costr/params/sub_* $M/C3_costr/A5/Ysub/*/{cells.parquet,unit.json} \
     results/costruzione/C3/area_values.csv results/costruzione/C3/D.json results/costruzione/C3/A5_Ysub.json results/costruzione/C3/A5_per_unit_Ysub.csv; } | sort -u | xargs md5sum > $1
rm -f $T; wc -l < $1
