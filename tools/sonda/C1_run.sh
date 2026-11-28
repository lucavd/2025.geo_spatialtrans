#!/usr/bin/env bash
# tools/sonda/C1_run.sh - costruzione 1 (docs/costruzione/REGOLA_C1.md): md5 prima, parametri, simulazione (Yone, Ynuc, Yrand), cancelli della
# simulazione, A5 su Ynuc (bin2cell + ENACT), catena di S3 invariata su Ynuc poi Yrand, tabella, md5 dopo, D. Rilanciabile: ogni passo salta
# cio' che esiste. Processi della catena e di A5 da $C1_ROOT/WORKERS.
set -uo pipefail
cd ~/2025.geo_spatialtrans
export C1_ROOT=/mnt/micron/geo_spatialtrans/C1_costr; export S3_ROOT=$C1_ROOT S3_REF=/mnt/micron/geo_spatialtrans/S3_sonda/ref
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=results/costruzione/C1; mkdir -p $C1_ROOT/jobs $R; [ -f $C1_ROOT/WORKERS ] || echo 5 > $C1_ROOT/WORKERS; W=$(cat $C1_ROOT/WORKERS)
[ -f $R/md5_before.txt ] || bash tools/sonda/C1_md5.sh $R/md5_before.txt
[ -f $R/nuc_profile.json ] || .venv/bin/python -B tools/sonda/C1_params.py > $C1_ROOT/params.log 2>&1 || { echo "PARAMS FAIL"; exit 1; }
echo "sim start $(date)"; .venv/bin/python -B tools/sonda/C1_sim_nuc.py 3 Yone,Ynuc,Yrand all > $C1_ROOT/sim.log 2>&1 || { echo "SIM FAIL"; exit 1; }
.venv/bin/python -B tools/sonda/C1_sim_nuc.py gates || { echo "GATES SIM FAIL"; exit 1; }
echo "A5 start $(date)"
a5one() { local u=$1; local d=$C1_ROOT/runs/Ynuc/$u; local o=$C1_ROOT/A5/Ynuc/$u
  .venv-b2c/bin/python -B tools/sonda/S8_b2c.py $d $o > $C1_ROOT/a5_b2c_$u.log 2>&1 || { echo "A5 B2C FAIL $u"; return; }
  .venv-enact/bin/python -B tools/sonda/C1_A5.py unit $u > $C1_ROOT/a5_$u.log 2>&1 || { echo "A5 FAIL $u"; return; }; echo "A5 done $u"; }
export -f a5one
.venv-enact/bin/python -B tools/sonda/C1_A5.py list | xargs -P $W -I{} bash -c 'a5one "$@"' _ {}
.venv/bin/python -B tools/sonda/C1_A5.py summary > $C1_ROOT/a5_summary.log 2>&1 || echo "A5 SUMMARY FAIL"
: > $C1_ROOT/jobs/chain.tsv
for a in Ynuc Yrand; do for t in tumour stroma; do for k in 1 2 3 4 5; do u=H2_${t}_${k}
  printf '%s\t%s\t%s\t%s\tsimr\t%s\t0\n' $a $u $C1_ROOT/runs/$a/${u}_k0 $t $a >> $C1_ROOT/jobs/chain.tsv; done; done; done
echo "chain start $(date)"; bash tools/sonda/S3_chain.sh $C1_ROOT/jobs/chain.tsv; echo "chain end $(date)"
.venv/bin/python -B tools/sonda/S3_table.py $C1_ROOT/measures $R/area_values.csv
bash tools/sonda/C1_md5.sh $R/md5_after.txt
cmp -s $R/md5_before.txt $R/md5_after.txt && echo "G-MD5 PASS" || echo "G-MD5 FAIL"
.venv/bin/python -B tools/sonda/C1_D.py > $C1_ROOT/D.log 2>&1; echo "D rc=$?"; tail -40 $C1_ROOT/D.log
