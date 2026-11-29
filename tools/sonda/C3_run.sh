#!/usr/bin/env bash
# tools/sonda/C3_run.sh - costruzione 3 (docs/costruzione/REGOLA_C3.md): md5 prima, patch di simulate, G-CODE, sottotipi, simulazione (Y0, Ysub, Ysp,
# Yden), cancelli della simulazione, A5 su Ysub, catena di S3 invariata su Ysub, Ysp, Yden, tabella, md5 dopo, D, diagnostica di confusione.
# Rilanciabile: ogni passo salta cio' che esiste. Processi della catena e di A5 da $C3_ROOT/WORKERS.
set -uo pipefail
cd ~/2025.geo_spatialtrans
export C3_ROOT=/mnt/micron/geo_spatialtrans/C3_costr; export S3_ROOT=$C3_ROOT S3_REF=/mnt/micron/geo_spatialtrans/S3_sonda/ref
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=results/costruzione/C3; mkdir -p $C3_ROOT/jobs $R; [ -f $C3_ROOT/WORKERS ] || echo 15 > $C3_ROOT/WORKERS; W=$(cat $C3_ROOT/WORKERS)
[ -f $R/md5_before.txt ] || bash tools/sonda/C3_md5.sh $R/md5_before.txt
.venv/bin/python -B tools/sonda/C3_patch_sim.py
.venv/bin/python -B tools/sonda/S4_test.py > $C3_ROOT/G-CODE.log 2>&1; np=$(grep -c '^PASS' $C3_ROOT/G-CODE.log || true); nf=$(grep -c '^FAIL' $C3_ROOT/G-CODE.log || true)
echo "G-CODE PASS=$np FAIL=$nf"; [ "$np" = "16" ] && [ "$nf" = "0" ] || { echo "G-CODE FAIL"; exit 1; }
echo "fit start $(date)"; .venv/bin/python -B tools/sonda/C3_sim_sub.py fit > $C3_ROOT/fit.log 2>&1 || { echo "FIT FAIL"; exit 1; }
echo "sim start $(date)"; .venv/bin/python -B tools/sonda/C3_sim_sub.py 4 Y0,Ysub,Ysp,Yden all > $C3_ROOT/sim.log 2>&1 || { echo "SIM FAIL"; exit 1; }
.venv/bin/python -B tools/sonda/C3_sim_sub.py gates || { echo "GATES SIM FAIL"; exit 1; }
echo "A5 start $(date)"
a5one() { local a=$1; local u=$2; local d=$C3_ROOT/runs/$a/$u; local o=$C3_ROOT/A5/$a/$u
  .venv-b2c/bin/python -B tools/sonda/S8_b2c.py $d $o > $C3_ROOT/a5_b2c_${a}_$u.log 2>&1 || { echo "A5 B2C FAIL $a $u"; return; }
  .venv-enact/bin/python -B tools/sonda/C3_A5.py unit $a $u > $C3_ROOT/a5_${a}_$u.log 2>&1 || { echo "A5 FAIL $a $u"; return; }; echo "A5 done $a $u"; }
export -f a5one
.venv-enact/bin/python -B tools/sonda/C3_A5.py list Ysub | sed "s/^/Ysub /" | xargs -P $W -L 1 bash -c 'a5one "$@"' _
.venv/bin/python -B tools/sonda/C3_A5.py summary Ysub > $C3_ROOT/a5_summary_Ysub.log 2>&1 || echo "A5 SUMMARY FAIL Ysub"
: > $C3_ROOT/jobs/chain.tsv
for a in Ysub Ysp Yden; do for t in tumour stroma; do for k in 1 2 3 4 5; do u=H2_${t}_${k}
  printf '%s\t%s\t%s\t%s\tsimr\t%s\t0\n' $a $u $C3_ROOT/runs/$a/${u}_k0 $t $a >> $C3_ROOT/jobs/chain.tsv; done; done; done
echo "chain start $(date)"; bash tools/sonda/S3_chain.sh $C3_ROOT/jobs/chain.tsv; echo "chain end $(date)"
.venv/bin/python -B tools/sonda/S3_table.py $C3_ROOT/measures $R/area_values.csv
bash tools/sonda/C3_md5.sh $R/md5_after.txt
cmp -s $R/md5_before.txt $R/md5_after.txt && echo "G-MD5 PASS" || echo "G-MD5 FAIL"
.venv/bin/python -B tools/sonda/C3_D.py > $C3_ROOT/D.log 2>&1; echo "D rc=$?"; tail -80 $C3_ROOT/D.log
.venv/bin/python -B tools/sonda/C3_diag_confusion.py $R/after > $C3_ROOT/diag_after.log 2>&1; echo "diag rc=$?"
