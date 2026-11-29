#!/usr/bin/env bash
# tools/sonda/C2_run.sh - costruzione 2 (docs/costruzione/REGOLA_C2.md): md5 prima, G-CODE, simulazione (Y0, Ymix, Ycp, Gm), cancelli della
# simulazione, A5 su Ymix e Ycp, catena di S3 invariata su Ymix, Ycp, Gm, tabella, md5 dopo, D. Rilanciabile: ogni passo salta cio' che esiste.
# Processi della catena e di A5 da $C2_ROOT/WORKERS.
set -uo pipefail
cd ~/2025.geo_spatialtrans
export C2_ROOT=/mnt/micron/geo_spatialtrans/C2_costr; export S3_ROOT=$C2_ROOT S3_REF=/mnt/micron/geo_spatialtrans/S3_sonda/ref
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=results/costruzione/C2; mkdir -p $C2_ROOT/jobs $R; [ -f $C2_ROOT/WORKERS ] || echo 10 > $C2_ROOT/WORKERS; W=$(cat $C2_ROOT/WORKERS)
[ -f $R/md5_before.txt ] || bash tools/sonda/C2_md5.sh $R/md5_before.txt
.venv/bin/python -B tools/sonda/S4_test.py > $C2_ROOT/G-CODE.log 2>&1; np=$(grep -c '^PASS' $C2_ROOT/G-CODE.log || true); nf=$(grep -c '^FAIL' $C2_ROOT/G-CODE.log || true)
echo "G-CODE PASS=$np FAIL=$nf"; [ "$np" = "16" ] && [ "$nf" = "0" ] || { echo "G-CODE FAIL"; exit 1; }
echo "sim start $(date)"; .venv/bin/python -B tools/sonda/C2_sim_het.py 4 Y0,Ymix,Ycp,Gm all > $C2_ROOT/sim.log 2>&1 || { echo "SIM FAIL"; exit 1; }
.venv/bin/python -B tools/sonda/C2_sim_het.py gates || { echo "GATES SIM FAIL"; exit 1; }
echo "A5 start $(date)"
a5one() { local a=$1; local u=$2; local d=$C2_ROOT/runs/$a/$u; local o=$C2_ROOT/A5/$a/$u
  .venv-b2c/bin/python -B tools/sonda/S8_b2c.py $d $o > $C2_ROOT/a5_b2c_${a}_$u.log 2>&1 || { echo "A5 B2C FAIL $a $u"; return; }
  .venv-enact/bin/python -B tools/sonda/C2_A5.py unit $a $u > $C2_ROOT/a5_${a}_$u.log 2>&1 || { echo "A5 FAIL $a $u"; return; }; echo "A5 done $a $u"; }
export -f a5one
for a in Ymix Ycp; do .venv-enact/bin/python -B tools/sonda/C2_A5.py list $a | sed "s/^/$a /"; done | xargs -P $W -L 1 bash -c 'a5one "$@"' _
for a in Ymix Ycp; do .venv/bin/python -B tools/sonda/C2_A5.py summary $a > $C2_ROOT/a5_summary_$a.log 2>&1 || echo "A5 SUMMARY FAIL $a"; done
: > $C2_ROOT/jobs/chain.tsv
for a in Ymix Ycp Gm; do for t in tumour stroma; do for k in 1 2 3 4 5; do u=H2_${t}_${k}
  printf '%s\t%s\t%s\t%s\tsimr\t%s\t0\n' $a $u $C2_ROOT/runs/$a/${u}_k0 $t $a >> $C2_ROOT/jobs/chain.tsv; done; done; done
echo "chain start $(date)"; bash tools/sonda/S3_chain.sh $C2_ROOT/jobs/chain.tsv; echo "chain end $(date)"
.venv/bin/python -B tools/sonda/S3_table.py $C2_ROOT/measures $R/area_values.csv
bash tools/sonda/C2_md5.sh $R/md5_after.txt
cmp -s $R/md5_before.txt $R/md5_after.txt && echo "G-MD5 PASS" || echo "G-MD5 FAIL"
.venv/bin/python -B tools/sonda/C2_D.py > $C2_ROOT/D.log 2>&1; echo "D rc=$?"; tail -60 $C2_ROOT/D.log
