#!/usr/bin/env bash
# tools/sonda/C4_run.sh - costruzione 4 (docs/costruzione/REGOLA_C4.md): md5 prima, patch di simulate, G-CODE, simulazione (Y0, Ygeo, Ypos),
# cancelli della simulazione, A5 sui tre bracci e differenze appaiate, catena di S3 invariata su Ygeo, tabella, md5 dopo, D, diagnostica.
# Rilanciabile: ogni passo salta cio' che esiste. Processi da $C4_ROOT/WORKERS. Non esportare C3_ROOT (i parametri dei sottotipi sono quelli di C3).
set -uo pipefail
cd ~/2025.geo_spatialtrans
export C4_ROOT=/mnt/micron/geo_spatialtrans/C4_costr; export S3_ROOT=$C4_ROOT S3_REF=/mnt/micron/geo_spatialtrans/S3_sonda/ref
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=results/costruzione/C4; mkdir -p $C4_ROOT/jobs $R; [ -f $C4_ROOT/WORKERS ] || echo 10 > $C4_ROOT/WORKERS; W=$(cat $C4_ROOT/WORKERS)
[ -f $R/md5_before.txt ] || bash tools/sonda/C4_md5.sh $R/md5_before.txt
.venv/bin/python -B tools/sonda/C4_patch_sim.py
.venv/bin/python -B tools/sonda/S4_test.py > $C4_ROOT/G-CODE.log 2>&1; np=$(grep -c '^PASS' $C4_ROOT/G-CODE.log || true); nf=$(grep -c '^FAIL' $C4_ROOT/G-CODE.log || true)
echo "G-CODE PASS=$np FAIL=$nf"; [ "$np" = "16" ] && [ "$nf" = "0" ] || { echo "G-CODE FAIL"; exit 1; }
echo "sim start $(date)"; .venv/bin/python -B tools/sonda/C4_sim_geo.py $W Y0,Ygeo,Ypos all > $C4_ROOT/sim.log 2>&1 || { echo "SIM FAIL"; exit 1; }
.venv/bin/python -B tools/sonda/C4_sim_geo.py gates || { echo "GATES SIM FAIL"; exit 1; }
echo "A5 start $(date)"
a5one() { local a=$1; local u=$2; local d=$C4_ROOT/runs/$a/$u; local o=$C4_ROOT/A5/$a/$u
  .venv-b2c/bin/python -B tools/sonda/S8_b2c.py $d $o > $C4_ROOT/a5_b2c_${a}_$u.log 2>&1 || { echo "A5 B2C FAIL $a $u"; return; }
  .venv-enact/bin/python -B tools/sonda/C4_A5.py unit $a $u > $C4_ROOT/a5_${a}_$u.log 2>&1 || { echo "A5 FAIL $a $u"; return; }; echo "A5 done $a $u"; }
export -f a5one
for a in Y0 Ygeo Ypos; do .venv-enact/bin/python -B tools/sonda/C4_A5.py list $a | sed "s/^/$a /"; done | xargs -P $W -L 1 bash -c 'a5one "$@"' _
.venv/bin/python -B tools/sonda/C4_A5.py summary > $C4_ROOT/a5_summary.log 2>&1 || echo "A5 SUMMARY FAIL"; tail -60 $C4_ROOT/a5_summary.log
: > $C4_ROOT/jobs/chain.tsv
for t in tumour stroma; do for k in 1 2 3 4 5; do u=H2_${t}_${k}
  printf '%s\t%s\t%s\t%s\tsimr\t%s\t0\n' Ygeo $u $C4_ROOT/runs/Ygeo/${u}_k0 $t Ygeo >> $C4_ROOT/jobs/chain.tsv; done; done
echo "chain start $(date)"; bash tools/sonda/S3_chain.sh $C4_ROOT/jobs/chain.tsv; echo "chain end $(date)"
.venv/bin/python -B tools/sonda/S3_table.py $C4_ROOT/measures $R/area_values.csv
bash tools/sonda/C4_md5.sh $R/md5_after.txt
cmp -s $R/md5_before.txt $R/md5_after.txt && echo "G-MD5 PASS" || echo "G-MD5 FAIL"
.venv/bin/python -B tools/sonda/C4_D.py > $C4_ROOT/D.log 2>&1; echo "D rc=$?"; tail -80 $C4_ROOT/D.log
.venv/bin/python -B tools/sonda/C4_diag_geom.py X1,Ysub,Ygeo,Ypos > $C4_ROOT/diag_after.log 2>&1; echo "diag rc=$?"; cat $C4_ROOT/diag_after.log
