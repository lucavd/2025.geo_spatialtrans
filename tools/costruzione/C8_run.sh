#!/usr/bin/env bash
# tools/costruzione/C8_run.sh - costruzione 8 (docs/costruzione/REGOLA_C8.md): driver rilanciabile come tools/costruzione/C7_run.sh (ogni passo
# salta cio' che esiste; una cartella per unita'), al piu' 20 processi a un thread, guardia termica (Tctl > 90 C: attesa; catene con
# tools/sonda/C5_full_chain.sh). Catena congelata invariata (S3_chain.sh: bin2cell, RCTD, S3_measures.py), tabelle S3_table.py, esiti C8_D.py.
#   run (predefinito): C7_ROOT=$M/C8_run, C7_RES=results/costruzione/C8, bracci Yreg, Yreg_half (polmone), Vreg su 10 + 10 aree; G-MD5 prima e
#       dopo, G-REC prima delle catene (stop se fallisce).
#   dry: C7_ROOT=$M/C8_run/dry, bracci Yreg0, Vreg0 con (0, 0) e riscrittura forzata, area 5 (stroma 1) di entrambi i tessuti, al piu' 4 processi;
#       identita' bit per bit con Ysub e V (C8_D.py --dry).
# Uso: bash tools/costruzione/C8_run.sh   |   prova: C8_MODE=dry bash tools/costruzione/C8_run.sh
set -uo pipefail
cd ~/2025.geo_spatialtrans
M=/mnt/micron/geo_spatialtrans; PY=.venv/bin/python; C=tools/costruzione; MODE=${C8_MODE:-run}
if [ "$MODE" = dry ]; then export C7_ROOT=$M/C8_run/dry C7_RES=$M/C8_run/dry/results; ARMS=Yreg0,Vreg0; UNITS=5; W=4
elif [ "$MODE" = run ]; then export C7_ROOT=$M/C8_run C7_RES=$HOME/2025.geo_spatialtrans/results/costruzione/C8; ARMS=Yreg,Yreg_half,Vreg; UNITS=all; W=${C8_W:-20}; [ "$W" -gt 20 ] && W=20
else echo "C8_MODE: run | dry"; exit 2; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
L=$C7_ROOT/logs; mkdir -p $L $C7_RES $C7_ROOT/jobs
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
cool() { while awk -v t="$(tctl)" 'BEGIN{exit !(t > 90)}'; do echo "$(date +%s) Tctl > 90, attesa" >> $L/driver.log; sleep 60; done; }
t0() { T0=$(date +%s); echo "$(date '+%F %T') start $1" | tee -a $L/driver.log; }
t1() { local t=$(( $(date +%s) - T0 )); printf '%s\t%s\t%s\t%s\n' "$1" "$t" "$MODE" "$W" >> $L/times.tsv; echo "$(date '+%F %T') end $1 ${t} s" | tee -a $L/driver.log; }
fail() { echo "FAIL $*" | tee -a $L/driver.log; exit 1; }
echo "C8_run mode=$MODE root=$C7_ROOT res=$C7_RES arms=$ARMS units=$UNITS W<=$W $(git rev-parse --short HEAD)" | tee -a $L/driver.log
$PY -B $C/C8_common.py params > $L/params.log 2>&1 || fail params
[ "$MODE" = run ] && { [ -f $C7_ROOT/md5_before.txt ] || { t0 md5_before; $PY -B $C/C8_common.py md5 $C7_ROOT/md5_before.txt | tee -a $L/driver.log || fail md5; t1 md5_before; }; }
t0 sim
$PY -B $C/C8_common.py simlist $ARMS $UNITS > $C7_ROOT/jobs/sim.tsv || fail simlist
while IFS=$'\t' read -r t a i src dst dr dc kind force; do
  [ -d "$dst" ] && continue; rm -rf "$dst.tmp" "$dst.tmp.apply.json"
  $PY -B $C/C8_common.py apply "$src" "$dst.tmp" "$dr" "$dc" "$kind" $force >> $L/sim.log 2>&1 && mv "$dst.tmp" "$dst" && mv "$dst.tmp.apply.json" "$dst.apply.json" || fail "sim $t $a $i"
done < $C7_ROOT/jobs/sim.tsv
t1 sim
if [ "$MODE" = run ]; then
  t0 grec; $PY -B $C/C8_grec.py $ARMS $C7_RES/grec_arms.csv $C7_RES/G-REC.json 10 > $L/grec.log 2>&1 || { tail -2 $L/grec.log; fail "G-REC (vedi grec.log): stop"; }; tail -1 $L/grec.log | cut -c1-200; t1 grec
fi
t0 chains
for t in lung colon; do $PY -B $C/C8_common.py jobs $t $ARMS $UNITS $C7_ROOT/jobs/$t.tsv >> $L/jobs.log 2>&1 || fail "jobs $t"; done
nl=$(wc -l < $C7_ROOT/jobs/lung.tsv); nc=$(wc -l < $C7_ROOT/jobs/colon.tsv); WL=$(( W * nl / (nl + nc) )); WC=$((W - WL))
[ $WL -gt $nl ] && WL=$nl; [ $WC -gt $nc ] && WC=$nc; [ $WL -lt 1 ] && WL=1; [ $WC -lt 1 ] && WC=1; cool
bash tools/sonda/C5_full_chain.sh $C7_ROOT/jobs/lung.tsv $C7_ROOT/lung $M/S3_sonda/ref $WL $L/chain_lung.log & PL=$!
bash tools/sonda/C5_full_chain.sh $C7_ROOT/jobs/colon.tsv $C7_ROOT/colon $M/CG_run/ref $WC $L/chain_colon.log & PC=$!
wait $PL; wait $PC
[ "$(cat $L/chain_lung.log $L/chain_colon.log | grep -c FAIL || true)" = "0" ] || fail "catene (vedi chain_*.log)"; t1 chains
t0 esiti
if [ "$MODE" = dry ]; then $PY -B $C/C8_D.py --dry | tee -a $L/driver.log || fail "identita' della prova a vuoto"
else
  for t in lung colon; do python3 tools/sonda/S3_table.py $C7_ROOT/$t/measures $C7_RES/area_values_$t.csv >> $L/tables.log 2>&1 || fail "tabella $t"; done
  $PY -B $C/C8_D.py > $L/C8_D.log 2>&1 || fail "C8_D (vedi C8_D.log)"; tail -1 $L/C8_D.log | cut -c1-400
  t0 md5_after; $PY -B $C/C8_common.py md5 $C7_ROOT/md5_after.txt > /dev/null || fail md5
  $PY -B $C/C8_common.py gmd5 $C7_ROOT/md5_before.txt $C7_ROOT/md5_after.txt $C7_RES/G-MD5.json | tee -a $L/driver.log; t1 md5_after
fi
t1 esiti; echo "$(date '+%F %T') C8_run $MODE fine" | tee -a $L/driver.log
