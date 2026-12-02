#!/usr/bin/env bash
# tools/costruzione/C7_run.sh - costruzione 7 (docs/costruzione/REGOLA_C6.md, «Bracci», «Cancelli» G-MD5, «Regole di esito» 1-4): driver della
# corsa unica dei bracci, rilanciabile come tools/generalita/CG_run.sh (ogni passo salta cio' che esiste; un file o una cartella per unita'),
# al piu' 20 processi a un thread (C7_W), guardia termica (Tctl > 90 C: attesa; catene con tools/sonda/C5_full_chain.sh: due letture > 90 C
# -> W - 4). Codice congelato invariato: catena tools/sonda/S3_chain.sh (bin2cell, RCTD, S3_measures.py), tabelle tools/sonda/S3_table.py,
# metro tools/sonda/S3c_D.py dentro tools/costruzione/C7_D.py.
#   run  (predefinito) C7_ROOT=$M/C7_run, C7_RES=results/costruzione/C7, bracci Ysf, Ysf_tr, Ysf_half, Ybg su 10 + 10 aree (polmone: Ysub della
#        conferma, riferimento HLCA S3_sonda/ref; colon: Ysub della generalita', riferimento CG_run/ref), simulatore tools/costruzione/C7_shift.py,
#        parametri da results/costruzione/C7/recipe/params_H2.json e params_P2_SR300.json.
#   dry  prova a vuoto: C7_ROOT=$M/C7_run/dry, C7_RES=$C7_ROOT/results, braccio Ycopy con lo stub di copia tools/costruzione/C7_shift_stub.py,
#        aree C7_UNITS (predefinito 5 = stroma 1) di entrambi i tessuti, al piu' 4 processi; identita' bit per bit con Ysub (C7_common ident)
#        e C7_D.py --dry (differenze appaiate 0, mutanti del codice, regole con esiti noti).
# Uscite: <C7_ROOT>/{lung,colon}/runs/<braccio>/<area>, <C7_ROOT>/{lung,colon}/measures/<braccio>/<etichetta>.json, <C7_ROOT>/{lung,colon}/params,
# <C7_ROOT>/jobs, <C7_ROOT>/logs (driver.log, times.tsv), <C7_ROOT>/md5_{before,after}.txt; <C7_RES>/area_values_{lung,colon}.csv, esiti.json,
# D_arms.csv, D_diff.csv, voices_diff.csv, area_diff.csv, G-MD5.json. Mai scritture in CF_run, CG_run (C7_common.out, check_layout).
# Variabili: C7_MODE (run | dry), C7_W, C7_UNITS (all o indici 0-9), C7_SHIFT (simulatore), C7_MD5_EXTRA (file con i percorsi dei dati letti
# dal simulatore dello spostamento, uno per riga, per G-MD5).
# Uso: bash tools/costruzione/C7_run.sh   |   prova: C7_MODE=dry bash tools/costruzione/C7_run.sh
set -uo pipefail
cd ~/2025.geo_spatialtrans
M=/mnt/micron/geo_spatialtrans; PY=.venv/bin/python; C=tools/costruzione
MODE=${C7_MODE:-run}
if [ "$MODE" = dry ]; then
  export C7_ROOT=${C7_ROOT:-$M/C7_run/dry}; export C7_RES=${C7_RES:-$C7_ROOT/results}; ARMS=Ycopy; UNITS=${C7_UNITS:-5}
  SHIFT=${C7_SHIFT:-$C/C7_shift_stub.py}; W=${C7_W:-4}; [ "$W" -gt 4 ] && W=4; DRY=--dry
elif [ "$MODE" = run ]; then
  export C7_ROOT=${C7_ROOT:-$M/C7_run}; export C7_RES=${C7_RES:-results/costruzione/C7}; ARMS=${C7_ARMS:-Ysf,Ysf_tr,Ysf_half,Ybg}; UNITS=${C7_UNITS:-all}
  SHIFT=${C7_SHIFT:-$C/C7_shift.py}; W=${C7_W:-20}; [ "$W" -gt 20 ] && W=20; DRY=
else echo "C7_MODE: run | dry"; exit 2; fi
case $C7_RES in /*) ;; *) C7_RES=$HOME/2025.geo_spatialtrans/$C7_RES ;; esac; export C7_RES
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
L=$C7_ROOT/logs; mkdir -p $L $C7_RES $C7_ROOT/jobs
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
cool() { while awk -v t="$(tctl)" 'BEGIN{exit !(t > 90)}'; do echo "$(date +%s) Tctl > 90, attesa" >> $L/driver.log; sleep 60; done; }
t0() { T0=$(date +%s); echo "$(date '+%F %T') start $1" | tee -a $L/driver.log; }
t1() { local t=$(( $(date +%s) - T0 )); printf '%s\t%s\t%s\t%s\t%s\n' "$1" "$t" "$MODE" "$UNITS" "$W" >> $L/times.tsv; echo "$(date '+%F %T') end $1 ${t} s" | tee -a $L/driver.log; }
fail() { echo "FAIL $*" | tee -a $L/driver.log; exit 1; }
$PY -B $C/C7_common.py layout | tee -a $L/driver.log || fail layout
echo "C7_run mode=$MODE root=$C7_ROOT res=$C7_RES arms=$ARMS units=$UNITS W<=$W shift=$SHIFT $(git rev-parse --short HEAD)" | tee -a $L/driver.log
[ -f $SHIFT ] || fail "simulatore $SHIFT assente"
[ "$MODE" = run ] && [ "$UNITS" != all ] && fail "run: servono tutte le 10 aree"
$PY -B $C/C7_common.py selftest > $L/selftest.log 2>&1 || fail "selftest (vedi selftest.log)"
# G-MD5, prima: tutte le 10 aree di entrambi i tessuti (C7_D legge le misure Ysub di tutte le aree)
[ -f $C7_ROOT/md5_before.txt ] || { t0 md5_before; $PY -B $C/C7_common.py md5 lung,colon all $C7_ROOT/md5_before.txt | tee -a $L/driver.log || fail md5; t1 md5_before; }
# parametri dei bracci
t0 params
if [ "$MODE" = run ]; then $PY -B $C/C7_common.py params $ARMS > $L/params.log 2>&1 || fail "params (vedi params.log)"
else $PY -B -c "
import sys; sys.path.insert(0, '$C'); import C7_common as C7
for t in C7.TISSUES: C7.dump({'note': 'prova a vuoto: stub di copia, parametri non usati'}, C7.params_path(t, 'Ycopy'))" || fail params; fi
t1 params
# simulazione: una cartella per (tessuto, braccio, area); scrittura in <dst>.tmp e poi mv (un'unita' interrotta si rifa' da capo)
t0 sim; cool
$PY -B $C/C7_common.py simlist lung,colon $ARMS $UNITS $SHIFT > $C7_ROOT/jobs/sim.tsv || fail simlist
simone() { IFS=$'\t' read -r t a i src dst par seed mode shift <<< "$1"
  [ -d "$dst" ] && { echo "skip $t $a $i"; return; }
  local lg=$C7_ROOT/logs/sim_${t}_${a}_${i}.log; rm -rf "$dst.tmp"; local s0=$(date +%s.%N)
  .venv/bin/python -B $shift apply $src $dst.tmp --params $par --seed $seed --mode $mode > $lg 2>&1 && mv "$dst.tmp" "$dst" || { echo "SIM FAIL $t $a $i"; return; }
  printf '%s\t%s\t%s\t%.1f\n' $t $a $i $(echo "$(date +%s.%N)-$s0" | bc) >> $C7_ROOT/logs/sim_times.tsv; echo "sim done $t $a $i"; }
export -f simone; export C7_ROOT
tr -d '\r' < $C7_ROOT/jobs/sim.tsv | grep -v '^$' | xargs -d '\n' -P $W -I{} bash -c 'simone "$@"' _ {} > $L/sim_run.log 2>&1
[ "$(grep -c FAIL $L/sim_run.log || true)" = "0" ] || fail "simulazione (vedi sim_run.log)"; t1 sim
# catene congelate: polmone (riferimento HLCA) e colon (riferimento CG_run/ref) in parallelo, W/2 ciascuna
t0 chains
for t in lung colon; do $PY -B $C/C7_common.py jobs $t $ARMS $UNITS $C7_ROOT/jobs/$t.tsv >> $L/jobs.log 2>&1 || fail "jobs $t"; done
nl=$(wc -l < $C7_ROOT/jobs/lung.tsv); nc=$(wc -l < $C7_ROOT/jobs/colon.tsv); WL=$((W / 2)); WC=$((W - WL))
[ $WL -gt $nl ] && WL=$nl; [ $WC -gt $nc ] && WC=$nc; [ $WL -lt 1 ] && WL=1; [ $WC -lt 1 ] && WC=1; cool
bash tools/sonda/C5_full_chain.sh $C7_ROOT/jobs/lung.tsv $C7_ROOT/lung $M/S3_sonda/ref $WL $L/chain_lung.log & PL=$!
bash tools/sonda/C5_full_chain.sh $C7_ROOT/jobs/colon.tsv $C7_ROOT/colon $M/CG_run/ref $WC $L/chain_colon.log & PC=$!
wait $PL; wait $PC
[ "$(cat $L/chain_lung.log $L/chain_colon.log | grep -c FAIL || true)" = "0" ] || fail "catene (vedi chain_*.log)"; t1 chains
# tabelle, esiti
t0 esiti
for t in lung colon; do python3 tools/sonda/S3_table.py $C7_ROOT/$t/measures $C7_RES/area_values_$t.csv >> $L/tables.log 2>&1 || fail "tabella $t"; done
$PY -B $C/C7_D.py $DRY --arms $ARMS > $L/C7_D.log 2>&1 || fail "C7_D (vedi C7_D.log)"
if [ "$MODE" = dry ]; then for t in lung colon; do $PY -B $C/C7_common.py ident $t Ycopy $UNITS $C7_RES/ident_$t.json | tee -a $L/driver.log || fail "ident $t"; done; fi
t1 esiti
# G-MD5, dopo
t0 md5_after; $PY -B $C/C7_common.py md5 lung,colon all $C7_ROOT/md5_after.txt > /dev/null || fail md5
$PY -B $C/C7_common.py gmd5 $C7_ROOT/md5_before.txt $C7_ROOT/md5_after.txt $C7_RES/G-MD5.json | tee -a $L/driver.log; t1 md5_after
echo "$(date '+%F %T') C7_run $MODE fine" | tee -a $L/driver.log
