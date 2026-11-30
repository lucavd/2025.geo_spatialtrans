#!/usr/bin/env bash
# tools/sonda/C5_full.sh - costruzione 5, parte 2: check completo (docs/costruzione/REGOLA_C5.md, «Parte 2: check completo», cancello G-FULL e G-MD5).
# F1 sottotipi e Ysub dal codice di C3 (C3_patch_sim.py, S4_test.py G-CODE, C3_sim_sub.py fit e <W> Ysub) in $C5F_ROOT; F2 catena di S3 invariata
# (S3_chain.sh, HLCA) e F4 catena U (S3_chain.sh, LuCA di S9) in parallelo, ognuna con la guardia termica di S9_U_chain.sh (C5_full_chain.sh);
# F3 A5 (S8_b2c.py, C3_A5.py unit, C5_A5.py via C5_full_a5.py) e F4 catena C (S9_celltypist.py via C5_full_ct.py, piu' una unita' di S9 rieseguita)
# in parallelo; cancelli per unita' (C5_full_post.py); con tutte le 10 unita': tabelle, D e A2 (C5_full_D.py d), A4 U e C (C5_full_D.py a4),
# md5 dopo, gates_full.json, e solo nella radice predefinita results/misura.json (C5_to_misura.py). Rilanciabile: ogni passo salta cio' che esiste.
# Al piu' $C5F_W processi di lavoro in tutto (predefinito e massimo 20). Variabili: C5F_ROOT (predefinita /mnt/micron/geo_spatialtrans/C5_full),
# C5F_RES (predefinita results/costruzione/C5/full), C5F_UNITS (all o indici 0-9 separati da virgola; prova: 0 = H2_tumour_1).
# Uso: bash tools/sonda/C5_full.sh   |   prova: C5F_ROOT=/mnt/micron/geo_spatialtrans/C5_full_dev C5F_RES=<radice>/results C5F_UNITS=0 bash tools/sonda/C5_full.sh
set -uo pipefail
cd ~/2025.geo_spatialtrans
M=/mnt/micron/geo_spatialtrans; DEFRES=$HOME/2025.geo_spatialtrans/results/costruzione/C5/full
export C5F_ROOT=${C5F_ROOT:-$M/C5_full} C5F_RES=${C5F_RES:-$DEFRES} C5F_UNITS=${C5F_UNITS:-all}
WMAX=${C5F_W:-20}; [ "$WMAX" -gt 20 ] && WMAX=20
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
R=$C5F_ROOT; RS=$C5F_RES; export L=$R/logs PY=.venv/bin/python PE=.venv-enact/bin/python PB=.venv-b2c/bin/python; mkdir -p $L $RS
t0() { T0=$(date +%s); echo "$(date '+%F %T') start $1" | tee -a $L/driver.log; }
t1() { local t=$(( $(date +%s) - T0 )); printf '%s\t%s\t%s\n' "$1" "$t" "$C5F_UNITS" >> $L/times.tsv; echo "$(date '+%F %T') end $1 ${t} s" | tee -a $L/driver.log; }
fail() { echo "FAIL $*" | tee -a $L/driver.log; exit 1; }
gate() { $PY -B tools/sonda/C5_full_post.py "$@" 2>&1 | tee -a $L/gates.log; }
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
cool() { while awk -v t="$(tctl)" 'BEGIN{exit !(t > 90)}'; do echo "$(date +%s) Tctl > 90, attesa" >> $L/driver.log; sleep 60; done; }
uname_() { local i=$1; if [ $i -lt 5 ]; then echo H2_tumour_$((i + 1)); else echo H2_stroma_$((i - 4)); fi; }
if [ "$C5F_UNITS" = all ]; then IDX=$(seq 0 9); else IDX=$(echo $C5F_UNITS | tr ',' ' '); fi
NU=$(echo $IDX | wc -w); UN=$(for i in $IDX; do uname_ $i; done)
echo "C5_full root=$R res=$RS units=$C5F_UNITS ($NU) W<=$WMAX $(git rev-parse --short HEAD)" | tee -a $L/driver.log
# G-MD5 prima
[ -f $RS/md5_before.txt ] || { t0 md5_before; bash tools/sonda/C5_full_md5.sh $RS/md5_before.txt; t1 md5_before; }
# F1
t0 F1; S4M=$(md5sum tools/sonda/S4_sim_arms.py)
$PY -B tools/sonda/C3_patch_sim.py > $L/patch.log 2>&1; grep -q "already patched" $L/patch.log || fail "C3_patch_sim.py non e' un no-op"
[ "$S4M" = "$(md5sum tools/sonda/S4_sim_arms.py)" ] || fail "S4_sim_arms.py cambiato"
$PY -B tools/sonda/S4_test.py > $L/G-CODE.log 2>&1; np=$(grep -c '^PASS' $L/G-CODE.log || true); nf=$(grep -c '^FAIL' $L/G-CODE.log || true)
echo "G-CODE PASS=$np FAIL=$nf" | tee -a $L/driver.log; [ "$np" = "16" ] && [ "$nf" = "0" ] || fail G-CODE
C3_ROOT=$R $PY -B tools/sonda/C3_sim_sub.py fit > $L/fit.log 2>&1 || fail FIT
W1=$WMAX; [ $W1 -gt $NU ] && W1=$NU
C3_ROOT=$R $PY -B tools/sonda/C3_sim_sub.py $W1 Ysub $C5F_UNITS > $L/sim.log 2>&1 || fail SIM
gate f1; t1 F1
# F2 (HLCA) e F4 catena U, in parallelo
t0 prep; $PY -B tools/sonda/C5_full_prep.py 2>&1 | tee -a $L/driver.log || fail PREP; t1 prep
t0 chains; cool; WH=$((WMAX / 2)); WU=$((WMAX - WH)); [ $WH -gt $NU ] && WH=$NU; [ $WU -gt $NU ] && WU=$NU
bash tools/sonda/C5_full_chain.sh $R/jobs/hlca.tsv $R $M/S3_sonda/ref $WH $L/chain_hlca.log & PH=$!
bash tools/sonda/C5_full_chain.sh $R/jobs/u.tsv $R/U $M/S9_sonda/U/ref $WU $L/chain_u.log & PU=$!
wait $PH; wait $PU; t1 chains
nfail=$(cat $L/chain_hlca.log $L/chain_u.log | grep -c FAIL || true); [ "$nfail" = "0" ] || fail "catena: $nfail FAIL"
gate f2u
# F3 (A5) e F4 catena C, in parallelo
t0 F3_F4C; cool
a5one() { local u=$1; local d=$C5F_ROOT/runs/Ysub/${u}_k0; local o=$C5F_ROOT/A5/Ysub/${u}_k0
  $PB -B tools/sonda/S8_b2c.py $d $o > $L/a5_b2c_$u.log 2>&1 || { echo "A5 B2C FAIL $u"; return; }
  C3_ROOT=$C5F_ROOT $PE -B tools/sonda/C3_A5.py unit Ysub ${u}_k0 > $L/a5_c3_$u.log 2>&1 || { echo "A5 C3 FAIL $u"; return; }
  $PE -B tools/sonda/C5_full_a5.py unit ${u}_k0 > $L/a5_c5_$u.log 2>&1 || { echo "A5 C5 FAIL $u"; return; }; echo "A5 done $u"; }
ctone() { $PE -B tools/sonda/C5_full_ct.py unit $1 > $L/ct_$1.log 2>&1 && echo "C done $1" || echo "C FAIL $1"; }
export -f a5one ctone
W4=4; [ $W4 -gt $NU ] && W4=$NU; W3=$((WMAX - W4)); [ $W3 -gt $NU ] && W3=$NU
( echo "$UN" | xargs -P $W3 -n 1 bash -c 'a5one "$@"' _ > $L/a5_run.log 2>&1 ) & P3=$!
( echo "$UN" | xargs -P $W4 -n 1 bash -c 'ctone "$@"' _ > $L/ct_run.log 2>&1
  [ -f $R/C_rerun/V/H2_tumour_1.json ] || $PE -B tools/sonda/C5_full_ct.py rerun V H2_tumour_1 > $L/ct_rerun.log 2>&1 || echo "C RERUN FAIL" >> $L/ct_run.log ) & P4=$!
wait $P3; wait $P4; t1 F3_F4C
nfail=$(cat $L/a5_run.log $L/ct_run.log | grep -c FAIL || true); [ "$nfail" = "0" ] || fail "A5/C: $nfail FAIL"
gate f3u; gate f4u
# con tutte le 10 unita': tabelle, D, A2, A4
if [ "$C5F_UNITS" = all ]; then
  t0 summary
  gate table
  $PY -B tools/sonda/C5_full_D.py d 2>&1 | tee -a $L/gates.log
  $PY -B tools/sonda/C5_full_D.py a4 U 2>&1 | tee -a $L/gates.log; $PY -B tools/sonda/C5_full_D.py a4 C 2>&1 | tee -a $L/gates.log
  t1 summary
else
  echo "prova su unita' parziali ($C5F_UNITS): nessuna tabella, D, A2, A4 calcolati" | tee -a $L/driver.log
fi
# G-MD5 dopo
t0 md5_after; bash tools/sonda/C5_full_md5.sh $RS/md5_after.txt; t1 md5_after
cmp -s $RS/md5_before.txt $RS/md5_after.txt && echo "G-MD5 PASS $(wc -l < $RS/md5_before.txt) file" | tee -a $L/driver.log || echo "G-MD5 FAIL" | tee -a $L/driver.log
gate gates
if [ "$C5F_UNITS" = all ] && [ "$RS" = "$DEFRES" ]; then python3 tools/sonda/C5_to_misura.py 2>&1 | tee -a $L/driver.log; fi
echo "$(date '+%F %T') C5_full fine" | tee -a $L/driver.log
