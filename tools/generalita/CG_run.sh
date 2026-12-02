#!/usr/bin/env bash
# tools/generalita/CG_run.sh - prova di generalita' sul colon (docs/generalita/REGOLA_CG.md, «Calcolo»): driver della corsa unica, rilanciabile
# (ogni passo salta cio' che esiste; un file per unita'), al piu' 20 processi a un thread (CG_W), guardia termica di tools/sonda/C5_full_chain.sh.
# Codice congelato invariato: solo i wrapper di tools/generalita (CG_*.py, sovrascritture in memoria).
#   check  CG_MODE=lung, CG_ROOT nuovo (predefinito $M/CG_frozen_check): preparazione di G-FROZEN (aree con exec, esportazione e banale su
#          H2_tumour_1, profilo intorno al nucleo, Ysub H2_tumour_1_k0 con le radici della conferma); la catena dell'unita' di prova gira dentro run
#   run    CG_MODE=colon, CG_ROOT=$M/CG_run: registri dei dati tenuti da parte, md5 prima, aree e G-AREAS, esportazione (P2, P1, P5), StarDist, P,
#          catene V, T, P; B (2 semi), profilo intorno al nucleo, sottotipi, Ysub, Ylung; catene B, Ysub, Ylung; in parallelo la catena dell'unita'
#          di G-FROZEN (1 processo, W - 1 alla corsa); tabelle, h, S3c_D (cancelli dello stimatore), metro ed esiti (CG_D), G-FROZEN, md5 dopo.
# Uso: bash tools/generalita/CG_run.sh check   |   bash tools/generalita/CG_run.sh run
set -uo pipefail
cd ~/2025.geo_spatialtrans
M=/mnt/micron/geo_spatialtrans; MODE=$1; PY=.venv/bin/python; G=tools/generalita; FC=$M/CG_frozen_check
W=${CG_W:-20}; [ "$W" -gt 20 ] && W=20
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
cool() { while awk -v t="$(tctl)" 'BEGIN{exit !(t > 90)}'; do echo "$(date +%s) Tctl > 90, attesa" >> $L/driver.log; sleep 60; done; }
t0() { T0=$(date +%s); echo "$(date '+%F %T') start $1" | tee -a $L/driver.log; }
t1() { local t=$(( $(date +%s) - T0 )); printf '%s\t%s\t%s\n' "$1" "$t" "$MODE" >> $L/times.tsv; echo "$(date '+%F %T') end $1 ${t} s" | tee -a $L/driver.log; }
fail() { echo "FAIL $*" | tee -a $L/driver.log; exit 1; }
jobs_tsv() { $PY -B -c "
import sys; sys.path.insert(0, '$G'); import CG_common as CG
for a in '$1'.split(','):
    for r in CG.jobs(a): print('\t'.join(r))" > $2 || fail "JOBS $1"; }
if [ "$MODE" = check ]; then
  export CG_MODE=lung CG_ROOT=${CG_ROOT:-$FC}; export CG_RES=$CG_ROOT/results; L=$CG_ROOT/logs; mkdir -p $L $CG_RES
  echo "CG_run check root=$CG_ROOT $(git rev-parse --short HEAD)" | tee -a $L/driver.log
  t0 check_prep
  $PY -B $G/CG_areas.py lungpos > $L/lungpos.log 2>&1 || fail LUNGPOS
  X=$CG_ROOT/xchk; mkdir -p $X; head -2 results/sonda/S3/areas_H2.csv > $X/areas_one.csv
  ( export S3_ROOT=$X S3_AREAS_H2=$X/areas_one.csv
    $PY -B $G/CG_export.py s3 crop H2 && TF_NUM_INTEROP_THREADS=2 TF_NUM_INTRAOP_THREADS=2 bash tools/py_stardist.sh tools/sonda/S3_stardist.py H2_tumour_1 \
      && $PY -B $G/CG_export.py s3 export H2 && $PY -B $G/CG_export.py s3 perm H2 ) > $L/xchk.log 2>&1 || fail XCHK
  BB=$CG_ROOT/bchk; mkdir -p $BB/runs; [ -e $BB/runs/V ] || ln -s $M/CF_run/runs/V $BB/runs/V
  ( export S3_ROOT=$BB; $PY -B $G/CG_export.py bparams && S3_BPAR=$BB/B $PY -B -c "
import sys; sys.path.insert(0, 'tools/sonda'); import S3_sim_B as SB
print(SB.sim(0, 0, src='$M/CF_run/runs/V/H2_tumour_1', dst='$BB/runs/B/H2_tumour_1_k0'))" ) > $L/bchk.log 2>&1 || fail BCHK
  $PY -B $G/CG_sim.py nucprof $CG_ROOT/C1check > $L/nucprof.log 2>&1 || fail NUCPROF
  $PY -B $G/CG_sim.py sim 1 0 > $L/sim.log 2>&1 || fail SIM
  printf 'Ysub\tH2c_tumour_1\t%s\ttumour\tsimr\tYsub\t0\n' $CG_ROOT/runs/Ysub/H2_tumour_1_k0 > $CG_ROOT/jobs_frozen.tsv
  t1 check_prep; echo "$(date '+%F %T') CG_run check fine (catena dell'unita' dentro run)" | tee -a $L/driver.log; exit 0
fi
[ "$MODE" = run ] || { echo "modo: check | run"; exit 2; }
export CG_MODE=colon CG_ROOT=$M/CG_run; export CG_RES=$HOME/2025.geo_spatialtrans/results/generalita; L=$CG_ROOT/logs; mkdir -p $L $CG_RES
$PY -B -c "import sys; sys.path.insert(0, '$G'); import CG_common as CG; CG.check_layout(); print('CG', CG.MODE, CG.ROOT, CG.RES)" | tee -a $L/driver.log || fail layout
echo "CG_run run root=$CG_ROOT res=$CG_RES W<=$W $(git rev-parse --short HEAD)" | tee -a $L/driver.log
# registri dei dati tenuti da parte, prima di ogni lettura di P1 e P5 (REGOLA_CG «Dati»)
n=$(awk -F'\t' '$2 ~ /conferma 5/ && $8 == 3' data/holdout/HOLDOUT_LOG.tsv | wc -l); [ "$n" = 1 ] || fail "HOLDOUT_LOG: manca la riga di conferma 5 con contatore 3"
for f in tools/generalita/CG_areas.py tools/generalita/CG_export.py tools/generalita/CG_run.sh; do grep -q "^$f	" data/holdout/ALLOWED_READERS.tsv || fail "ALLOWED_READERS: $f"; done
[ -f $FC/jobs_frozen.tsv ] || fail "G-FROZEN: prima 'CG_run.sh check'"
[ -f $CG_ROOT/md5_before.txt ] || { t0 md5_before; bash $G/CG_md5.sh $CG_ROOT/md5_before.txt | tee -a $L/driver.log; t1 md5_before; }
# catena dell'unita' di G-FROZEN (polmone, riferimento HLCA) in parallelo, 1 processo
( [ -f $FC/measures/Ysub/H2c_tumour_1.json ] || bash tools/sonda/C5_full_chain.sh $FC/jobs_frozen.tsv $FC $M/S3_sonda/ref 1 $FC/logs/chain_frozen.log ) &
PF=$!; WR=$((W - 1))
t0 areas; $PY -B $G/CG_areas.py select > $L/areas.log 2>&1 || fail "G-AREAS (vedi areas.log)"; t1 areas
t0 export
( export S3_ROOT=$CG_ROOT S3_AREAS_P2=$CG_RES/areas/areas_P2.csv S3_AREAS_P1=$CG_RES/areas/areas_P1.csv S3_AREAS_P5=$CG_RES/areas/areas_P5.csv
  [ -f $CG_ROOT/crop.done ] || { for s in P2 P1 P5; do $PY -B $G/CG_export.py s3 crop $s || exit 1; done; touch $CG_ROOT/crop.done; } || exit 1
  [ -f $CG_ROOT/stardist.done ] || { TF_NUM_INTEROP_THREADS=4 TF_NUM_INTRAOP_THREADS=4 bash tools/py_stardist.sh tools/sonda/S3_stardist.py all && touch $CG_ROOT/stardist.done; } || exit 1
  [ -f $CG_ROOT/export.done ] || { for s in P2 P1 P5; do $PY -B $G/CG_export.py s3 export $s || exit 1; done; touch $CG_ROOT/export.done; } || exit 1
  [ -f $CG_ROOT/perm.done ] || { $PY -B $G/CG_export.py s3 perm P2 && touch $CG_ROOT/perm.done; } || exit 1
  $PY -B $G/CG_export.py alias || exit 1 ) > $L/export.log 2>&1 || fail "EXPORT (vedi export.log)"
t1 export
t0 chains_VTP; jobs_tsv V,T,P $CG_ROOT/jobs_VTP.tsv; cool
bash tools/sonda/C5_full_chain.sh $CG_ROOT/jobs_VTP.tsv $CG_ROOT $CG_ROOT/ref $WR $L/chain_VTP.log
[ "$(grep -c FAIL $L/chain_VTP.log || true)" = "0" ] || fail "catena VTP"; t1 chains_VTP
t0 sim
( export S3_ROOT=$CG_ROOT; [ -f $CG_ROOT/B/params_stroma.npz ] || $PY -B $G/CG_export.py bparams || exit 1; $PY -B $G/CG_export.py simB $WR || exit 1 ) > $L/simB.log 2>&1 || fail "B (vedi simB.log)"
$PY -B tools/conferma/CF_sim.py codecheck > $L/codecheck.log 2>&1 || fail "C3_patch_sim non applicata"
$PY -B tools/sonda/S4_test.py > $L/G-CODE.log 2>&1; np_=$(grep -c '^PASS' $L/G-CODE.log || true); nf=$(grep -c '^FAIL' $L/G-CODE.log || true)
echo "G-CODE PASS=$np_ FAIL=$nf" | tee -a $L/driver.log; [ "$np_" = "16" ] && [ "$nf" = "0" ] || fail G-CODE
[ -f $CG_ROOT/C1/params/nuc_profile_stroma.json ] || $PY -B $G/CG_sim.py nucprof > $L/nucprof.log 2>&1 || fail NUCPROF
$PY -B $G/CG_sim.py fit > $L/fit.log 2>&1 || fail FIT
$PY -B $G/CG_sim.py sim $WR > $L/sim.log 2>&1 || fail SIM; $PY -B $G/CG_sim.py ylung $WR > $L/ylung.log 2>&1 || fail YLUNG; t1 sim
t0 chains_BY; jobs_tsv B,Ysub,Ylung $CG_ROOT/jobs_BY.tsv; cool
wait $PF; WB=$W
bash tools/sonda/C5_full_chain.sh $CG_ROOT/jobs_BY.tsv $CG_ROOT $CG_ROOT/ref $WB $L/chain_BY.log
[ "$(grep -c FAIL $L/chain_BY.log || true)" = "0" ] || fail "catena B, Ysub, Ylung"; t1 chains_BY
t0 frozen; ( export CG_MODE=lung CG_ROOT=$FC CG_RES=$FC/results; $PY -B $G/CG_frozen.py ) > $L/frozen.log 2>&1; tail -3 $L/frozen.log | tee -a $L/driver.log
cp $FC/results/G-FROZEN.json $CG_RES/G-FROZEN.json 2>/dev/null; t1 frozen
t0 tables
python3 tools/sonda/S3_table.py $CG_ROOT/measures $CG_RES/area_values_L.csv > $L/tables.log 2>&1 || fail TABLES
$PY -B tools/sonda/S3b_h.py $CG_RES/area_values_L.csv $CG_RES/h_L.csv >> $L/tables.log 2>&1 || fail H
python3 -c "import pandas as pd; U=pd.read_csv('$CG_RES/area_values_L.csv'); U[U.arm.isin(['V','T','P','B'])].to_csv('$CG_RES/area_values_L_VTPB.csv', index=False)" || fail VTPB
$PY -B tools/sonda/S3c_D.py --table $CG_RES/area_values_L_VTPB.csv --h $CG_RES/h_L.csv --out $CG_RES/S3c_D.json --per $CG_RES/S3c_per_measure.csv --provv $CG_RES/S3c_provvisoria.json > $L/S3c_D.log 2>&1 || fail S3c_D
t1 tables
t0 metro; $PY -B $G/CG_D.py > $L/CG_D.log 2>&1 || fail CG_D; t1 metro
t0 md5_after; bash $G/CG_md5.sh $CG_ROOT/md5_after.txt > /dev/null
python3 -c "
import json; B=open('$CG_ROOT/md5_before.txt').read().splitlines(); A=open('$CG_ROOT/md5_after.txt').read().splitlines()
g={'n_files':len(B),'identical':B==A and len(B)>0,'diff':sorted(set(B)^set(A))[:20]}; g['pass']=g['identical']
json.dump(g, open('$CG_RES/G-MD5.json','w'), indent=1); print('G-MD5', g['pass'], g['n_files'])" | tee -a $L/driver.log; t1 md5_after
echo "$(date '+%F %T') CG_run run fine" | tee -a $L/driver.log
