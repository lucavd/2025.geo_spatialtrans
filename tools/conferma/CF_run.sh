#!/usr/bin/env bash
# tools/conferma/CF_run.sh - conferma (docs/conferma/REGOLA_CF.md, «Calcolo»): driver della corsa unica, rilanciabile (ogni passo salta cio'
# che esiste; un file per unita'), al piu' 20 processi a un thread (CF_W), guardia termica come tools/sonda/C5_full.sh (Tctl > 90 C: attesa;
# catene con tools/sonda/C5_full_chain.sh: due letture > 90 C -> W - 4). Codice congelato invariato: solo wrapper di tools/conferma (CF_*.py).
# Variabili: CF_MODE = hold (predefinito) | dev; CF_ROOT (predefinito /mnt/micron/geo_spatialtrans/CF_run); CF_RES (predefinito
# results/conferma, relativo al repo, o assoluto); CF_W (predefinito e massimo 20); CF_UNITS (all o indici 0-9; in hold servono tutte).
# hold: aree V' (H2, x > m + 50 um), T' (H1), X1'; bracci V', T', P', B' (2 semi), Ysub'; catene HLCA, U, C; A5 su Ysub', B', X1'; metro;
#       esiti. Ogni scrittura sotto CF_ROOT o CF_RES (CF_common.out); niente in results/sonda, results/costruzione, results/misura.json,
#       S3_sonda, S5_sonda, S8/S9_sonda, C5_full.
# dev:  prova G-FROZEN (REGOLA_CF:82) con le aree e le radici di sviluppo: Ysub (sottotipi e simulazione), catene HLCA, U e C, A5 sulle unita'
#       CF_UNITS, piu' i passi di hold rifatti su H2_tumour_1 (esportazione di V, P, parametri e simulazione di B, profilo intorno al nucleo);
#       confronto con C5_full e S3_sonda (tools/conferma/CF_frozen_check.py). CF_ROOT deve essere una cartella di prova nuova.
# Uso: bash tools/conferma/CF_run.sh   |   prova: CF_MODE=dev CF_ROOT=/mnt/micron/geo_spatialtrans/CF_frozen_dev CF_RES=<CF_ROOT>/results CF_UNITS=0 CF_W=6 bash tools/conferma/CF_run.sh
set -uo pipefail
cd ~/2025.geo_spatialtrans
M=/mnt/micron/geo_spatialtrans
export CF_MODE=${CF_MODE:-hold} CF_ROOT=${CF_ROOT:-$M/CF_run} CF_UNITS=${CF_UNITS:-all}
CF_RES=${CF_RES:-results/conferma}; case $CF_RES in /*) ;; *) CF_RES=$HOME/2025.geo_spatialtrans/$CF_RES ;; esac; export CF_RES
W=${CF_W:-20}; [ "$W" -gt 20 ] && W=20
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
PY=.venv/bin/python; PE=.venv-enact/bin/python; PB=.venv-b2c/bin/python; T=tools/conferma; REFL=$M/S3_sonda/ref; REFU=$M/S9_sonda/U/ref
L=$CF_ROOT/logs; mkdir -p $L $CF_RES
t0() { T0=$(date +%s); echo "$(date '+%F %T') start $1" | tee -a $L/driver.log; }
t1() { local t=$(( $(date +%s) - T0 )); printf '%s\t%s\t%s\t%s\n' "$1" "$t" "$CF_MODE" "$CF_UNITS" >> $L/times.tsv; echo "$(date '+%F %T') end $1 ${t} s" | tee -a $L/driver.log; }
fail() { echo "FAIL $*" | tee -a $L/driver.log; exit 1; }
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
cool() { while awk -v t="$(tctl)" 'BEGIN{exit !(t > 90)}'; do echo "$(date +%s) Tctl > 90, attesa" >> $L/driver.log; sleep 60; done; }
gcode() { $PY -B $T/CF_sim.py codecheck > $L/codecheck.log 2>&1 || fail "C3_patch_sim non applicata"
  $PY -B tools/sonda/S4_test.py > $L/G-CODE.log 2>&1; local np nf; np=$(grep -c '^PASS' $L/G-CODE.log || true); nf=$(grep -c '^FAIL' $L/G-CODE.log || true)
  echo "G-CODE PASS=$np FAIL=$nf" | tee -a $L/driver.log; [ "$np" = "16" ] && [ "$nf" = "0" ] || fail G-CODE; }
chains() {  # <nome lista>: catene HLCA e U in parallelo, ognuna con la guardia termica di C5_full_chain.sh
  local n=$1 nh nu WH WU; nh=$(wc -l < $CF_ROOT/jobs/hlca_$n.tsv); nu=$(wc -l < $CF_ROOT/jobs/u_$n.tsv); WH=$((W / 2)); WU=$((W - WH))
  [ $WH -gt $nh ] && WH=$nh; [ $WU -gt $nu ] && WU=$nu; [ $WH -lt 1 ] && WH=1; [ $WU -lt 1 ] && WU=1; cool
  bash tools/sonda/C5_full_chain.sh $CF_ROOT/jobs/hlca_$n.tsv $CF_ROOT $REFL $WH $L/chain_hlca_$n.log & local PH=$!
  bash tools/sonda/C5_full_chain.sh $CF_ROOT/jobs/u_$n.tsv $CF_ROOT/U $REFU $WU $L/chain_u_$n.log & local PU=$!
  wait $PH; wait $PU; local nfail; nfail=$(cat $L/chain_hlca_$n.log $L/chain_u_$n.log | grep -c FAIL || true); [ "$nfail" = "0" ] || fail "catena $n: $nfail FAIL"; }
md5all() {  # <file>: md5 dei dati reali e dei risultati di sviluppo letti (C5_full_md5.sh) + dati letti solo dalla conferma
  bash tools/sonda/C5_full_md5.sh $1 > /dev/null
  { ls $M/data_lung/H1/visium/binned/binned_outputs/square_0{02,08}um/{raw,filtered}_feature_bc_matrix.h5 $M/data_lung/H2/visium/binned/binned_outputs/square_0{02,08}um/{raw,filtered}_feature_bc_matrix.h5 \
       $M/data_lung/X1/visium/binned/binned_outputs/square_0{02,08}um/{raw,filtered}_feature_bc_matrix.h5 $M/data_lung/{H1,H2,X1}/visium/*_tissue_image.btf \
       $M/data_lung/X1/xenium/Xenium_V1_Human_Lung_Cancer_FFPE_{transcripts,cells,nucleus_boundaries}.parquet $M/S5_sonda/explore/orient_X1.json \
       results/sonda/S3b/overlap.json results/sonda/S3b/local_ecc.json results/sonda/S3b/h.csv results/sonda/S9/C/label_map_level2.csv 2>/dev/null; } | sort -u | xargs -P 4 -n 4 md5sum | sort -k2 >> $1
  wc -l < $1; }
$PY -B -c "import sys; sys.path.insert(0, '$T'); import CF_common as CF; CF.check_layout(); print('CF', CF.MODE, CF.ROOT, CF.RES, CF.IDX)" | tee -a $L/driver.log || fail layout
echo "CF_run mode=$CF_MODE root=$CF_ROOT res=$CF_RES units=$CF_UNITS W<=$W $(git rev-parse --short HEAD)" | tee -a $L/driver.log
[ -f $CF_ROOT/md5_before.txt ] || { t0 md5_before; md5all $CF_ROOT/md5_before.txt; t1 md5_before; }
FIRST=$($PY -B -c "import sys; sys.path.insert(0, '$T'); import CF_common as CF; print(CF.IDX[0])")

if [ "$CF_MODE" = dev ]; then
  # ---------- prova G-FROZEN ----------
  t0 F1; gcode
  $PY -B $T/CF_sim.py fit > $L/fit.log 2>&1 || fail FIT
  $PY -B $T/CF_sim.py sim $W > $L/sim.log 2>&1 || fail SIM; t1 F1
  t0 hold_steps_in_dev
  $PY -B $T/CF_sim.py nucprof > $L/nucprof.log 2>&1 || fail NUCPROF
  X=$CF_ROOT/xchk; mkdir -p $X; head -2 results/sonda/S3/areas_H2.csv > $X/areas_one.csv
  ( export S3_ROOT=$X S3_REF=$REFL S3_AREAS_H2=$X/areas_one.csv
    $PY -B $T/CF_export.py s3 crop H2 && TF_NUM_INTEROP_THREADS=2 TF_NUM_INTRAOP_THREADS=2 bash tools/py_stardist.sh tools/sonda/S3_stardist.py H2_tumour_1 \
      && $PY -B $T/CF_export.py s3 export H2 && $PY -B $T/CF_export.py s3 perm H2 ) > $L/xchk.log 2>&1 || fail XCHK
  BB=$CF_ROOT/bchk; mkdir -p $BB/runs; [ -e $BB/runs/V ] || ln -s $M/S3_sonda/runs/V $BB/runs/V
  ( export S3_ROOT=$BB; $PY -B $T/CF_export.py bparams && S3_BPAR=$BB/B $PY -B tools/sonda/S3_sim_B.py 1 0 0 ) > $L/bchk.log 2>&1 || fail BCHK
  t1 hold_steps_in_dev
  t0 chains; $PY -B $T/CF_jobs.py hlca Ysub Ysub > $L/jobs.log 2>&1 && $PY -B $T/CF_jobs.py u Ysub Ysub >> $L/jobs.log 2>&1 || fail JOBS
  chains Ysub; t1 chains
  t0 C; python3 tools/sonda/S3_table.py $CF_ROOT/measures $CF_RES/area_values_L.csv > $L/table_L.log 2>&1 || fail TABLE
  for i in $(echo $CF_UNITS | tr ',' ' '); do lab=$($PY -B -c "import sys; sys.path.insert(0, '$T'); import CF_common as CF; print(CF.label('Ysub', $i))")
    $PE -B $T/CF_ct.py unit Ysub $lab > $L/ct_$lab.log 2>&1 || fail "C $lab"; done
  $PE -B $T/CF_ct.py rerun > $L/ct_rerun.log 2>&1 || fail "C rerun"; t1 C
  t0 A5
  for i in $(echo $CF_UNITS | tr ',' ' '); do u=$($PY -B -c "import sys; sys.path.insert(0, '$T'); import CF_common as CF; print(CF.dirname('Ysub', $i))")
    $PB -B tools/sonda/S8_b2c.py $CF_ROOT/runs/Ysub/$u $CF_ROOT/A5/Ysub/$u > $L/a5_b2c_$u.log 2>&1 || fail "A5 b2c $u"
    C3_ROOT=$CF_ROOT $PE -B tools/sonda/C3_A5.py unit Ysub $u > $L/a5_c3_$u.log 2>&1 || fail "A5 C3 $u"
    $PE -B $T/CF_a5.py te Ysub $u > $L/a5_te_$u.log 2>&1 || fail "A5 Te $u"; done; t1 A5
  t0 check; $PY -B $T/CF_half.py > $L/half.log 2>&1 || echo "G-HALF script FAIL" | tee -a $L/driver.log
  $PY -B $T/CF_frozen_check.py 2>&1 | tee $L/frozen.log; t1 check
  t0 md5_after; md5all $CF_ROOT/md5_after.txt; $PY -B $T/CF_gates.py md5 $CF_ROOT/md5_before.txt $CF_ROOT/md5_after.txt | tee -a $L/driver.log; t1 md5_after
  echo "$(date '+%F %T') CF_run dev fine" | tee -a $L/driver.log; exit 0
fi

# ---------- hold: corsa unica ----------
[ "$CF_UNITS" = all ] || fail "hold: servono tutte le 10 unita'"
export S3_REF=$REFL
t0 areas; [ -f $CF_RES/gates_areas.json ] || $PY -B $T/CF_areas.py select > $L/areas.log 2>&1 || fail AREAS
python3 -c "import json,sys; g=json.load(open('$CF_RES/gates_areas.json')); print('G-AREAS', g['G-AREAS']['pass'], 'CP-2', g['CP-2']['pass']); sys.exit(0 if g['G-AREAS']['pass'] else 3)" | tee -a $L/driver.log || fail "G-AREAS: stop"; t1 areas
t0 export
( export S3_ROOT=$CF_ROOT S3_AREAS_H2=$CF_RES/areas_H2c.csv S3_AREAS_H1=$CF_RES/areas_H1c_hom.csv S3_NOGUARD=H1
  [ -f $CF_ROOT/crop.done ] || { $PY -B $T/CF_export.py s3 crop H2 && $PY -B $T/CF_export.py s3 crop H1 && touch $CF_ROOT/crop.done; } || exit 1
  [ -f $CF_ROOT/stardist.done ] || { TF_NUM_INTEROP_THREADS=4 TF_NUM_INTRAOP_THREADS=4 bash tools/py_stardist.sh tools/sonda/S3_stardist.py all && touch $CF_ROOT/stardist.done; } || exit 1
  [ -f $CF_ROOT/export.done ] || { $PY -B $T/CF_export.py s3 export H2 && $PY -B $T/CF_export.py s3 export H1 && touch $CF_ROOT/export.done; } || exit 1
  [ -f $CF_ROOT/perm.done ] || { $PY -B $T/CF_export.py s3 perm H2 && touch $CF_ROOT/perm.done; } || exit 1 ) > $L/export_H.log 2>&1 || fail "EXPORT H2/H1"
( [ -f $CF_ROOT/x1prep.done ] || { $PY -B $T/CF_export.py x1 prep && touch $CF_ROOT/x1prep.done; } || exit 1
  $PY -B $T/CF_export.py x1 reg $W && $PY -B $T/CF_export.py x1 export $W && $PY -B $T/CF_gates.py xr || exit 1
  python3 -c "import json,sys; sys.exit(0 if json.load(open('$CF_RES/gate_xr.json'))['pass'] else 3)" || { echo "G-XR FAIL"; exit 3; }
  [ -f $CF_ROOT/S5/xvcrop.done ] || { $PY -B $T/CF_export.py xv crop && touch $CF_ROOT/S5/xvcrop.done; } || exit 1
  [ -f $CF_ROOT/S5/xvstardist.done ] || { S3_ROOT=$CF_ROOT/S5 TF_NUM_INTEROP_THREADS=4 TF_NUM_INTRAOP_THREADS=4 bash tools/py_stardist.sh tools/sonda/S3_stardist.py all && touch $CF_ROOT/S5/xvstardist.done; } || exit 1
  [ -f $CF_ROOT/S5/xvexport.done ] || { $PY -B $T/CF_export.py xv export && touch $CF_ROOT/S5/xvexport.done; } || exit 1 ) > $L/export_X1.log 2>&1 || fail "X1' (vedi export_X1.log)"
t1 export
t0 chains_VTP; { $PY -B $T/CF_jobs.py hlca VTP V,T,P && $PY -B $T/CF_jobs.py u VTP V,T,P; } > $L/jobs_VTP.log 2>&1 || fail JOBS; chains VTP; t1 chains_VTP
t0 sim
( export S3_ROOT=$CF_ROOT; [ -f $CF_ROOT/B/params_stroma.npz ] || $PY -B $T/CF_export.py bparams || exit 1
  S3_BPAR=$CF_ROOT/B $PY -B tools/sonda/S3_sim_B.py $W all 0,1 || exit 1 ) > $L/simB.log 2>&1 || fail "B'"
gcode
[ -f $CF_ROOT/C1/params/nuc_profile_stroma.json ] || $PY -B $T/CF_sim.py nucprof > $L/nucprof.log 2>&1 || fail NUCPROF
$PY -B $T/CF_sim.py fit > $L/fit.log 2>&1 || fail FIT; $PY -B $T/CF_sim.py sim $W > $L/sim.log 2>&1 || fail SIM; t1 sim
t0 chains_BY; { $PY -B $T/CF_jobs.py hlca BY B,Ysub && $PY -B $T/CF_jobs.py u BY B,Ysub; } > $L/jobs_BY.log 2>&1 || fail JOBS; chains BY; t1 chains_BY
t0 tables
python3 tools/sonda/S3_table.py $CF_ROOT/measures $CF_RES/area_values_L.csv > $L/tables.log 2>&1 && python3 tools/sonda/S3_table.py $CF_ROOT/U/measures $CF_RES/area_values_U.csv >> $L/tables.log 2>&1 || fail TABLES
python3 -c "import pandas as pd; U=pd.read_csv('$CF_RES/area_values_L.csv'); U[U.arm.isin(['V','T','P','B'])].to_csv('$CF_RES/area_values_L_VTPB.csv', index=False)" || fail VTPB
$PY -B tools/sonda/S3b_h.py $CF_RES/area_values_L.csv $CF_RES/h_L.csv >> $L/tables.log 2>&1 && $PY -B tools/sonda/S3b_h.py $CF_RES/area_values_U.csv $CF_RES/h_U.csv >> $L/tables.log 2>&1 || fail H
cat $CF_ROOT/jobs/hlca_VTP.tsv $CF_ROOT/jobs/hlca_BY.tsv | cut -f1,2 | tr '\t' ' ' | xargs -P 4 -n 2 sh -c '.venv-enact/bin/python -B tools/conferma/CF_ct.py unit $0 $1 > '$L'/ct_$0_$1.log 2>&1 || echo "C FAIL $0 $1"' > $L/ct_run.log 2>&1
[ "$(grep -c FAIL $L/ct_run.log || true)" = "0" ] || fail "catena C"
$PE -B $T/CF_ct.py rerun > $L/ct_rerun.log 2>&1 || fail "C rerun"
$PE -B $T/CF_ct.py table $CF_RES/area_values_C.csv >> $L/tables.log 2>&1 && $PY -B tools/sonda/S3b_h.py $CF_RES/area_values_C.csv $CF_RES/h_C.csv >> $L/tables.log 2>&1 || fail "tabella C"
t1 tables
t0 metro
$PY -B tools/sonda/S3c_D.py --table $CF_RES/area_values_L_VTPB.csv --h $CF_RES/h_L.csv --out $CF_RES/S3c_D.json --per $CF_RES/S3c_per_measure.csv --provv $CF_RES/S3c_misura_provvisoria.json > $L/S3c_D.log 2>&1 || fail S3c_D
$PY -B $T/CF_D.py > $L/CF_D.log 2>&1 || fail CF_D; t1 metro
t0 A5; cool
LIST=$($PY -B -c "
import sys; sys.path.insert(0, '$T'); import CF_common as CF
for i in range(10): print('Ysub', CF.dirname('Ysub', i), CF.run_dir('Ysub', i))
for i in range(10):
    for s in (0, 1): print('B', CF.dirname('B', i, s), CF.run_dir('B', i, s))
for i in range(10): print('X1', CF.dirname('X1', i), CF.x1_dirs(i)[0])")
a5one() { local arm=$1 u=$2 d=$3
  if [ $arm = Ysub ]; then $PB -B tools/sonda/S8_b2c.py $d $CF_ROOT/A5/Ysub/$u && C3_ROOT=$CF_ROOT $PE -B tools/sonda/C3_A5.py unit Ysub $u && $PE -B $T/CF_a5.py te Ysub $u
  else $PB -B tools/sonda/S8_b2c.py $d $CF_ROOT/S8/$arm/$u && $PE -B $T/CF_a5.py s8 $arm $u && { [ $arm = X1 ] || $PE -B $T/CF_a5.py te B $u; }; fi; }
export -f a5one; export PB PE T
echo "$LIST" | xargs -P $W -L 1 bash -c 'a5one "$@" > '$L'/a5_$1_$2.log 2>&1 && echo "A5 done $1 $2" || echo "A5 FAIL $1 $2"' _ > $L/a5_run.log 2>&1
[ "$(grep -c FAIL $L/a5_run.log || true)" = "0" ] || fail "A5"
$PY -B $T/CF_a5.py summary > $L/a5_summary.log 2>&1 || fail "A5 summary"; t1 A5
t0 gates; $PY -B $T/CF_half.py > $L/half.log 2>&1 || fail G-HALF
md5all $CF_ROOT/md5_after.txt; $PY -B $T/CF_gates.py md5 $CF_ROOT/md5_before.txt $CF_ROOT/md5_after.txt | tee -a $L/driver.log
$PY -B $T/CF_summary.py 2>&1 | tee -a $L/driver.log; t1 gates
echo "$(date '+%F %T') CF_run hold fine" | tee -a $L/driver.log
