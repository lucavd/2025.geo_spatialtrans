#!/usr/bin/env bash
# tools/generalita/CK_run.sh - prova sigillata di generalita' su rene umano e fegato di ratto (docs/costruzione/REGOLA_C11.md, «Calcolo e
# sessioni»): driver rilanciabile (ogni passo salta cio' che esiste; un file per unita'), al piu' 20 processi a un thread (CK_W), guardia termica
# di tools/sonda/C5_full_chain.sh. Codice congelato invariato: solo i wrapper di tools/generalita (CK_*.py, sovrascritture in memoria ed exec con
# sostituzioni contate).
#   check           G-FROZEN (CK_TISSUE=lung, CK_ROOT=$M/CK_run/frozen_check, al piu' 6 processi): Ysub H2_tumour_1_k0 della conferma e Yreg
#                   H2_tumour_1_k0 di C8 rigenerati con le radici del polmone, catene (riferimento HLCA, 2 processi), controlli positivi
#                   (esportazione, banale, profilo intorno al nucleo, h, metro, stimatore dello sfasamento), CK_frozen.py ->
#                   results/generalita/CK/G-FROZEN.json
#   tile <tessuto>  G-TILE: catena intera (ritaglio, StarDist, esportazione, bin2cell + RCTD con <CK_ROOT>/ref, misure) sulla tessera di prova
#                   di StarDist di F3.2 (250 um) in <CK_ROOT>/tile; si registrano solo i codici d'uscita e la presenza dei file
#                   (results/generalita/CK/G-TILE_<tessuto>.json). Nessun valore letto, stampato o copiato.
#   run <tessuto>   corsa principale (C13): rifiuta di partire senza G-REF, G-AREAS, G-FROZEN e G-TILE del tessuto superati, la riga
#                   «costruzione 13» in data/holdout/HOLDOUT_LOG.tsv e gli script in ALLOWED_READERS.tsv. md5 prima; ritagli, StarDist,
#                   esportazione di V, T, S, P; sfasamento e G-STAB (stop se fallisce); catene V, T, P; B (2 semi), profilo intorno al nucleo,
#                   sottotipi, Ysub, Yreg, G-REC (stop se fallisce); catene B, Ysub, Yreg; tabelle, h, metro ed esiti (CK_D.py metro); md5 dopo.
#                   I due tessuti in una sola corsa: due processi del driver con CK_W=10 ciascuno (al piu' 20 in tutto).
# Uso: bash tools/generalita/CK_run.sh check | tile <kidney|liver> | run <kidney|liver>
set -uo pipefail
cd ~/2025.geo_spatialtrans
M=/mnt/micron/geo_spatialtrans; MODE=${1:-}; PY=.venv/bin/python; G=tools/generalita; TOPR=results/generalita/CK
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
cool() { while awk -v t="$(tctl)" 'BEGIN{exit !(t > 90)}'; do echo "$(date +%s) Tctl > 90, attesa" >> $L/driver.log; sleep 60; done; }
t0() { T0=$(date +%s); echo "$(date '+%F %T') start $1" | tee -a $L/driver.log; }
t1() { local t=$(( $(date +%s) - T0 )); printf '%s\t%s\t%s\n' "$1" "$t" "$MODE" >> $L/times.tsv; echo "$(date '+%F %T') end $1 ${t} s" | tee -a $L/driver.log; }
fail() { echo "FAIL $*" | tee -a $L/driver.log; exit 1; }
ck() { $PY -B -c "import sys; sys.path.insert(0, '$G'); import CK_common as CK; $1"; }
jobs_tsv() { ck "
for a in '$1'.split(','):
    for r in CK.jobs(a, None if '${3:-all}' == 'all' else [int(v) for v in '${3:-all}'.split(',')]): print('\t'.join(r))" > $2 || fail "JOBS $1"; }

if [ "$MODE" = check ]; then
  W=${CK_W:-6}; [ "$W" -gt 6 ] && W=6
  export CK_TISSUE=lung CK_ROOT=$M/CK_run/frozen_check; unset CK_RES; FC=$CK_ROOT; L=$FC/logs; mkdir -p $L
  echo "CK_run check root=$FC W<=$W $(git rev-parse --short HEAD)" | tee -a $L/driver.log
  ck "CK.check_layout()" || fail layout
  t0 sim
  [ -f $FC/runs/Ysub/H2_tumour_1_k0/C3_check.json ] || $PY -B $G/CK_sim.py sim 1 0 > $L/sim.log 2>&1 || fail SIM
  [ -d $FC/runs/Yreg/H2_tumour_1_k0 ] || $PY -B $G/CK_sim.py yreg 0 > $L/yreg.log 2>&1 || fail YREG
  t1 sim
  jobs_tsv Ysub,Yreg $FC/jobs_frozen.tsv 0
  ( cool; bash tools/sonda/C5_full_chain.sh $FC/jobs_frozen.tsv $FC $M/S3_sonda/ref 2 $L/chain_frozen.log ) & PF=$!
  t0 positive
  X=$FC/xchk; mkdir -p $X; head -2 results/sonda/S3/areas_H2.csv > $X/areas_one.csv
  ( export S3_ROOT=$X S3_AREAS_H2=$X/areas_one.csv
    # segmentazione di S3_sonda copiata: StarDist gira su CPU su questo server (driver NVIDIA non allineato), l'originale e' della GPU
    $PY -B $G/CK_export.py s3 crop H2 && { [ -f $X/seg/H2_tumour_1/stardist.npz ] || cp $M/S3_sonda/seg/H2_tumour_1/stardist.npz $X/seg/H2_tumour_1/stardist.npz; } \
      && $PY -B $G/CK_export.py s3 export H2 && $PY -B $G/CK_export.py s3 perm H2 ) > $L/xchk.log 2>&1 || fail XCHK
  BB=$FC/bchk; mkdir -p $BB/runs; [ -e $BB/runs/V ] || ln -s $M/CF_run/runs/V $BB/runs/V
  ( export S3_ROOT=$BB; [ -f $BB/B/params_tumour.npz ] || $PY -B $G/CK_export.py bparams || exit 1
    CK_SIMB_BPAR=$BB/B CK_SIMB_V=$M/CF_run/runs/V CK_SIMB_OUT=$BB/runs/B $PY -B $G/CK_export.py simB 1 0:0 ) > $L/bchk.log 2>&1 || fail BCHK
  [ -f $FC/C1check/params/nuc_profile_tumour.json ] || $PY -B $G/CK_sim.py nucprof $FC/C1check > $L/nucprof.log 2>&1 || fail NUCPROF
  [ -f $FC/hchk/h_L.csv ] || $PY -B $G/CK_D.py h results/conferma/area_values_L.csv $FC/hchk/h_L.csv > $L/hchk.log 2>&1 || fail HCHK
  $PY -B $G/CK_D.py dpos > $L/dpos.log 2>&1 || fail DPOS
  $PY -B $G/CK_sim.py shiftpos > $L/shiftpos.log 2>&1 || fail SHIFTPOS
  t1 positive
  t0 chains; wait $PF; [ "$(grep -c FAIL $L/chain_frozen.log || true)" = "0" ] || fail "catena di G-FROZEN (vedi chain_frozen.log)"; t1 chains
  t0 frozen; $PY -B $G/CK_frozen.py > $L/frozen.log 2>&1; head -1 $L/frozen.log | tee -a $L/driver.log; grep '^FAIL' $L/frozen.log | cut -c1-200; t1 frozen
  exit 0
fi

if [ "$MODE" = tile ]; then
  T=${2:-}; case "$T" in kidney|liver) ;; *) echo "tessuto: kidney | liver"; exit 2;; esac
  export CK_TISSUE=$T CK_ROOT=$M/CK_run/$T; unset CK_RES; TR=$CK_ROOT/tile; L=$TR/logs; mkdir -p $L
  ck "CK.check_layout()" || fail layout
  KV=$(ck "print(CK.keys()['V'])"); REF=$CK_ROOT/ref; U=${KV}_tumour_1; D=$TR/runs/V/$U
  echo "CK_run tile $T root=$TR ref=$REF $(git rev-parse --short HEAD)" | tee -a $L/driver.log
  [ -f $REF/ref_L.json ] || fail "riferimento mancante: $REF/ref_L.json"
  # la catena salta cio' che esiste: con un riferimento diverso da quello di una prova precedente la cartella della tessera va tolta a mano
  ( cd $REF && md5sum ref_L_counts.mtx ref_L_cells.csv ref_L_genes.tsv markers_L.csv ) > $L/ref_md5.now
  if [ -f $TR/ref_md5.txt ]; then cmp -s $TR/ref_md5.txt $L/ref_md5.now || fail "riferimento cambiato dalla prova precedente: togliere $TR e rilanciare"; else cp $L/ref_md5.now $TR/ref_md5.txt; fi
  declare -A RC
  t0 tile
  $PY -B $G/CK_export.py tile > $L/tile.log 2>&1; RC[tile]=$?
  export S3_ROOT=$TR "S3_AREAS_$KV=$TR/areas_tile_$KV.csv"
  [ ${RC[tile]} = 0 ] && { $PY -B $G/CK_export.py s3 crop $KV > $L/crop.log 2>&1; RC[crop]=$?; } || RC[crop]=99
  [ ${RC[crop]} = 0 ] && { TF_NUM_INTEROP_THREADS=2 TF_NUM_INTRAOP_THREADS=2 bash tools/py_stardist.sh tools/sonda/S3_stardist.py $U > $L/stardist.log 2>&1; RC[stardist]=$?; } || RC[stardist]=99
  [ ${RC[stardist]} = 0 ] && { $PY -B $G/CK_export.py s3 export $KV > $L/export.log 2>&1; RC[export]=$?; } || RC[export]=99
  if [ ${RC[export]} = 0 ]; then
    printf 'V\t%s\t%s\ttumour\treal\tV\t-\n' $U $D > $TR/jobs_tile.tsv; cool
    bash tools/sonda/C5_full_chain.sh $TR/jobs_tile.tsv $TR $REF 1 $L/chain_tile.log; RC[chain_driver]=$?
    RC[chain_fail_lines]=$(grep -c FAIL $L/chain_tile.log || true)
  else RC[chain_driver]=99; RC[chain_fail_lines]=99; fi
  # controllo geometrico senza espressione (orientamento H&E / quadratini e quota di quadratini coperti da un nucleo): <CK_ROOT>/tile/geometry.json
  $PY -B $G/CK_export.py geom > $L/geom.log 2>&1; RC[geom]=$?
  t1 tile
  rcj=$(for k in "${!RC[@]}"; do printf '"%s": %s,' $k ${RC[$k]}; done)
  $PY -B -c "
import os, sys, json; sys.path.insert(0, '$G'); import CK_common as CK
rc = json.loads('{' + '''$rcj'''.rstrip(',') + '}')
want = ['$TR/areas_tile_$KV.csv', '$TR/seg/$U/roi.tif', '$TR/seg/$U/crop.json', '$TR/seg/$U/stardist.npz'] + \
       ['$D/' + f for f in ('bins.parquet', 'X.parquet', 'genes.tsv', 'cells.parquet', 'export.json', 'b2c_label.json', 'exp_labels_expanded.npy', 'blocks.csv',
                             'blocks_counts.mtx', 'rctd.json', 'rctd_blocks.csv', 'labels_transferred.parquet', 'cells_label.parquet', 'chain_times.tsv')] + \
       ['$TR/measures/V/$U.json']
files = {p: bool(os.path.exists(p) and os.path.getsize(p) > 0) for p in want}
ok = all(v == 0 for k, v in rc.items()) and all(files.values())
gp = '$TR/geometry.json'; geo = json.load(open(gp)) if os.path.exists(gp) else {}
gsum = {'pass': bool(geo.get('pass', False)), 'file': gp, 'auc_identity': {k: v['auc']['identity'] for k, v in geo.get('orientation', {}).items()},
        'auc_margin': {k: v['margin'] for k, v in geo.get('orientation', {}).items()}, 'nuclear_coverage_tile': geo.get('nuclear_coverage', {}).get('tile'),
        'nuclear_coverage_accepted': geo.get('nuclear_coverage', {}).get('accepted')}
g = {'gate': 'G-TILE', 'rule': 'docs/costruzione/REGOLA_C11.md «Cancelli»: si leggono solo codice d\'uscita e presenza dei file', 'tissue': '$T', 'root': '$TR',
     'ref': '$REF', 'exit_codes': rc, 'files_present': files, 'n_files_present': int(sum(files.values())), 'n_files': len(files), 'pass': bool(ok),
     'ref_md5': open('$TR/ref_md5.txt').read().split(), 'geometry': gsum, 'geometry_note': 'controllo in piu\' (coordinatore, C12), non della regola: pass = regola di G-TILE; la corsa richiede anche geometry.pass'}
CK.dump(g, CK.gate_path('G-TILE_$T.json')); print(json.dumps({'G-TILE': '$T', 'pass': g['pass'], 'geometry': gsum['pass'], 'exit_codes': rc, 'files': f\"{g['n_files_present']}/{g['n_files']}\"}))
" | tee -a $L/driver.log
  exit 0
fi

[ "$MODE" = run ] || { echo "modo: check | tile <kidney|liver> | run <kidney|liver>"; exit 2; }
T=${2:-}; case "$T" in kidney|liver) ;; *) echo "tessuto: kidney | liver"; exit 2;; esac
W=${CK_W:-20}; [ "$W" -gt 20 ] && W=20; WR=$W
export CK_TISSUE=$T CK_ROOT=$M/CK_run/$T; unset CK_RES; RES=$TOPR/$T; L=$CK_ROOT/logs; mkdir -p $L $RES
ck "CK.check_layout(); print('CK', CK.TISSUE, CK.ROOT, CK.RES)" | tee -a $L/driver.log || fail layout
read KV KT KS <<< "$(ck "k = CK.keys(); print(k['V'], k['T'], k['S'])")"
echo "CK_run run $T root=$CK_ROOT res=$RES keys=$KV,$KT,$KS W<=$W $(git rev-parse --short HEAD)" | tee -a $L/driver.log
# precondizioni (REGOLA_C11 «Dati», «Cancelli»: se un cancello fallisce i numeri della sua parte non si leggono)
for g in G-REF.json G-AREAS.json G-FROZEN.json G-TILE_$T.json; do ck "sys.exit(0 if CK.gate_ok(CK.gate_path('$g'), '$T') else 1)" || fail "$g assente o non superato"; done
ck "import json; sys.exit(0 if json.load(open(CK.gate_path('G-TILE_$T.json'))).get('geometry', {}).get('pass') else 1)" || fail "G-TILE_$T.json: controllo geometrico non superato"
cmp -s $CK_ROOT/tile/ref_md5.txt <(cd $CK_ROOT/ref && md5sum ref_L_counts.mtx ref_L_cells.csv ref_L_genes.tsv markers_L.csv) || fail "riferimento diverso da quello di G-TILE: rifare 'CK_run.sh tile $T'"
n=$(awk -F'\t' '$2 ~ /costruzione 13/' data/holdout/HOLDOUT_LOG.tsv | wc -l); [ "$n" -ge 1 ] || fail "HOLDOUT_LOG: manca la riga di costruzione 13"
for f in tools/generalita/CK_areas.py tools/generalita/CK_reference.py tools/generalita/CK_export.py tools/generalita/CK_run.sh tools/generalita/CK_md5.sh; do
  grep -q "^$f	" data/holdout/ALLOWED_READERS.tsv || fail "ALLOWED_READERS: $f"; done
for k in $KV $KT $KS; do [ "$(tail -n +2 $RES/areas/areas_$k.csv 2>/dev/null | wc -l)" = 5 ] || fail "aree: $RES/areas/areas_$k.csv"; done
[ -f $CK_ROOT/ref/ref_L.json ] || fail "riferimento: $CK_ROOT/ref/ref_L.json"
[ -f $CK_ROOT/md5_before.txt ] || { t0 md5_before; bash $G/CK_md5.sh $T $CK_ROOT/md5_before.txt | tee -a $L/driver.log; t1 md5_before; }
t0 export
( export S3_ROOT=$CK_ROOT; for k in $KV $KT $KS; do export "S3_AREAS_$k=$RES/areas/areas_$k.csv"; done
  [ -f $CK_ROOT/crop.done ] || { for k in $KV $KT $KS; do $PY -B $G/CK_export.py s3 crop $k || exit 1; done; touch $CK_ROOT/crop.done; } || exit 1
  [ -f $CK_ROOT/stardist.done ] || { TF_NUM_INTEROP_THREADS=4 TF_NUM_INTRAOP_THREADS=4 bash tools/py_stardist.sh tools/sonda/S3_stardist.py all && touch $CK_ROOT/stardist.done; } || exit 1
  [ -f $CK_ROOT/export.done ] || { for k in $KV $KT $KS; do $PY -B $G/CK_export.py s3 export $k || exit 1; done; touch $CK_ROOT/export.done; } || exit 1
  [ -f $CK_ROOT/perm.done ] || { $PY -B $G/CK_export.py s3 perm $KV && touch $CK_ROOT/perm.done; } || exit 1
  $PY -B $G/CK_export.py alias || exit 1 ) > $L/export.log 2>&1 || fail "EXPORT (vedi export.log)"
t1 export
t0 shift; $PY -B $G/CK_sim.py shift > $L/shift.log 2>&1 || fail "G-STAB (vedi shift.log e $RES/G-STAB.json): stop"; t1 shift
t0 chains_VTP; jobs_tsv V,T,P $CK_ROOT/jobs_VTP.tsv; cool
bash tools/sonda/C5_full_chain.sh $CK_ROOT/jobs_VTP.tsv $CK_ROOT $CK_ROOT/ref $WR $L/chain_VTP.log
[ "$(grep -c FAIL $L/chain_VTP.log || true)" = "0" ] || fail "catena V, T, P"; t1 chains_VTP
t0 sim
( export S3_ROOT=$CK_ROOT; [ -f $CK_ROOT/B/params_tumour.npz ] || $PY -B $G/CK_export.py bparams || exit 1; $PY -B $G/CK_export.py simB $WR || exit 1 ) > $L/simB.log 2>&1 || fail "B (vedi simB.log)"
$PY -B tools/conferma/CF_sim.py codecheck > $L/codecheck.log 2>&1 || fail "C3_patch_sim non applicata"
[ -f $CK_ROOT/C1/params/nuc_profile_tumour.json ] || $PY -B $G/CK_sim.py nucprof > $L/nucprof.log 2>&1 || fail NUCPROF
$PY -B $G/CK_sim.py fit > $L/fit.log 2>&1 || fail FIT
$PY -B $G/CK_sim.py sim $WR > $L/sim.log 2>&1 || fail SIM
$PY -B $G/CK_sim.py yreg > $L/yreg.log 2>&1 || fail YREG
$PY -B $G/CK_sim.py grec $WR > $L/grec.log 2>&1 || fail "G-REC (vedi grec.log e $RES/G-REC.json): stop"
t1 sim
t0 chains_BY; jobs_tsv B,Ysub,Yreg $CK_ROOT/jobs_BY.tsv; cool
bash tools/sonda/C5_full_chain.sh $CK_ROOT/jobs_BY.tsv $CK_ROOT $CK_ROOT/ref $WR $L/chain_BY.log
[ "$(grep -c FAIL $L/chain_BY.log || true)" = "0" ] || fail "catena B, Ysub, Yreg"; t1 chains_BY
t0 tables
python3 tools/sonda/S3_table.py $CK_ROOT/measures $RES/area_values_L.csv > $L/tables.log 2>&1 || fail TABLES
$PY -B $G/CK_D.py h $RES/area_values_L.csv $RES/h_L.csv >> $L/tables.log 2>&1 || fail H
t1 tables
t0 metro; $PY -B $G/CK_D.py metro > $L/CK_D.log 2>&1 || fail CK_D; t1 metro
t0 md5_after; bash $G/CK_md5.sh $T $CK_ROOT/md5_after.txt > /dev/null
ck "
import json; B=open('$CK_ROOT/md5_before.txt').read().splitlines(); A=open('$CK_ROOT/md5_after.txt').read().splitlines()
g={'n_files':len(B),'identical':B==A and len(B)>0,'diff':sorted(set(B)^set(A))[:20]}; g['pass']=g['identical']
CK.dump(g, '$RES/G-MD5.json'); print('G-MD5', g['pass'], g['n_files'])" | tee -a $L/driver.log; t1 md5_after
echo "$(date '+%F %T') CK_run run $T fine" | tee -a $L/driver.log
