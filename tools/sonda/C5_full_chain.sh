#!/usr/bin/env bash
# tools/sonda/C5_full_chain.sh - costruzione 5, parte 2: tools/sonda/S3_chain.sh (invariato) su una lista con S3_ROOT e S3_REF dati, W processi,
# guardia termica come tools/sonda/S9_U_chain.sh: Tctl ogni 60 s in <log>.thermal; due letture consecutive > 90 C -> arresto del gruppo di processi
# e rilancio con W - 4 (la catena salta cio' che esiste). Uso: bash tools/sonda/C5_full_chain.sh <jobs.tsv> <S3_ROOT> <S3_REF> <W> <log>
set -uo pipefail
cd ~/2025.geo_spatialtrans
JOBS=$1; export S3_ROOT=$2 S3_REF=$3; W=$4; LOG=$5; [ "$W" -gt 20 ] && W=20
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
tctl() { sensors 2>/dev/null | awk '/Tctl/ {gsub(/[+°C]/, "", $2); print $2; exit}'; }
echo "start $(date +%s) W=$W jobs=$JOBS" >> $LOG.thermal
while true; do
  setsid bash tools/sonda/S3_chain.sh $JOBS $W >> $LOG 2>&1 &
  CP=$!; hot=0; stopped=0
  while kill -0 $CP 2>/dev/null; do
    sleep 60; t=$(tctl); echo "$(date +%s) W=$W Tctl=$t load=$(cut -d' ' -f1 /proc/loadavg)" >> $LOG.thermal
    if awk -v t="$t" 'BEGIN{exit !(t > 90)}'; then hot=$((hot + 1)); else hot=0; fi
    if [ $hot -ge 2 ] && [ $W -gt 4 ]; then
      echo "$(date +%s) HOT: stop group $CP, W $W -> $((W - 4))" >> $LOG.thermal
      kill -TERM -- -$CP 2>/dev/null; sleep 5; kill -KILL -- -$CP 2>/dev/null; wait $CP 2>/dev/null; W=$((W - 4)); stopped=1; break
    fi
  done
  wait $CP 2>/dev/null
  [ $stopped -eq 1 ] && continue
  break
done
echo "end $(date +%s) W=$W" >> $LOG.thermal
