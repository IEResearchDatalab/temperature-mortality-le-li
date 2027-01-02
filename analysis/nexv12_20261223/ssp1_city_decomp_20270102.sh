#!/usr/bin/env bash
# SSP1 city ENSEMBLE: full Part 04 decomposition. The queue ran levels only because zero-death age groups broke the
# closure checks; the expm1 fix (dafe714) removes that, so Objects 2-3 can be collected for SSP1 as for SSP3.
set -uo pipefail
Q=~/claude_scratch/261223_overnight; cd $Q/wt
export NR=~/SHARED/temperature-mortality-le-li/results/europe/nexv12_20261223
log() { echo "$(date "+%F %T") $*" | tee -a $Q/queue.log; }
rm -f $NR/main/failed_ssp1_decomp.txt
log "ssp1 city decomposition: start (854 cities, N=400)"
job() { c=$1; d=$NR/main/ssp1/$c/ENSEMBLE; [ -f $d/.done_decomp ] && return 0
  if env CITY_ID=$c GEO_LEVEL=city GEO_ID=$c SSP=1 GCM=ENSEMBLE OUT_DIR=$d CHECK_DIR=$d/checks DEMOG_DIR=$NR/main/ssp1/$c/demography \
       N_HORIUCHI=400 DECOMP_ANNUAL=0 LEVELS_ONLY=0 Rscript pipeline/04_le_li_decomposition.R > $d/log_decomp.txt 2>&1; then touch $d/.done_decomp
  else echo $c >> $NR/main/failed_ssp1_decomp.txt; fi; }
export -f job
ls $NR/main/ssp1 | grep -E "^[A-Z]{2}[0-9]{3}[A-Z]$" | xargs -P 28 -I{} bash -c "job {}"
log "ssp1 city decomposition: done, failures $(cat $NR/main/failed_ssp1_decomp.txt 2>/dev/null | wc -l)"
log "main: collect Objects 2-3 (retry)"
env ANALYSIS_MODE=collect BATCH_ROOT=$NR/main Rscript pipeline/04_le_li_decomposition.R > $NR/main/collected/04_collect.log 2>&1 && log "main: collect Objects 2-3 OK" || log "main: collect Objects 2-3 FAILED"
