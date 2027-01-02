#!/usr/bin/env bash
# Wait for the SSP1 city decompositions + Objects 2-3 collect, then build the paper outputs from the nexv12 roots,
# then rerun the 9 ERF uncertainty summaries against the new Table 1.
set -uo pipefail
Q=~/claude_scratch/261223_overnight
NR=~/SHARED/temperature-mortality-le-li/results/europe/nexv12_20261223
FR=$NR/paper_outputs_20270102
log() { echo "$(date '+%F %T') $*" | tee -a $Q/queue.log; }
while pgrep -f ssp1_city_decomp_20270102.sh > /dev/null; do sleep 120; done
grep -q "main: collect Objects 2-3 OK" $Q/queue.log || { log "paper outputs: NOT started, Objects 2-3 collect did not succeed"; exit 1; }
cd $Q/wt
export BATCH_ROOT=$NR/main FIGURE_ROOT=$FR THRESHOLD_ROOT=$NR/paper_inputs/thresholds \
       EXTREME_HEAT_DAYS_ROOT=$NR/paper_inputs/extreme_heat_days UNCERTAINTY_ROOT=$NR/uncertainty/main \
       TABLE1_CORES=8 THRESHOLD_SUMMARY_CORES=8 EXTREME_HEAT_DAYS_SUMMARY_CORES=8
log "paper outputs: start ($FR)"
if analysis/run_paper_outputs.sh > $Q/paper_outputs_20270102.log 2>&1; then log "paper outputs: OK"; else log "paper outputs: FAILED, see $Q/paper_outputs_20270102.log"; exit 1; fi
t1=$(find $FR -name table1_full.csv | head -1)
[ -n "$t1" ] || { log "unc summaries: no table1_full.csv under $FR"; exit 1; }
for cfg in main p95 w30; do ur=$NR/uncertainty/$cfg
  for s in 3 1 2; do
    TABLE1_FULL=$t1 UNCERTAINTY_ROOT=$ur SSP=$s BATCH_ROOT=$NR/uncertainty/shim_$cfg Rscript analysis/summarize_erf_uncertainty.R > $ur/summary_ssp$s.log 2>&1 && r=OK || r=FAILED
    log "unc summary $cfg SSP$s $r"
  done; done
log "paper outputs chain: done"
