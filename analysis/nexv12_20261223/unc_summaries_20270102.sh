#!/usr/bin/env bash
# Rerun the 9 ERF uncertainty summaries (the queue did not write checks/gcms.txt)
cd ~/claude_scratch/261223_overnight/wt
NR=/home/daniprec/SHARED/temperature-mortality-le-li/results/europe/nexv12_20261223
gcms=$(Rscript -e "suppressMessages(source(\"pipeline/00_pkg_params.R\")); cat(gcmlist, sep=\"\n\")")
for cfg in main p95 w30; do ur=$NR/uncertainty/$cfg; echo "$gcms" > $ur/checks/gcms.txt
  for s in 3 1 2; do
    UNCERTAINTY_ROOT=$ur SSP=$s BATCH_ROOT=$NR/uncertainty/shim_$cfg Rscript analysis/summarize_erf_uncertainty.R > $ur/summary_ssp$s.log 2>&1 && r=OK || r=FAILED
    echo "$(date "+%F %T") unc summary $cfg SSP$s $r" | tee -a ~/claude_scratch/261223_overnight/queue.log
  done; done
