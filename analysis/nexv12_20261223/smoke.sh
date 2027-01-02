#!/usr/bin/env bash
# Smoke test of the queue wiring on ES001C with the ORIGINAL input: outputs must equal existing roots.
set -u
Q=~/claude_scratch/261223_overnight; R=~/SHARED/temperature-mortality-le-li
S=$Q/smoke; rm -rf $S; mkdir -p $S/wt/data
for x in pipeline analysis; do ln -s $Q/wt/$x $S/wt/$x; done; ln -s $R/references $S/wt/references
for f in $R/data/*; do ln -s $f $S/wt/data/; done
cd $S/wt
NR=$S/root WT=$S/wt CITIES=ES001C NC=24 bash -c "source <(sed -n '1,/^phases=/p' $Q/queue.sh | sed '\$d'); setup_root main \$EDGE; run_cfg main; setup_root p95 \$P95EDGE; run_cfg p95; setup_root w30 none; run_cfg w30" > $S/run.log 2>&1
cat $S/root/*/failed.txt 2>/dev/null
Rscript $Q/smoke_cmp.R
# uncertainty wiring: P95 config, 1 GCM, 2 draws, 1 city
mkdir -p $S/unc/shim; ln -s $R/results/europe/threshold_sensitivities_20261104/trailing15_p95_p05/shared $S/unc/shim/shared
ln -s $R/results/europe/heatsplit_20261013/ssp3 $S/unc/shim/ssp3
EXTREME_COLD_PROB=0.05 EXTREME_HEAT_PROB=0.95 EXTREME_WINDOW_YEARS=15 SSP=3 GCM=GFDL_ESM4 DRAW_IDS=1-2 CITY_IDS=ES001C \
  BATCH_ROOT=$S/unc/shim UNCERTAINTY_ROOT=$S/unc/out Rscript analysis/erf_uncertainty_pilot.R > $S/unc.log 2>&1 && echo "unc smoke OK" || { echo "unc smoke FAILED"; tail -5 $S/unc.log; }
ls $S/unc/out/part01/ssp3/GFDL_ESM4 2>/dev/null
