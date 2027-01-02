#!/usr/bin/env bash
# w30 SSP2 city ENSEMBLE Part 01 (mean over the 19 linked GCM runs), needed by Figure 1; the queue built SSP1/SSP3 only.
set -uo pipefail
cd ~/claude_scratch/261223_overnight/wt
R=~/SHARED/temperature-mortality-le-li; NR=$R/results/europe/nexv12_20261223; ORIG=$R/results/europe/heatsplit_20261013
W30SRC=$R/results/europe/threshold_sensitivities_20261104/trailing30_p975
export NR ORIG W30SRC
job() { c=$1; d=$NR/w30/ssp2/$c/ENSEMBLE; [ -f $d/.done ] && return 0
  ln -sfn $ORIG/ssp2/$c/demography $NR/w30/ssp2/$c/demography; mkdir -p $d/checks
  env CITY_ID=$c GEO_LEVEL=city GEO_ID=$c SSP=2 GCM=ENSEMBLE OUT_DIR=$d CHECK_DIR=$d/checks DEMOG_DIR=$NR/w30/ssp2/$c/demography \
      PREP_DATA_FILE=$W30SRC/shared/prep_data.RData EXTREME_COLD_PROB=0.025 EXTREME_HEAT_PROB=0.975 EXTREME_WINDOW_YEARS=30 \
      Rscript pipeline/01_attribution.R > $d/log.txt 2>&1 && touch $d/.done || echo $c >> $NR/w30/failed_ssp2_ensemble.txt; }
export -f job
ls $NR/w30/ssp2 | grep -E "^[A-Z]{2}[0-9]{3}[A-Z]$" | xargs -P 12 -I{} bash -c "job {}"
echo "done, failures $(cat $NR/w30/failed_ssp2_ensemble.txt 2>/dev/null | wc -l)"
