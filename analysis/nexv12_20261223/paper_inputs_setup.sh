#!/usr/bin/env bash
# Manifests for the nexv12 main root and the layout analysis/run_paper_outputs.sh expects.
set -euo pipefail
R=~/SHARED/temperature-mortality-le-li/results/europe
NR=$R/nexv12_20261223
WT=~/claude_scratch/261223_overnight/wt
cd $WT
gcms=$(Rscript -e 'suppressMessages(source("pipeline/00_pkg_params.R")); cat(gcmlist, sep="\n")')
commit=$(git rev-parse HEAD)
for s in 1 2 3; do
  d=$NR/main/ssp$s
  echo "$gcms" > $d/run_gcms.txt
  ls $d | grep -E '^[A-Z]{2}[0-9]{3}[A-Z]$' > $d/run_cities.txt
  case $s in
    1) skip=1; src="SSP1 recomputed on the NEX v1.2 input; demography with survival ratios as given (results/ssp1_assr_as_given_20261221/run)";;
    2) skip=1; src="SSP2 linked per city to heatsplit_20261222_edgefix (input unchanged; edge-rule fix)";;
    3) skip=0; src="SSP3 recomputed on the NEX v1.2 input; demography from heatsplit_20261013";;
  esac
  cat > $d/run_manifest.txt <<EOF
started_at=2026-12-30T23:52:13+01:00
git_commit=$commit
run_config=nexv12_queue
ssp=$s
cities=all
n_horiuchi=400
decomp_annual=0
batch_root=results/europe/nexv12_20261223/main
skip_mx_plausibility_check=$skip
assr_one_replacement=none
n_cities=$(wc -l < $d/run_cities.txt)
n_gcms=19
source=$src
EOF
done
# Threshold sensitivities: the runner expects <root>/trailing30_p975 and <root>/trailing15_p95_p05
mkdir -p $NR/paper_inputs/thresholds
ln -sfn $NR/w30 $NR/paper_inputs/thresholds/trailing30_p975
ln -sfn $NR/p95 $NR/paper_inputs/thresholds/trailing15_p95_p05
# Extreme-heat days (P97.5): the main root's Part 01 outputs, with the shared GCM manifest
mkdir -p $NR/paper_inputs/extreme_heat_days/shared
for s in 1 2 3; do ln -sfn $NR/main/ssp$s $NR/paper_inputs/extreme_heat_days/ssp$s; done
echo "$gcms" > $NR/paper_inputs/extreme_heat_days/shared/gcms.txt
echo done
