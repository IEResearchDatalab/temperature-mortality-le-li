#!/usr/bin/env bash
# List EVERY missing input of analysis/run_paper_outputs.sh (the runner stops at the first one).
R=~/SHARED/temperature-mortality-le-li/results/europe
NR=$R/nexv12_20261223
B=$NR/main; T=$NR/paper_inputs/thresholds; E=$NR/paper_inputs/extreme_heat_days; U=$NR/uncertainty/main
# P95 threshold input: SSP1/SSP3 new run, SSP2 the edge-fixed merged root (input unchanged)
P=$T/trailing15_p95_p05
[ -e $P/ssp2/AT001C ] && SKIP_P95_SETUP=1
mkdir -p $P
ln -sfn $NR/p95/ssp1 $P/ssp1; ln -sfn $NR/p95/ssp3 $P/ssp3
cd ~/claude_scratch/261223_overnight/wt
miss=$(mktemp)
chk() { [ -s "$1" ] || echo "$1" >> $miss; }
cities=$(cat $B/ssp1/run_cities.txt); gcms=$(cat $B/ssp1/run_gcms.txt)
for f in data/city_results.csv data/wittgenstein_pop.csv data/wittgenstein_assr.csv $B/collected/object1_dataset.parquet $U/checks/gcms.txt $E/shared/gcms.txt; do chk $f; done
for s in 1 2 3; do
  chk $B/ssp$s/run_manifest.txt; chk $B/ssp$s/run_gcms.txt
  for c in $cities; do
    chk $B/ssp$s/$c/demography/00_demography_single_age.csv
    chk $B/ssp$s/$c/ENSEMBLE/01_attribution_grouped.csv
    for g in $gcms; do
      chk $B/ssp$s/$c/$g/01_attribution_grouped.csv
      chk $B/ssp$s/$c/$g/checks/01_moving_heat_thresholds.csv
      chk $E/ssp$s/$c/$g/01_extreme_heat_days.csv
      chk $T/trailing30_p975/ssp$s/$c/$g/01_attribution_grouped.csv
      chk $T/trailing15_p95_p05/ssp$s/$c/$g/01_attribution_grouped.csv
    done
  done
  for spec in europe/EUROPE region/Eastern region/Northern region/Southern region/Western $(for c in $(Rscript -e 'cat(sort(unique(data.table::fread("data/city_results.csv")$CNTR_CODE)))'); do echo country/$c; done); do
    for f in 03_master_table.csv 04_le_li_levels.csv 04_between_branch_decomposition.csv 04_within_branch_period_decomposition.csv; do chk $B/geographies/ssp$s/$spec/$f; done
  done
done
for s in 2 3; do for g in $gcms; do chk $U/part01/ssp$s/$g/experiment_metrics.parquet; chk $U/part01/ssp$s/$g/annual_risk.parquet; done; done
n=$(wc -l < $miss); echo "missing: $n"
[ $n -gt 0 ] && sed -E "s|/[A-Z]{2}[0-9]{3}[A-Z]/|/<city>/|; s|/(ACCESS|BCC|CMCC|CanESM|EC_|GFDL|IITM|INM|IPSL|KACE|MIROC|MPI|MRI|NorESM)[A-Za-z0-9_]*/|/<gcm>/|" $miss | sort | uniq -c | sort -rn | head -20
