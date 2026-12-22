#!/usr/bin/env bash
# Overnight queue, 22-23 Dec 2026: rebuild tmeanproj with NEX-GDDP-CMIP6 v1.2 for SSP1-2.6 and SSP3-7.0,
# then rerun the main, P95 and 30-year-window configurations and the ERF uncertainty runs on it.
# Never writes into existing result roots. Everything new goes under $NR. Resumable (.done markers).
# Usage: queue.sh [phase ...]   phases: nex main p95 w30 unc   (default: all, in that order)
# Status: $Q/queue.log (one line per step), failures in <root>/failed.txt, STOP file in $Q stops between steps.
set -uo pipefail
R=~/SHARED/temperature-mortality-le-li
Q=~/claude_scratch/261223_overnight
WT=${WT:-$Q/wt}
NR=${NR:-$R/results/europe/nexv12_20261223}
ORIG=$R/results/europe/heatsplit_20261013                 # canonical Parts 00-04 (SSP1 at 0.9995)
EDGE=$R/results/europe/heatsplit_20261222_edgefix         # main run with the edge-rule fix (SSP2 taken from here)
AG=$R/results/ssp1_assr_as_given_20261221/run             # SSP1 demography with survival ratios as given
P95SRC=$R/results/europe/threshold_sensitivities_20261104/trailing15_p95_p05
P95EDGE=$R/results/europe/p95_edgefix_20261222
W30SRC=$R/results/europe/threshold_sensitivities_20261104/trailing30_p975
W30EDGE=$R/results/europe/edge_rule_fix_20261222/w30
NC=${NC:-28}
export R Q WT NR ORIG EDGE AG P95SRC P95EDGE W30SRC W30EDGE N_HORIUCHI=400 DECOMP_ANNUAL=0
log() { echo "$(date '+%F %T') $*" | tee -a $Q/queue.log; }
stopcheck() { [ -e $Q/STOP ] && { log "STOP file found, exiting"; exit 0; }; }
cd $WT || exit 1
[ -e references ] || ln -s $R/references references
cities=${CITIES:-$(ls $ORIG/ssp3 | grep -E '^[A-Z]{2}[0-9]{3}[A-Z]$')}
gcms=$(Rscript -e 'suppressMessages(source("pipeline/00_pkg_params.R")); cat(gcmlist, sep="\n")')
export cities gcms

# ---------------- shared job helpers ----------------
part() { # part <root> <ssp> <city> <dirname> <gcm> <script> [ENV=..]
  local root=$1 ssp=$2 c=$3 dn=$4 g=$5 s=$6; shift 6; local d=$root/ssp$ssp/$c/$dn
  mkdir -p $d/checks
  env CITY_ID=$c GEO_LEVEL=city GEO_ID=$c SSP=$ssp GCM=$g OUT_DIR=$d CHECK_DIR=$d/checks \
      DEMOG_DIR=$root/ssp$ssp/$c/demography "$@" Rscript pipeline/$s.R >> $d/log.txt 2>&1
}
geo() { # geo <root> <ssp> <level> <id>
  local root=$1 s=$2 level=$3 id=$4 label; case $level in europe) label=Europe;; region) label="$id Europe";; country) label=$id;; esac
  local d=$root/geographies/ssp$s/$level/$id; [ -f $d/.done ] && return 0; mkdir -p $d/checks
  for n in 400 800; do
    env N_HORIUCHI=$n ANALYSIS_MODE=geography GEO_LEVEL=$level GEO_ID=$id GEO_LABEL="$label" SSP=$s GCM=ENSEMBLE OUT_DIR=$d CHECK_DIR=$d/checks \
        OBJECT1_FILE=$root/collected/object1_dataset.parquet Rscript pipeline/03_master_table.R > $d/log.txt 2>&1 &&
    env N_HORIUCHI=$n ANALYSIS_MODE=run GEO_LEVEL=$level GEO_ID=$id GEO_LABEL="$label" SSP=$s GCM=ENSEMBLE OUT_DIR=$d CHECK_DIR=$d/checks \
        Rscript pipeline/04_le_li_decomposition.R >> $d/log.txt 2>&1 && { echo "n_horiuchi=$n" > $d/.done; return 0; }
  done
  echo "geo $s $level $id" >> $root/failed.txt
}
# config env: thresholds and prep file per configuration
cfg_env() { case $1 in
  main) echo "PREP_DATA_FILE=$ORIG/shared/prep_data.RData EXTREME_COLD_PROB=0.025 EXTREME_HEAT_PROB=0.975 EXTREME_WINDOW_YEARS=15";;
  p95)  echo "PREP_DATA_FILE=$P95SRC/shared/prep_data.RData EXTREME_COLD_PROB=0.05 EXTREME_HEAT_PROB=0.95 EXTREME_WINDOW_YEARS=15";;
  w30)  echo "PREP_DATA_FILE=$W30SRC/shared/prep_data.RData EXTREME_COLD_PROB=0.025 EXTREME_HEAT_PROB=0.975 EXTREME_WINDOW_YEARS=30";;
esac; }
# one GCM: Part 01, plus Parts 02-04 (levels only) for the main configuration
gcm_job() { local cfg=$1 s=$2 c=$3 g=$4 root=$NR/$1 d=$NR/$1/ssp$2/$3/$4; [ -f $d/.done ] && return 0
  if part $root $s $c $g $g 01_attribution $(cfg_env $cfg); then
    if [ $cfg = main ]; then
      if part $root $s $c $g $g 02_single_age && part $root $s $c $g $g 03_master_table && part $root $s $c $g $g 04_le_li_decomposition LEVELS_ONLY=1; then
        rm -f $d/02_single_age_an.csv $d/03_master_table.csv; touch $d/.done; return 0; fi
    else touch $d/.done; return 0; fi
  fi
  echo "gcm $cfg $s $c $g" >> $root/failed.txt; }
# ENSEMBLE: Part 01 mean over GCMs, then Parts 02-04 (main) or 02-03 (p95); Part 01 only (w30)
ens_job() { local cfg=$1 s=$2 c=$3 root=$NR/$1 d=$NR/$1/ssp$2/$3/ENSEMBLE; [ -f $d/.done ] && return 0
  local ok=1; part $root $s $c ENSEMBLE ENSEMBLE 01_attribution $(cfg_env $cfg) || ok=0
  if [ $ok = 1 ] && [ $cfg != w30 ]; then
    part $root $s $c ENSEMBLE ENSEMBLE 02_single_age && part $root $s $c ENSEMBLE ENSEMBLE 03_master_table || ok=0
    # SSP1 (survival ratios as given) city ensembles: levels only, as in results/ssp1_assr_as_given_20261221 (zero-death
    # age groups break the decomposition closure checks at city level; geographies run the full decomposition)
    if [ $ok = 1 ] && [ $cfg = main ]; then part $root $s $c ENSEMBLE ENSEMBLE 04_le_li_decomposition LEVELS_ONLY=$([ $s = 1 ] && echo 1 || echo 0) || ok=0; fi
    [ $ok = 1 ] && [ $cfg = p95 ] && rm -f $d/02_single_age_an.csv
  fi
  [ $ok = 1 ] && touch $d/.done || echo "ens $cfg $s $c" >> $root/failed.txt; }
export -f part geo cfg_env gcm_job ens_job

# set up a configuration root: SSP1 and SSP3 recomputed (SSP1 demography as given), SSP2 linked to the edge-fixed run
setup_root() { local cfg=$1 root=$NR/$1 ssp2src=$2
  mkdir -p $root
  for c in $cities; do
    mkdir -p $root/ssp1/$c $root/ssp3/$c
    ln -sfn $AG/ssp1/$c/demography $root/ssp1/$c/demography
    ln -sfn $ORIG/ssp3/$c/demography $root/ssp3/$c/demography
    if [ $cfg = w30 ]; then
      mkdir -p $root/ssp2/$c
      for g in $gcms; do
        if [ -d $W30EDGE/ssp2/$c/$g ]; then ln -sfn $W30EDGE/ssp2/$c/$g $root/ssp2/$c/$g; else ln -sfn $W30SRC/ssp2/$c/$g $root/ssp2/$c/$g; fi
      done
    else
      [ -e $root/ssp2/$c ] || { mkdir -p $root/ssp2; ln -s $ssp2src/ssp2/$c $root/ssp2/$c; }
    fi
  done
}
run_cfg() { local cfg=$1 root=$NR/$1
  stopcheck; log "$cfg: GCM jobs (SSP1, SSP3)"
  for s in 1 3; do for c in $cities; do for g in $gcms; do echo "$cfg $s $c $g"; done; done; done | xargs -P $NC -L1 bash -c 'gcm_job "$0" "$1" "$2" "$3"'
  stopcheck; log "$cfg: ENSEMBLE jobs"
  for s in 1 3; do for c in $cities; do echo "$cfg $s $c"; done; done | xargs -P $NC -L1 bash -c 'ens_job "$0" "$1" "$2"'
  if [ -s $root/failed.txt ]; then log "$cfg: FAILED city jobs ($(wc -l < $root/failed.txt)), see $root/failed.txt"; return 1; fi
  log "$cfg: city jobs done"
}

phase_nex() {
  stopcheck; log "nex: correcting SSP1/SSP3 with NEX v1.2 (36 GCM x SSP units)"
  cd $Q/nex
  for g in ACCESS_CM2 ACCESS_ESM1_5 BCC_CSM2_MR CMCC_ESM2 CanESM5 EC_Earth3 EC_Earth3_Veg_LR GFDL_ESM4 INM_CM4_8 INM_CM5_0 IPSL_CM6A_LR KACE_1_0_G MIROC6 MPI_ESM1_2_HR MPI_ESM1_2_LR MRI_ESM2_0 NorESM2_LM NorESM2_MM; do
    for s in 1 3; do echo "$g $s"; done; done | xargs -P 18 -L1 bash -c 'python3 worker.py "$0" "$1" > logs_$0_$1.txt 2>&1 || echo "$0 $1" >> worker_failed.txt'
  if [ -s worker_failed.txt ]; then log "nex: worker failures: $(tr '\n' ';' < worker_failed.txt); retrying once"; mv worker_failed.txt worker_failed_1.txt
    while read -r g s; do python3 worker.py $g $s >> logs_${g}_$s.txt 2>&1 || echo "$g $s" >> worker_failed.txt; done < worker_failed_1.txt; fi
  if [ -s worker_failed.txt ]; then log "nex: FAILED units: $(tr '\n' ';' < worker_failed.txt)"; cd $WT; return 1; fi
  log "nex: assembling corrected tmeanproj"
  if [ -L $NR/input/tmeanproj.gz.parquet ]; then log "nex: REFUSING, $NR/input/tmeanproj.gz.parquet is a symlink"; cd $WT; return 1; fi
  if OUT_FILE=$NR/input/tmeanproj.gz.parquet Rscript assemble.R > assemble.log 2>&1; then log "nex: OK, $(tail -1 assemble.log)"; cd $WT; else log "nex: assemble FAILED, see $Q/nex/assemble.log"; cd $WT; return 1; fi
}
phase_main() {
  setup_root main $EDGE; run_cfg main || return 1
  local root=$NR/main
  log "main: collect Object 1"; mkdir -p $root/collected
  env ANALYSIS_MODE=collect BATCH_ROOT=$root Rscript pipeline/03_master_table.R > $root/collected/03_collect.log 2>&1 || { log "main: collect Object 1 FAILED"; return 1; }
  log "main: geographies (Europe, regions, countries; SSP1, SSP3)"
  mkdir -p $root/geographies; ln -sfn $EDGE/geographies/ssp2 $root/geographies/ssp2
  { for s in 1 3; do echo "$root $s europe EUROPE"; for r in Eastern Northern Southern Western; do echo "$root $s region $r"; done
      for cc in $(Rscript -e 'cat(sort(unique(data.table::fread("data/city_results.csv")$CNTR_CODE)))'); do echo "$root $s country $cc"; done; done; } | xargs -P $NC -L1 bash -c 'geo "$0" "$1" "$2" "$3"'
  log "main: collect Objects 2-3"
  env ANALYSIS_MODE=collect BATCH_ROOT=$root Rscript pipeline/04_le_li_decomposition.R > $root/collected/04_collect.log 2>&1 || log "main: collect Objects 2-3 FAILED"
  [ -s $root/failed.txt ] && log "main: failures: $(tr '\n' ';' < $root/failed.txt)"
  log "main: done"
}
phase_p95() {
  setup_root p95 $P95EDGE; run_cfg p95 || return 1
  local root=$NR/p95
  log "p95: collect Object 1"; mkdir -p $root/collected
  env ANALYSIS_MODE=collect BATCH_ROOT=$root Rscript pipeline/03_master_table.R > $root/collected/03_collect.log 2>&1 || { log "p95: collect Object 1 FAILED"; return 1; }
  log "p95: geographies (Europe, regions; SSP1, SSP3)"
  mkdir -p $root/geographies; ln -sfn $P95EDGE/geographies/ssp2 $root/geographies/ssp2
  { for s in 1 3; do echo "$root $s europe EUROPE"; for r in Eastern Northern Southern Western; do echo "$root $s region $r"; done; done; } | xargs -P 10 -L1 bash -c 'geo "$0" "$1" "$2" "$3"'
  [ -s $root/failed.txt ] && log "p95: failures: $(tr '\n' ';' < $root/failed.txt)"
  log "p95: done"
}
phase_w30() { setup_root w30 none; run_cfg w30 || return 1; log "w30: done"; }
phase_unc() {
  # shim batch roots: prep_data (thresholds) of each configuration + demography (SSP1 as given, SSP2/SSP3 canonical)
  for cfg in main p95 w30; do
    local sh=$NR/uncertainty/shim_$cfg; mkdir -p $sh
    case $cfg in main) ln -sfn $ORIG/shared $sh/shared;; p95) ln -sfn $P95SRC/shared $sh/shared;; w30) ln -sfn $W30SRC/shared $sh/shared;; esac
    ln -sfn $AG/ssp1 $sh/ssp1; ln -sfn $ORIG/ssp2 $sh/ssp2; ln -sfn $ORIG/ssp3 $sh/ssp3
  done
  for job in "main 3" "main 1" "main 2" "p95 3" "p95 1" "p95 2" "w30 3" "w30 1" "w30 2"; do
    set -- $job; local cfg=$1 s=$2 ur=$NR/uncertainty/$1; stopcheck
    mkdir -p $ur/logs/ssp$s $ur/checks
    local n=$(find $ur/part01/ssp$s -mindepth 2 -maxdepth 2 -name .done 2>/dev/null | wc -l)
    [ "$n" -eq 19 ] && { log "unc: $cfg SSP$s already complete"; continue; }
    log "unc: $cfg SSP$s start (19 GCMs x 500 draws)"
    export cfg s ur
    echo "$gcms" | xargs -P 19 -I{} bash -c '[ -s $ur/part01/ssp$s/{}/.done ] && exit 0; env $(cfg_env $cfg) SSP=$s GCM={} DRAW_IDS=1-500 CITY_IDS=all BATCH_ROOT=$NR/uncertainty/shim_$cfg UNCERTAINTY_ROOT=$ur Rscript analysis/erf_uncertainty_pilot.R > $ur/logs/ssp$s/{}.log 2>&1 || echo "{}" >> $ur/checks/ssp${s}_failed.txt'
    n=$(find $ur/part01/ssp$s -mindepth 2 -maxdepth 2 -name .done 2>/dev/null | wc -l)
    log "unc: $cfg SSP$s finished $n/19 GCMs"
    if [ "$n" -eq 19 ]; then
      UNCERTAINTY_ROOT=$ur SSP=$s BATCH_ROOT=$NR/uncertainty/shim_$cfg Rscript analysis/summarize_erf_uncertainty.R > $ur/summary_ssp$s.log 2>&1 && log "unc: $cfg SSP$s summary OK" || log "unc: $cfg SSP$s summary FAILED (non-blocking)"
    fi
  done
  log "unc: done"
}

phases=${*:-nex main p95 w30 unc}
log "queue start: phases [$phases], code $(git rev-parse --short HEAD), NC=$NC"
for p in $phases; do
  case $p in
    nex) phase_nex || { log "queue stopped: nex failed, nothing downstream started"; exit 1; } ;;
    main) phase_main || log "main failed, continuing with the next phase" ;;
    p95) phase_p95 || log "p95 failed, continuing with the next phase" ;;
    w30) phase_w30 || log "w30 failed, continuing with the next phase" ;;
    unc) phase_unc ;;
  esac
done
log "queue finished"
