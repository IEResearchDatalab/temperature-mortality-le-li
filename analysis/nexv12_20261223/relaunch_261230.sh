#!/usr/bin/env bash
# 30 Dec relaunch: the 27 Dec tmeanproj could not be read by arrow (footer too large), so every job after nex failed.
# Rewrite it with the fixed assemble.R (chunked, read-back check), move the 27 Dec failure lists aside, resume the queue.
set -uo pipefail
Q=~/claude_scratch/261223_overnight
NR=~/SHARED/temperature-mortality-le-li/results/europe/nexv12_20261223
log() { echo "$(date '+%F %T') $*" | tee -a $Q/queue.log; }
log "---- relaunch 2026-12-30: tmeanproj of 27 Dec unreadable by arrow (thrift size limit); rewriting with chunk_size and read-back check"
cd $Q/nex
mv $NR/input/tmeanproj.gz.parquet $NR/input/tmeanproj_20261227_unreadable.gz.parquet
if OUT_FILE=$NR/input/tmeanproj.gz.parquet Rscript assemble.R > assemble_20261230.log 2>&1; then
  log "nex: rewrite OK, $(grep 'read-back OK' assemble_20261230.log)"
else
  log "nex: rewrite FAILED, see $Q/nex/assemble_20261230.log; nothing downstream started"; exit 1
fi
rm -f $NR/input/tmeanproj_20261227_unreadable.gz.parquet
for f in $NR/main/failed.txt $NR/p95/failed.txt $NR/w30/failed.txt; do [ -f $f ] && mv $f ${f%.txt}_20261227.txt; done
for f in $NR/uncertainty/*/checks/ssp*_failed.txt; do [ -f $f ] && mv $f ${f%.txt}_20261227.txt; done
cd $Q && bash queue.sh main p95 w30 unc
