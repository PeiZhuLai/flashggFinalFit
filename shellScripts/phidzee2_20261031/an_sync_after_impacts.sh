#!/usr/bin/env bash
# impacts（13238747 wilson、13238748 xsec）跑完後：確認 30+30 個新 Expected_Impacts.pdf → AN sync_figures.sh → compile.sh。
# 使用者 10-30：「impacts 跑完同步 AN」（phidzee2 沿用）。不 commit、不 push（AN 的 commit/push 要先問）。
set -o pipefail
C=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine
AN=/afs/cern.ch/work/p/pelai/HZa/AN/AN-25-172
L=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit/shellScripts/phidzee2_20261031/logs
say() { echo "[$(date '+%F %T')] $*"; }
stop() { say "STOP: $*"; exit 1; }
t0=$(condor_q 13238747 -af QDate 2>/dev/null | head -1); [ -n "$t0" ] || t0=$(date -d "2026-10-31 23:43" +%s)
say "waiting for impacts 13238747 13238748 (QDate $t0)"
empty=0
while [ "$empty" -lt 2 ]; do
  sleep 300
  n=$(condor_q 13238747 13238748 -af ProcId 2>/dev/null | wc -l)
  if [ "$n" -eq 0 ]; then empty=$((empty+1)); else empty=0
    h=$(condor_q 13238747 13238748 -const 'JobStatus==5' -af ProcId 2>/dev/null | wc -l); [ "$h" -gt 0 ] && say "held impacts: $h"
  fi
done
say "impacts left the queue"
for d in output_impacts output_impacts_xsec; do
  n=$(find $C/$d -maxdepth 1 -name "*_Expected_Impacts.pdf" -newermt "@$t0" | wc -l)
  [ "$n" -eq 30 ] || stop "$d: $n/30 new Expected_Impacts.pdf (see Combine/impact_logs)"
  say "$d: 30/30 new"
done
cd $AN || stop "no AN dir"
bash sync_figures.sh > $L/an_sync_figures.log 2>&1 || stop "sync_figures.sh failed (logs/an_sync_figures.log)"
say "sync_figures done"
bash compile.sh > compile_run.log 2>&1 || stop "compile.sh failed (AN compile_run.log)"
nerr=$(grep -cE "^! |LaTeX Error:" compile_run.log)
[ "$nerr" -eq 0 ] || stop "compile: $nerr LaTeX errors"
say "AN compiled: $(ls -l --time-style=+%H:%M out/AN-25-172_temp.pdf | awk '{print $6, $5}')"
say "AN SYNC DONE (not committed)"
