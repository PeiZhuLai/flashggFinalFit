#!/usr/bin/env bash
# observed limit（使用者 10-26 明確要求；結果只放 EOS home，不進 AN）：用目前的 datacard（內插點效率已修正）重跑 observed，再畫圖。
# 舊的 observed 結果備份為 Combine/output_combine_results_observed{,_wilson}_preInterpCut_20261026
# 輸出圖：/eos/home-p/pelai/HZa/output_plots/limits_observed_20261026
set -o pipefail
FF=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
cd $FF/.. && source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1 && eval "$(scramv1 runtime -sh)"
cd $FF/Combine && bash 1b_makeLimits_observed.sh || exit 1
for c in observed observed_wilson; do n=$(ls $FF/Combine/output_combine_results_$c/higgsCombine*.AsymptoticLimits.mH125.38.root | wc -l); [ "$n" -eq 30 ] || { echo "!! $c: $n files"; exit 2; }; find $FF/Combine/output_combine_results_$c -name 'higgsCombine*.root' ! -newer $0 | grep -q . && { echo "!! $c not all rewritten"; exit 3; }; done
mkdir -p /eos/home-p/pelai/HZa/output_plots/limits_observed_20261026
cd $FF/Plots && python3 makeLimitsPlot.py --outdir /eos/home-p/pelai/HZa/output_plots/limits_observed_20261026 --assume-xs 100 --higgs-xs 59703.914 --lumi 172.13 --formats pdf,png \
  --masses 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30 --only xs,br,wilson,compare \
  --results-dir $FF/Combine/output_combine_results_observed --results-dir-wilson $FF/Combine/output_combine_results_observed_wilson --tag-suffix _observed || exit 4
echo "OBSERVED DONE"
