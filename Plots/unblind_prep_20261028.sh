#!/bin/bash
# HZa resolved（mA 1–30）unblinding 的三個步驟（依 CMS 流程）：先準備圖，不放進 AN。
#   Step 1a：unblinded pulls & impacts（r 浮動），代表點 mA 1、10、20、30（IMPACT_MASSES），xsec 卡與 Wilson 卡
#   Step 1b：goodness-of-fit，background-only（r 固定為 0），saturated，30 點；envelope index 固定在 B-only 擬合選的函數，
#            toys 用 --toysFrequentist（以 B-only 擬合後的 nuisance 產生）
#   Step 2 ：background-only 擬合後的 m_llγγ 分布 vs data，30 點（FitDiagnostics fit_b → plot_bonly_postfit.py）
#   Step 3 ：limit 圖（observed + expected），用現有的 output_combine_results_{observed,observed_wilson,xsec,wilson}
# 為什麼另寫：A_unblind_procedure.sh 的各步讀 6 月的 Combine/root_t2w（已過期；現在是 root_t2w_xsec / root_t2w_wilson），
#   第 1 步還會重建它並覆寫 observed limit；GOF 是 r 浮動，不是 background-only；S+B 圖的背景曲線是 S+B 擬合的背景成分，
#   不是 background-only 擬合。結果圖放 EOS home。
# 注意：photon ID SF 重量與 signal 重產後，signal 相關的結果（impacts、limit）要重跑；B-only 的 GOF 與分布不受 signal 影響。
# 輸入：Combine/root_t2w_{xsec,wilson}/<m>_Datacard_leptons.root
# 輸出：圖 /eos/home-p/pelai/HZa/output_plots/unblind_prep_20261028/{1a_impacts,1b_gof_bonly,2_bonly_postfit,3_limits}/
#       combine 中間檔 Combine/unblind_prep_20261028/{impacts_<card>,gof,fitdiag}/（小檔）；log 同目錄 logs/
# 用法：bash unblind_prep_20261028.sh [--go] [steps]   steps 預設 "1a 1b 2 3"；NPROC（預設 5）、NTOYS（預設 500）
set -uo pipefail
GO=0; STEPS=()
for a in "$@"; do [ "$a" = "--go" ] && GO=1 || STEPS+=("$a"); done
[ ${#STEPS[@]} -gt 0 ] || STEPS=(1a 1b 2 3)
FFIT=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
C=$FFIT/Combine; W=$C/unblind_prep_20261028
PLOT=/eos/home-p/pelai/HZa/output_plots/unblind_prep_20261028
IMPACT_MASSES="${IMPACT_MASSES:-1 10 20 30}"
MASSES="${MASSES:-$(seq -s' ' 1 30)}"
NPROC="${NPROC:-5}"; NTOYS="${NTOYS:-500}"
PDFIDX=pdfindex_cat0_13p6TeV
has(){ [[ " ${STEPS[*]} " == *" $1 "* ]]; }
if [ "$GO" -eq 0 ]; then
  echo "DRY-RUN steps: ${STEPS[*]}"
  has 1a && echo "  1a impacts: masses $IMPACT_MASSES x cards xsec wilson -> $PLOT/1a_impacts"
  has 1b && echo "  1b GOF B-only saturated: masses $MASSES, $NTOYS toys each -> $PLOT/1b_gof_bonly"
  has 2  && echo "  2  B-only postfit distributions: masses $MASSES -> $PLOT/2_bonly_postfit"
  has 3  && echo "  3  limit plots (observed+expected, xsec and Wilson) -> $PLOT/3_limits"
  for m in $MASSES; do for k in xsec wilson; do [ -s $C/root_t2w_$k/${m}_Datacard_leptons.root ] || echo "  !! missing $C/root_t2w_$k/${m}_Datacard_leptons.root"; done; done
  exit 0
fi
mkdir -p $W/logs $PLOT
set +u; source /cvmfs/cms.cern.ch/cmsset_default.sh; cd $FFIT/.. && eval $(scramv1 runtime -sh); set -u
best_index(){  # best_index <rootfile>  -> envelope index saved by MultiDimFit --saveSpecifiedIndex
python3 - "$1" <<'PY'
import ROOT, sys
ROOT.gErrorIgnoreLevel = ROOT.kError
try:
    f = ROOT.TFile(sys.argv[1]); t = f.Get("limit"); t.GetEntry(0); print(int(getattr(t, "pdfindex_cat0_13p6TeV")))
except Exception:
    print(-1)
PY
}
export -f best_index; export C W PLOT PDFIDX NTOYS FFIT

# ---------- Step 1a: observed pulls & impacts ----------
# envelope：先用 S+B 擬合選出最佳函數，固定 pdfindex，並凍結其他函數的參數（否則它們會以假的 impact 出現在圖上）。
# r 的下限：r 太負時 S+B pdf 在訊號峰會變負、擬合失敗，r 的下側誤差找不到交點而回報到 rMin 的距離。
#   IMPACT_RMIN 逐點覆寫（格式 "mA:rMin ..."）；mA10 在 r = -0.022 處 pdf 變負，所以設 -0.02。
IMPACT_RMIN="${IMPACT_RMIN:-10:-0.02}"
inactive_pars(){  # <ws> <index>  -> 逗號分隔的「非選中函數」的浮動參數
python3 - "$1" "$2" <<'PY'
import ROOT, sys
ROOT.gErrorIgnoreLevel = ROOT.kError
w = ROOT.TFile(sys.argv[1]).Get("w"); x = w.var("CMS_hza_mass"); idx = int(sys.argv[2])
mp = w.pdf("shapeBkg_bkg_mass_cat0")
out = []
for i in range(mp.getNumPdfs()):
    if i == idx: continue
    out += [a.GetName() for a in mp.getPdf(i).getParameters(ROOT.RooArgSet(x)) if not a.isConstant()]
print(",".join(out))
PY
}
impacts_one(){  # <mA> <card>
  local m=$1 k=$2 ws=$C/root_t2w_$2/$1_Datacard_leptons.root mp rmin=-5 e; printf -v mp "%02d" $1
  for e in $IMPACT_RMIN; do [ "${e%%:*}" = "$m" ] && rmin=${e#*:}; done
  local wd=$W/impacts_$k/work_$m; rm -rf $wd; mkdir -p $wd; cd $wd
  combine -M MultiDimFit $ws -m 125.38 --setParameters MH=125.38 --freezeParameters MH --rMin $rmin --rMax 5 \
    --cminDefaultMinimizerStrategy 0 --saveSpecifiedIndex $PDFIDX -n _sbbest > /dev/null 2>&1
  local bi; bi=$(best_index higgsCombine_sbbest.MultiDimFit.mH125.38.root)
  [ "$bi" -ge 0 ] || { echo "!! mA$m $k: no S+B best index"; return 1; }
  local frz; frz=$(inactive_pars $ws $bi)
  echo "mA$m $k: S+B best envelope index $bi, rMin $rmin, frozen: $frz"
  # strategy 1：strategy 0 在個別 nuisance 會落進錯的極小值（mA10 xsec 的 lumi_13p6TeV_Correlated_2324：θ 掃到 ±4、r̂ 跳到 -0.004）
  local common="-m 125.38 --setParameters MH=125.38,$PDFIDX=$bi --freezeParameters MH,$PDFIDX,$frz --rMin $rmin --rMax 5 --robustFit 1 --cminDefaultMinimizerStrategy 1"
  combineTool.py -M Impacts -d $ws $common --doInitialFit && \
  # combineTool 從 workspace 列參數、不看 --freezeParameters，凍結的參數要另外 --exclude 才不會出現在圖上
  combineTool.py -M Impacts -d $ws $common --exclude MH,$frz --doFits --parallel 2 && \
  combineTool.py -M Impacts -d $ws $common --exclude MH,$frz -o $PLOT/1a_impacts/mA${mp}_${k}_impacts.json && \
  plotImpacts.py -i $PLOT/1a_impacts/mA${mp}_${k}_impacts.json -o $PLOT/1a_impacts/mA${mp}_${k}_impacts --cms-label Preliminary || return 1
  # 擬合失敗的指紋：受約束的 nuisance 的 ±1σ 交點跑到 |θ| > 3（robustFit 沒找到交點時回報掃描邊界）
  python3 -c "
import json,sys; d=json.load(open(sys.argv[1]))
bad=[p['name'] for p in d['params'] if p.get('type')=='Gaussian' and max(abs(v) for v in p['fit'])>3]
print('!! mA$m $k: suspicious impact fits:', ','.join(bad)) if bad else print('mA$m $k: impact fits within |theta|<3')" $PLOT/1a_impacts/mA${mp}_${k}_impacts.json
  cd $W; rm -rf $wd
}
export -f impacts_one inactive_pars; export IMPACT_RMIN
if has 1a; then
  mkdir -p $PLOT/1a_impacts
  echo "[$(date '+%F %T')] 1a impacts: $IMPACT_MASSES"
  for m in $IMPACT_MASSES; do echo "$m xsec"; echo "$m wilson"; done \
    | xargs -P$(( NPROC > 2 ? NPROC / 2 : 1 )) -L1 bash -c 'impacts_one $0 $1 > $W/logs/impacts_$1_$0.log 2>&1 || echo "!! impacts $1 mA$0 failed"'
  ls $PLOT/1a_impacts/*.pdf 2>/dev/null | wc -l | xargs echo "   impact plots:"
fi

# ---------- Step 1b: background-only GOF ----------
gof_one(){  # <mA>
  local m=$1 ws=$C/root_t2w_xsec/$1_Datacard_leptons.root d=$W/gof
  cd $d
  combine -M MultiDimFit $ws -m 125.38 --setParameters MH=125.38,r=0 --freezeParameters MH,r \
    --cminDefaultMinimizerStrategy 0 --saveSpecifiedIndex $PDFIDX -n ${m}_bonlybest > /dev/null 2>&1
  local bi; bi=$(best_index higgsCombine${m}_bonlybest.MultiDimFit.mH125.38.root)
  [ "$bi" -ge 0 ] || { echo "!! mA$m: no B-only best index"; return 1; }
  echo "mA$m B-only best envelope index $bi"
  combine -M GoodnessOfFit $ws --algo saturated -m 125.38 --fixedSignalStrength=0 \
    --setParameters MH=125.38,$PDFIDX=$bi --freezeParameters MH,$PDFIDX -n ${m}_obs || return 1
  combine -M GoodnessOfFit $ws --algo saturated -m 125.38 --fixedSignalStrength=0 --toysFrequentist \
    --setParameters MH=125.38,$PDFIDX=$bi --freezeParameters MH,$PDFIDX -t $NTOYS -s 12345 -n ${m}_toys || return 1
}
export -f gof_one
if has 1b; then
  mkdir -p $W/gof $PLOT/1b_gof_bonly
  echo "[$(date '+%F %T')] 1b GOF (background-only): $MASSES"
  for m in $MASSES; do echo $m; done | xargs -P$NPROC -I{} bash -c 'gof_one {} > $W/logs/gof_{}.log 2>&1 || echo "!! GOF mA{} failed"'
  ( GOF_ROOTS=$W/gof GOF_OUT=$PLOT/1b_gof_bonly GOF_MASSES="$MASSES" GOF_YTITLE="GOF p-value (saturated, B-only)" python3 $FFIT/Plots/plot_gof_unblind.py ) > $W/logs/gof_plot.log 2>&1 \
    || echo "!! GOF plotting failed (logs/gof_plot.log)"
  tail -3 $W/logs/gof_plot.log
fi

# ---------- Step 2: B-only postfit distributions ----------
fitdiag_one(){  # <mA>
  local m=$1 ws=$C/root_t2w_xsec/$1_Datacard_leptons.root d=$W/fitdiag mp; printf -v mp "%02d" $1
  cd $d
  combine -M FitDiagnostics $ws -m 125.38 --setParameters MH=125.38 --freezeParameters MH --rMin -3 --rMax 3 \
    --cminDefaultMinimizerStrategy 0 -n ${m} > $W/logs/fitdiag_$m.combine.log 2>&1
  python3 - fitDiagnostics${m}.root <<'PY' || return 1
import sys, ROOT
import math
f = ROOT.TFile.Open(sys.argv[1]); fb = f.Get("fit_b") if f else None
# with the RooMultiPdf envelope Hesse cannot be made positive definite, so status != 0 is expected;
# require a fit result with finite NLL and floating parameters, and log its status
ok = bool(fb) and math.isfinite(fb.minNll()) and fb.floatParsFinal().getSize() > 0
print("fit_b status %s covQual %s minNll %s" % ((fb.status(), fb.covQual(), fb.minNll()) if fb else ("missing",) * 3))
sys.exit(0 if ok else 1)
PY
  python3 $FFIT/Plots/plot_bonly_postfit.py $m $ws fitDiagnostics${m}.root $PLOT/2_bonly_postfit/mA${mp}_bonly_postfit.pdf
}
export -f fitdiag_one
if has 2; then
  mkdir -p $W/fitdiag $PLOT/2_bonly_postfit
  echo "[$(date '+%F %T')] 2 B-only postfit distributions: $MASSES"
  for m in $MASSES; do echo $m; done | xargs -P$NPROC -I{} bash -c 'fitdiag_one {} > $W/logs/fitdiag_{}.log 2>&1 || echo "!! B-only fit/plot mA{} failed (logs/fitdiag_{}.log)"'
  ls $PLOT/2_bonly_postfit/*.pdf 2>/dev/null | wc -l | xargs echo "   B-only postfit plots:"
fi

# ---------- Step 3: limits ----------
if has 3; then
  mkdir -p $PLOT/3_limits
  echo "[$(date '+%F %T')] 3 limit plots"
  ( cd $FFIT/Plots && python3 makeLimitsPlot.py --outdir $PLOT/3_limits --assume-xs 100 --higgs-xs 59703.914 --lumi 172.13 --formats pdf,png \
      --masses $(seq -s, 1 30) --only xs,br,wilson,compare \
      --results-dir $C/output_combine_results_observed --results-dir-wilson $C/output_combine_results_observed_wilson --tag-suffix _observed ) \
    > $W/logs/limits_plot.log 2>&1 || echo "!! limit plots failed (logs/limits_plot.log)"
  ls $PLOT/3_limits/*.pdf 2>/dev/null | wc -l | xargs echo "   limit plots:"
fi
echo "[$(date '+%F %T')] UNBLIND PREP DONE"
