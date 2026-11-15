#!/usr/bin/env bash
# =============================================================================
# run_sig_chain.sh — photon ID（自產 Z->ee）SF 與 muon SF 誤差更新後的 signal 下游：apply_bdt_sig → 效率 JSON → Tree2WS(sig) → signal fit
# =============================================================================
# 為什麼：signal parquet 重產、BDT 評分（run3_bdt_scored_fsrfix/mA_M*）重做後，limit 用的 signal 模型
# 與效率要跟著重做。bkg／data 不動（envelope、bias 不受影響）。
# 刻意不做的：
#   * fTest：沿用既有高斯數（outdir_*/fTest/json），只改權重時不讓模型結構跟著變；
#   * 1_runPlot.sh：會覆寫工作點；只單獨跑 signal_eff_sumw.py；
#   * RunPlotter 的 mAs_lowMA（0p1–0p9 是 HZa_merged 的產物）：用清空 mAs_lowMA 的副本跑。
# 舊產物：root_MVAcut/sig → sig_prephidzee2_20261031（eos mv，含 ws_Tree2WS）；Signal/outdir_{ele,mu} → *_prephidzee2_20261031（cp -a）；
#         Plot/output/sigEfficiencyVmA_*_quadratic_interp_ma_points.json → *.bak_prephidzee2_20261031
# log ：shellScripts/phidzee2_20261031/logs/<step>.log；每步完成寫 logs/<step>.done
# 用法：bash run_sig_chain.sh [--go] [--from STEP]   STEP ∈ apply effjson tree2ws sigfit
set -o pipefail
GO=0; FROM=apply
while [ $# -gt 0 ]; do case "$1" in --go) GO=1;; --from) FROM="$2"; shift;; esac; shift; done
FF=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
HZA=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna
D=$FF/shellScripts/phidzee2_20261031; L=$D/logs; mkdir -p "$L"
EOSU=/eos/user/p/pelai/HZa/root_MVAcut
order=(apply effjson tree2ws sigfit); run=0
want() { [ "$1" = "$FROM" ] && run=1; [ "$run" -eq 1 ]; }
cmsenv_() { source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1; cd "$FF/.." && eval "$(scramv1 runtime -sh)"; cd "$FF"; }
step() { echo "[$(date '+%F %T')] === $1"; }
die() { echo "[$(date '+%F %T')] !! $*"; exit 1; }

if [ "$GO" -eq 0 ]; then
  echo "DRY-RUN from=$FROM"
  echo " apply  : eos mv $EOSU/sig -> sig_prephidzee2_20261031; run_apply_bdt_sig_6jobs.sh; expect 70 output_<era>.root"
  echo " effjson: backup + python signal_eff_sumw.py (higgs-alp-ana)"
  echo " tree2ws: TREE2WS_PART=sig run_tree2ws.sh; expect 140 ws files"
  echo " sigfit : cp -a Signal/outdir_{ele,mu}; sig_sys 2,3,4(mAs_lowMA=()),5"
  exit 0
fi

if want apply; then
  step apply
  if [ ! -e /eos/home-p/pelai/HZa/root_MVAcut/sig_prephidzee2_20261031 ]; then
    eos root://eosuser.cern.ch mv "$EOSU/sig" "$EOSU/sig_prephidzee2_20261031" || die "eos mv sig"
  fi
  mkdir -p /eos/home-p/pelai/HZa/root_MVAcut/sig
  ( cmsenv_; bash "$FF/shellScripts/mva/run_apply_bdt_sig_6jobs.sh" ) > "$L/apply.log" 2>&1 || die "apply_bdt_sig failed (see $L/apply.log)"
  # FUSE 對新檔名有負向快取（5-6+ 分鐘），先等掛載點與伺服器一致再數（10-30 第一次跑 66/70 誤判停下）
  ( source "$HZA/Parquet2Rootfile/eos_fresh.sh"; eos_mount_sync /eos/home-p/pelai/HZa/root_MVAcut/sig ) || die "apply: mount not in sync with EOS"
  n=$(ls /eos/home-p/pelai/HZa/root_MVAcut/sig/mA_M*/output_*.root 2>/dev/null | wc -l)
  [ "$n" -eq 70 ] || die "apply: expected 70 output_<era>.root, found $n"
  touch "$L/apply.done"
fi

if want effjson; then
  step effjson
  for f in "$HZA"/Plot/output/sigEfficiencyVmA_*_byYear_5years_quadratic_interp_ma_points.json; do
    [ -e "$f.bak_prephidzee2_20261031" ] || cp -p "$f" "$f.bak_prephidzee2_20261031"
  done
  ( cd "$HZA/Plot" && /eos/home-p/pelai/App/Conda/.conda/envs/higgs-alp-ana/bin/python scripts/signal_eff_sumw.py ) > "$L/effjson.log" 2>&1 || die "signal_eff_sumw failed"
  for f in "$HZA"/Plot/output/sigEfficiencyVmA_*_byYear_5years_quadratic_interp_ma_points.json; do
    [ "$f" -nt "$L/apply.done" ] || die "effjson not rewritten: $f"
  done
  touch "$L/effjson.done"
fi

if want tree2ws; then
  step tree2ws
  ( cmsenv_; cd "$FF/Trees2WS" && TREE2WS_PART=sig bash run_tree2ws.sh ) > "$L/tree2ws.log" 2>&1 || die "tree2ws failed"
  ( source "$HZA/Parquet2Rootfile/eos_fresh.sh"; eos_mount_sync /eos/home-p/pelai/HZa/root_MVAcut/sig ) || die "tree2ws: mount not in sync with EOS"
  n=$(ls /eos/home-p/pelai/HZa/root_MVAcut/sig/mA_M*/ws_Tree2WS/ws_*.root 2>/dev/null | wc -l)
  [ "$n" -ge 140 ] || die "tree2ws: expected >=140 ws files, found $n"
  touch "$L/tree2ws.done"
fi

if want sigfit; then
  step sigfit
  for ch in ele mu; do
    [ -e "$FF/Signal/outdir_${ch}_prephidzee2_20261031" ] || cp -a "$FF/Signal/outdir_${ch}" "$FF/Signal/outdir_${ch}_prephidzee2_20261031" || die "backup outdir_$ch"
  done
  sed 's/^mAs_lowMA=(.*/mAs_lowMA=()/' "$FF/shellScripts/sig_sys/4_runjob_sig_RunPlotter.sh" > "$D/4_runjob_sig_RunPlotter_nolowMA.sh"
  grep -q '^mAs_lowMA=()' "$D/4_runjob_sig_RunPlotter_nolowMA.sh" || die "RunPlotter copy without lowMA failed"
  ( cmsenv_
    bash "$FF/shellScripts/sig_sys/2_runjob_sig_calcPhotonSyst.sh" > "$L/sig2_calcPhotonSyst.log" 2>&1 || exit 2
    bash "$FF/shellScripts/sig_sys/3_runjob_sig_signalFit.sh"      > "$L/sig3_signalFit.log" 2>&1 || exit 3
    bash "$D/4_runjob_sig_RunPlotter_nolowMA.sh"                   > "$L/sig4_RunPlotter.log" 2>&1 || exit 4
    bash "$FF/shellScripts/sig_sys/5_runjob_sig_plotEffSigma.sh"   > "$L/sig5_plotEffSigma.log" 2>&1 || exit 5
  ) || die "signal fit chain failed at step $?"
  touch "$L/sigfit.done"
fi
echo "[$(date '+%F %T')] CHAIN DONE"
