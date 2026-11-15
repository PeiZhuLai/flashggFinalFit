#!/bin/bash
# 診斷：B-only saturated GOF 的低 p 值（mA1 0.026、mA15 0.012、mA28 0.002，1 GeV bin）是否來自細分 bin。
# 把 workspace 的 CMS_hza_mass 改成 5 GeV bin（95-180 → 17 bin；mA1 100-180 → 16 bin）另存一份，GOF 設定與 unblind_prep_20261028.sh 相同。
# 輸入：Combine/root_t2w_xsec/<m>_Datacard_leptons.root（唯讀）；輸出：本目錄 ws_5GeV_<m>.root、higgsCombine*、rebin_gof.txt
set -uo pipefail
G=$(cd "$(dirname "$0")" && pwd); C=$G/../..
set +u; source /cvmfs/cms.cern.ch/cmsset_default.sh; cd $C/../.. && eval $(scramv1 runtime -sh); set -u; cd $G
PDFIDX=pdfindex_cat0_13p6TeV; NTOYS=${NTOYS:-500}
one(){ m=$1
  python3 - $C/root_t2w_xsec/${m}_Datacard_leptons.root ws_5GeV_$m.root <<'PY'
import ROOT, sys
ROOT.gErrorIgnoreLevel = ROOT.kError
f = ROOT.TFile(sys.argv[1]); w = f.Get("w"); x = w.var("CMS_hza_mass")
x.setBins(int(round((x.getMax() - x.getMin()) / 5.0)))
# data_obs 是 1 GeV 的 RooDataHist，不跟著 x.setBins 變；另建 5 GeV 的版本取代（舊的改名保留）
d = w.data("data_obs"); n0 = d.sumEntries()
dh = ROOT.RooDataHist("data_obs", "", ROOT.RooArgSet(x, w.cat("CMS_channel")), d)   # 保留 combine 的 channel 類別
d.SetName("data_obs_1GeV"); w.Import(dh)
assert abs(w.data("data_obs").sumEntries() - n0) < 1e-6 and w.data("data_obs").numEntries() == x.getBins(), "rebin failed"
print("data_obs:", w.data("data_obs").numEntries(), "bins,", n0, "events")
w.writeToFile(sys.argv[2])
PY
  ws=ws_5GeV_$m.root
  combine -M MultiDimFit $ws -m 125.38 --setParameters MH=125.38,r=0 --freezeParameters MH,r --cminDefaultMinimizerStrategy 0 --saveSpecifiedIndex $PDFIDX -n ${m}_rb_best > /dev/null 2>&1
  bi=$(python3 -c "import ROOT;f=ROOT.TFile('higgsCombine${m}_rb_best.MultiDimFit.mH125.38.root');t=f.Get('limit');t.GetEntry(0);print(int(t.$PDFIDX))")
  combine -M GoodnessOfFit $ws --algo saturated -m 125.38 --fixedSignalStrength=0 --setParameters MH=125.38,$PDFIDX=$bi --freezeParameters MH,$PDFIDX -n ${m}_rb_obs > log_rb_$m.txt 2>&1
  combine -M GoodnessOfFit $ws --algo saturated -m 125.38 --fixedSignalStrength=0 --toysFrequentist --setParameters MH=125.38,$PDFIDX=$bi --freezeParameters MH,$PDFIDX -t $NTOYS -s 12345 -n ${m}_rb_toys >> log_rb_$m.txt 2>&1
  python3 - $m <<'PY'
import ROOT, sys
m = sys.argv[1]
def vals(fn):
    f = ROOT.TFile(fn); t = f.Get("limit"); return [e.limit for e in t]
o = vals(f"higgsCombine{m}_rb_obs.GoodnessOfFit.mH125.38.root")[0]
ts = vals(f"higgsCombine{m}_rb_toys.GoodnessOfFit.mH125.38.12345.root")
print(f"mA{m} 5GeV bins: t_obs={o:.1f} p={sum(t >= o for t in ts) / len(ts):.3f} ({len(ts)} toys, median {sorted(ts)[len(ts)//2]:.1f})")
PY
}
for m in ${MASSES:-1 15 28}; do one $m & done; wait
