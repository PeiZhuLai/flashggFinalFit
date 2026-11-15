# 對每個 mA，用 B-only 擬合（FitDiagnostics fit_b）算三種 GOF 統計量並按 m_llgg 區間拆開：
#   saturated（combine 用的）、Neyman chi2（fTest 用的：RooPlot chiSquare，誤差取 data、空 bin 跳過）、Pearson chi2
# 用法：python3 gof_stat_breakdown.py <mA> ...
import sys, math, ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
C = "/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine"
edges = [95, 100, 110, 120, 130, 140, 160, 180.01]
for m in sys.argv[1:]:
    w = ROOT.TFile(f"{C}/root_t2w_xsec/{m}_Datacard_leptons.root").Get("w")
    fd = ROOT.TFile(f"{C}/unblind_prep_20261028/fitdiag/fitDiagnostics{m}.root")
    fit = fd.Get("fit_b"); x = w.var("CMS_hza_mass"); b = w.pdf("pdf_bincat0_bonly_nuis"); cat = w.cat("pdfindex_cat0_13p6TeV")
    w.allVars().assign(fit.floatParsFinal()); cat.setIndex(fit.constPars().find("pdfindex_cat0_13p6TeV").getIndex())
    data = w.data("data_obs"); lo, hi = x.getMin(), x.getMax(); nb = x.getBins()
    h = ROOT.TH1D("h", "", nb, lo, hi); data.fillHistogram(h, ROOT.RooArgList(x))
    N = b.expectedEvents(ROOT.RooArgSet(x)); obs = ROOT.RooArgSet(x)
    tot = {"sat": 0, "ney": 0, "pea": 0}; reg = {}
    for i in range(1, nb + 1):
        x.setRange("bb", h.GetBinLowEdge(i), h.GetBinLowEdge(i + 1))
        f = N * b.createIntegral(obs, ROOT.RooFit.NormSet(obs), ROOT.RooFit.Range("bb")).getVal()
        d = h.GetBinContent(i)
        s = 2 * (f - d + (d * math.log(d / f) if d > 0 else 0)); ne = (d - f) ** 2 / d if d > 0 else 0; pe = (d - f) ** 2 / f
        k = next(j for j in range(len(edges) - 1) if edges[j] <= h.GetBinCenter(i) < edges[j + 1])
        r = reg.setdefault(k, [0, 0, 0, 0]); r[0] += s; r[1] += ne; r[2] += pe; r[3] += 1
        tot["sat"] += s; tot["ney"] += ne; tot["pea"] += pe
    print(f"mA{m}: bins {nb} ({lo:.0f}-{hi:.0f}), N {N:.0f}, index {cat.getIndex()}  saturated {tot['sat']:.1f}  Neyman {tot['ney']:.1f}  Pearson {tot['pea']:.1f}")
    for k in sorted(reg):
        r = reg[k]; print(f"    {edges[k]:>5.0f}-{min(edges[k+1],180):<4.0f} nbin {r[3]:2d}  sat {r[0]:6.1f}  ney {r[1]:6.1f}  pea {r[2]:6.1f}")
