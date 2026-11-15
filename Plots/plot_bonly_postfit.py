#!/usr/bin/env python3
# Unblinding step 2: observed m_llgg distribution against the BACKGROUND-ONLY fit (FitDiagnostics fit_b), for one mA.
# The S+B model plot (plot_splusb_model.py) draws the background component of the S+B fit, which is not the
# background-only scenario; this one loads the combine workspace, applies the fit_b parameters and its discrete
# background index, and draws the B-only pdf as a smooth curve with the data, plus a (data - fit) residual pad.
# No prefit curve: the stored background parameters already come from the fit to the data, so it overlaps the fit.
# Usage:
#   plot_bonly_postfit.py <mA> <workspace.root> <fitDiagnostics.root> <out.pdf>
#   (also writes <out>.png; luminosity read from the HZgamma constants.py, 2022preEE..2024)
import sys, ROOT, ast, re
ROOT.gROOT.SetBatch(True); ROOT.gStyle.SetOptStat(0)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
RF = ROOT.RooFit

mA, wsfile, infile, outpdf = sys.argv[1:5]
# only the LUMI dict is read (the whole file does not import under every python)
_src = open("/afs/cern.ch/work/p/pelai/HZgamma/higgsdna-hzg-run3/higgs_dna/metaconditions/corrections/constants.py").read()
L = ast.literal_eval(re.search(r"^LUMI\s*=\s*(\{.*?\n\})", _src, re.S | re.M).group(1))
lumi = sum(L[e] for e in ("2022preEE", "2022postEE", "2023preBPix", "2023postBPix", "2024"))

wf = ROOT.TFile.Open(wsfile); w = wf.Get("w")
x = w.var("CMS_hza_mass"); data = w.data("data_obs"); b = w.pdf("pdf_bincat0_bonly_nuis")
cat = w.cat("pdfindex_cat0_13p6TeV")
if not (x and data and b):
    sys.exit(f"[ERROR] missing observable/data/B-only pdf in {wsfile}")
obs = ROOT.RooArgSet(x)

# prefit (a-priori) background: workspace as stored
snap_idx = cat.getIndex() if cat else None
Nb_pre = b.expectedEvents(obs)

ff = ROOT.TFile.Open(infile); fit = ff.Get("fit_b")
if not fit:
    sys.exit(f"[ERROR] fit_b not in {infile}")

xlo, xhi = x.getMin(), x.getMax(); nbin = int(round(xhi - xlo))
frame = x.frame(RF.Range(xlo, xhi), RF.Bins(nbin)); frame.SetTitle("")

w.allVars().assign(fit.floatParsFinal())
idxpar = fit.constPars().find("pdfindex_cat0_13p6TeV")
if idxpar and cat:
    cat.setIndex(idxpar.getIndex())
Nb = b.expectedEvents(obs)
b.plotOn(frame, RF.Normalization(Nb, ROOT.RooAbsReal.NumEvent),
         RF.LineColor(ROOT.kAzure + 2), RF.LineWidth(3), RF.Name("bfit"))
data.plotOn(frame, RF.Binning(nbin), RF.Name("dh"), RF.MarkerStyle(20), RF.MarkerSize(0.9), RF.LineColor(ROOT.kBlack))
dh = frame.getHist("dh")
resid = frame.residHist("dh", "bfit")                   # data - B-only fit, per bin

ymax = max(dh.GetPointY(i) + dh.GetErrorYhigh(i) for i in range(dh.GetN()))
frame.SetMaximum(ymax * 1.45); frame.SetMinimum(0.0)

c = ROOT.TCanvas("c", "", 800, 800)
p1 = ROOT.TPad("p1", "", 0, 0.30, 1, 1); p1.SetBottomMargin(0.02); p1.SetLeftMargin(0.14); p1.SetRightMargin(0.05); p1.SetTopMargin(0.08)
p2 = ROOT.TPad("p2", "", 0, 0, 1, 0.30); p2.SetTopMargin(0.03); p2.SetBottomMargin(0.36); p2.SetLeftMargin(0.14); p2.SetRightMargin(0.05)
p1.Draw(); p2.Draw()

p1.cd()
frame.GetXaxis().SetLabelSize(0)
frame.GetYaxis().SetTitle("Events / 1 GeV"); frame.GetYaxis().SetTitleSize(0.055); frame.GetYaxis().SetLabelSize(0.050)
frame.GetYaxis().SetTitleOffset(1.2)
frame.Draw()
leg = ROOT.TLegend(0.55, 0.70, 0.93, 0.88); leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(42); leg.SetTextSize(0.045)
leg.AddEntry(dh, "Data", "PE")
leg.AddEntry(frame.getCurve("bfit"), "Background-only fit", "L")
leg.Draw()
lat = ROOT.TLatex(); lat.SetNDC(); lat.SetTextFont(42)
lat.SetTextSize(0.055); lat.SetTextAlign(11); lat.DrawLatex(0.14, 0.935, "#bf{CMS} #it{Preliminary}")
lat.SetTextSize(0.048); lat.SetTextAlign(31); lat.DrawLatex(0.95, 0.935, "%.2f fb^{-1} (13.6 TeV)" % lumi)
lat.SetTextSize(0.050); lat.SetTextAlign(11); lat.DrawLatex(0.19, 0.84, "m_{a} = %s GeV" % mA)

p2.cd()
f2 = x.frame(RF.Range(xlo, xhi)); f2.SetTitle("")
f2.addPlotable(resid, "P")
f2.GetXaxis().SetTitle("m_{ll#gamma#gamma} (GeV)"); f2.GetXaxis().SetTitleSize(0.055 / 0.30 * 0.70); f2.GetXaxis().SetLabelSize(0.050 / 0.30 * 0.70)
f2.GetYaxis().SetTitle("Data - fit"); f2.GetYaxis().SetTitleSize(0.055 / 0.30 * 0.70); f2.GetYaxis().SetLabelSize(0.050 / 0.30 * 0.70)
f2.GetYaxis().SetTitleOffset(0.5); f2.GetYaxis().SetNdivisions(505)
f2.Draw()
line = ROOT.TLine(xlo, 0, xhi, 0); line.SetLineColor(ROOT.kAzure + 2); line.SetLineWidth(2); line.Draw()

c.SaveAs(outpdf); c.SaveAs(outpdf.replace(".pdf", ".png"))
print(f"[plot] {outpdf}  B-only fit: N={Nb:.1f} (prefit {Nb_pre:.1f}), data {data.sumEntries():.0f}, bkg index {cat.getIndex() if cat else 'NA'}")
