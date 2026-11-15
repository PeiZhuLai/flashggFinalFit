# unblind step 1b（B-only saturated GOF）的紀錄表：每個 mA 的 B-only 選中函數、p 值（1 GeV bin，500 toys）、
# saturated 統計量依 m_llgg 區間的拆解（用 FitDiagnostics fit_b），以及 mA1/15/28 的 5 GeV bin 複核。
# 輸出 markdown（不放 AN／docdir：含 data 擬合結果）。
# 用法：python3 make_gof_summary.py <out.md>
import sys, math, re, glob, ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
C = "/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine"
W = f"{C}/unblind_prep_20261028"
BIAS = "/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/studies/data_cde_repro_20261025/logs_bkgrefit/bias_compare.txt"
edges = [95, 110, 120, 130, 180.01]
pval = {int(m): float(p) for m, p in re.findall(r"\[gof\] mA(\d+): t_obs=\S+\s+p=(\S+)", open(f"{W}/logs/gof_plot.log").read())}
tobs = {int(m): float(t) for m, t in re.findall(r"\[gof\] mA(\d+): t_obs=(\S+)", open(f"{W}/logs/gof_plot.log").read())}
rb = {int(m): (float(t), float(p)) for m, t, p in re.findall(r"mA(\d+) 5GeV bins: t_obs=(\S+) p=(\S+)", open(f"{W}/gof_check/rebin_gof.txt").read())}
bias = {}
for l in open(BIAS):
    m = re.match(r"\s*mA(\d+)\s+(.*)", l)
    if m: bias[int(m.group(1))] = max(abs(float(v)) for v in re.findall(r":([+-]\d\.\d+)\(", m.group(2)))
rows = []
for m in range(1, 31):
    w = ROOT.TFile(f"{C}/root_t2w_xsec/{m}_Datacard_leptons.root").Get("w")
    fd = ROOT.TFile(f"{W}/fitdiag/fitDiagnostics{m}.root"); fit = fd.Get("fit_b")
    x = w.var("CMS_hza_mass"); b = w.pdf("pdf_bincat0_bonly_nuis"); cat = w.cat("pdfindex_cat0_13p6TeV")
    w.allVars().assign(fit.floatParsFinal()); idx = fit.constPars().find("pdfindex_cat0_13p6TeV").getIndex(); cat.setIndex(idx)
    fname = w.pdf("shapeBkg_bkg_mass_cat0").getPdf(idx).GetName()
    data = w.data("data_obs"); lo, hi, nb = x.getMin(), x.getMax(), x.getBins()
    h = ROOT.TH1D(f"h{m}", "", nb, lo, hi); data.fillHistogram(h, ROOT.RooArgList(x))
    obs = ROOT.RooArgSet(x); N = b.expectedEvents(obs); reg = [0.0] * (len(edges) - 1)
    for i in range(1, nb + 1):
        x.setRange("bb", h.GetBinLowEdge(i), h.GetBinLowEdge(i + 1))
        f = N * b.createIntegral(obs, ROOT.RooFit.NormSet(obs), ROOT.RooFit.Range("bb")).getVal(); d = h.GetBinContent(i)
        s = 2 * (f - d + (d * math.log(d / f) if d > 0 else 0))
        reg[next(j for j in range(len(edges) - 1) if edges[j] <= h.GetBinCenter(i) < edges[j + 1])] += s
    rows.append((m, fname, int(data.sumEntries()), nb, tobs[m], pval[m], reg, rb.get(m), bias.get(m)))
out = open(sys.argv[1], "w")
out.write("# HZa resolved：B-only saturated GOF（unblind step 1b）\n\n")
out.write("- 設定：r = 0、MH 125.38、pdfindex 固定在 B-only 擬合選中的函數；toys 500 個，`--toysFrequentist`。\n")
out.write("- 拆解欄：saturated 統計量 2Σ[f − d + d ln(d/f)] 依 m_llγγ 區間加總（用 FitDiagnostics fit_b 的參數，與 combine 的 t_obs 差數個單位）。\n")
out.write("- 5 GeV 欄：只對 1 GeV 下 p < 0.05 的點重做；data_obs 一起重建成 5 GeV bin。\n")
out.write("- bias 欄：同一輪 bias 研究（2024 C/D/E 換 data 後）envelope 各函數的 |median pull| 最大值。\n\n")
out.write("| mA | 函數 | 事件 | bin | t_obs | p (1 GeV) | 95–110 | 110–120 | 120–130 | 130–180 | p (5 GeV) | max abs bias |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n")
for m, fn, n, nb, t, p, reg, r5, bs in rows:
    flag = " **" if p < 0.05 else ""
    out.write(f"| {m}{flag} | {fn} | {n} | {nb} | {t:.1f} | {p:.3f} | " + " | ".join(f"{v:.1f}" for v in reg)
              + f" | {('%.3f' % r5[1]) if r5 else '–'} | {('%.3f' % bs) if bs is not None else '–'} |\n")
out.write("\n（mA1 的擬合範圍從 100 GeV 開始，95–110 欄只含 100–110。）\n")
out.close(); print("wrote", sys.argv[1])
