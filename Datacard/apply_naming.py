#!/usr/bin/env python3
"""Apply the nuisance naming to a datacard text: naming/rename_dict.yml (one-to-one) and naming/split_dict.yml (one
nuisance split by process into several). A split line whose columns are all "-" is dropped (e.g. the muon trigger
nuisance where it is below the pruning threshold). Card text only: the signal-workspace variables of the param
nuisances keep their names unless --signal-ws-dir points the signal shapes to workspaces renamed with rename_ws.py.
Input : <in.txt>, naming/rename_dict.yml, naming/split_dict.yml
Output: <out.txt>
Usage : apply_naming.py <in.txt> <out.txt> [--relative-shapes] [--signal-ws-dir <dir> | --signal-ws-sibling <name>] [--no-split] [--drop-unwired-params]
        --relative-shapes : shapes paths relative to the output directory (CombineHarvester joins the card directory
                            to the shapes paths)
        --signal-ws-dir   : signal shapes (process ggH_*) read from <dir>/<same file name> (renamed workspaces)
        --no-split        : leave naming/split_dict.yml out (pure renaming, for the equivalence test)
        --signal-ws-sibling <name> : signal shapes (process ggH_*) read from the directory <name> next to the one in the
                            card (.../signalFit/output/x.root -> .../signalFit/<name>/x.root), for per-channel directories
        --drop-unwired-params : drop a signal-shape param (CMS_hza_nuisance_<X>) when none of the signal workspaces of
                            the card holds a coefficient const_*_{mean,sigma,rate}_<X>; finalModel.py attaches a
                            coefficient only above |mean| 5e-5, sigma 1e-4, rate 5e-4, so such a param acts on nothing"""
import os, re, sys, yaml
H = os.path.dirname(os.path.abspath(__file__))
ren = yaml.safe_load(open(os.path.join(H, 'naming', 'rename_dict.yml')))
split = yaml.safe_load(open(os.path.join(H, 'naming', 'split_dict.yml')))
TYPES = ('lnN', 'shape', 'param', 'shapeN', 'shape?', 'lnU', 'gmN')
src, dst = sys.argv[1], sys.argv[2]; rel = '--relative-shapes' in sys.argv
sigdir = sys.argv[sys.argv.index('--signal-ws-dir') + 1] if '--signal-ws-dir' in sys.argv else None
if '--no-split' in sys.argv: split = {}
sib = sys.argv[sys.argv.index('--signal-ws-sibling') + 1] if '--signal-ws-sibling' in sys.argv else None
dropped = []
def wired_suffixes(lines):
    """Suffixes X of the coefficients const_*_{mean,sigma,rate}_X in the signal workspaces of the card."""
    import ROOT
    ROOT.gROOT.SetBatch(True); out = set()
    for l in lines:
        f = l.split()
        if not (f and f[0] == 'shapes' and f[1].startswith('ggH_')): continue
        ws_name = f[4].split(':')[0]; tf = ROOT.TFile.Open(f[3]); w = tf.Get(ws_name)
        for a in w.components():
            n = a.GetName()
            for k in ('_mean_', '_sigma_', '_rate_'):
                if n.startswith('const_') and k in n: out.add(n.split(k, 1)[1])
        tf.Close()
    return out
lines = open(src).read().split('\n'); procs = None; out = []
wired = wired_suffixes(lines) if '--drop-unwired-params' in sys.argv else None
for l in lines:
    f = l.split()
    if f and f[0] == 'process' and procs is None and not all(re.fullmatch(r'-?\d+', x) for x in f[1:]):
        procs = f[1:]
    if sigdir and f and f[0] == 'shapes' and f[1].startswith('ggH_'):
        l = l.replace(f[3], os.path.join(sigdir, os.path.basename(f[3])), 1); f = l.split()
    if sib and f and f[0] == 'shapes' and f[1].startswith('ggH_'):
        newp = os.path.join(os.path.dirname(os.path.dirname(f[3])), sib, os.path.basename(f[3]))
        assert os.path.isfile(newp), 'missing renamed signal workspace %s' % newp
        l = l.replace(f[3], newp, 1); f = l.split()
    if rel and f and f[0] == 'shapes' and f[3].startswith('/'):
        l = l.replace(f[3], os.path.relpath(f[3], os.path.dirname(os.path.abspath(dst))), 1)
    if len(f) > 1 and f[1] in TYPES and f[0] in split:
        assert procs and len(f) == 2 + len(procs), 'column count mismatch for %s' % f[0]
        for rx, new in split[f[0]].items():
            cols = [v if re.fullmatch(rx, p) else '-' for p, v in zip(procs, f[2:])]
            if all(c == '-' for c in cols): continue
            out.append('%-51s %-13s ' % (new, f[1]) + ' '.join('%-15s' % c for c in cols))
        continue
    if wired is not None and len(f) > 1 and f[1] == 'param' and f[0].startswith('CMS_hza_nuisance_') \
       and f[0][len('CMS_hza_nuisance_'):] not in wired:
        dropped.append(f[0]); continue
    if len(f) > 1 and f[1] in TYPES and f[0] in ren:
        l = re.sub(r'^\s*' + re.escape(f[0]) + r'(?=\s)', ren[f[0]], l, count=1)
    out.append(l)
# column alignment of the table rows (whitespace only; align_text raises if any token would change)
sys.path.insert(0, H)
from align_datacard import align_text
open(dst, 'w').write(align_text('\n'.join(out)))
if dropped: print('apply_naming: dropped unwired params %s' % ', '.join(dropped))
