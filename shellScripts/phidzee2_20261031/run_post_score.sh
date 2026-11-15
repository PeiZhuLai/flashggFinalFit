#!/usr/bin/env bash
# =============================================================================
# run_post_score.sh — signal 評分（p2root cluster）完成後自動接：對帳 → run_sig_chain.sh → run_limit_chain.sh
# =============================================================================
# 為什麼：使用者 10-30「跑完直接接 pipeline」。評分 job 跑數小時，用 systemd-run --user 掛著，不靠 session 存活。
# 對帳（任何一項不過就停，寫 logs/post_score.STOP）：
#   * 1190 個輸出 run3_bdt_scored_fsrfix/mA_M*[_syst]/<era>.root 都在、非空、比提交時間新（XRootD stat）；
#   * 70 個 nominal：root 的 inclusive 樹 entries == parquet_DNA_tmp_phidzee2_ord 的 merged_nominal 列數（p2root 階段）。
# 用法：bash run_post_score.sh <cluster_id> [--go]
# log ：shellScripts/phidzee2_20261031/logs/post_score.log；完成標記 logs/post_score.done
set -o pipefail
CL=$1; GO=0; [ "${2:-}" = "--go" ] && GO=1
FF=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit
D=$FF/shellScripts/phidzee2_20261031; L=$D/logs; mkdir -p "$L"
T=/eos/home-p/pelai/HZa/root_P2Root/run3_bdt_scored_fsrfix
P=/eos/project/h/htozg-dy-privatemc/pelai/HZa/parquet_DNA_tmp_phidzee2_ord/Sig_MC
JL=/afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/Parquet2Rootfile/Condor/joblist_phidzee2_20261031_sig.tsv
say() { echo "[$(date '+%F %T')] $*"; }
stop() { say "STOP: $*"; echo "$*" > "$L/post_score.STOP"; exit 1; }
[ -n "$CL" ] || { echo "usage: run_post_score.sh <cluster_id> [--go]"; exit 1; }
if [ "$GO" -eq 0 ]; then echo "DRY-RUN: wait cluster $CL -> check outputs ($(wc -l < "$JL") in $JL) -> run_sig_chain.sh --go -> run_limit_chain.sh --go"; exit 0; fi
rm -f "$L/post_score.STOP"
t0=$(condor_q "$CL" -af QDate 2>/dev/null | head -1)
[ -n "$t0" ] || t0=$(condor_history "$CL" -limit 1 -af QDate 2>/dev/null | head -1)
[ -n "$t0" ] || stop "cannot read QDate of cluster $CL"
say "waiting for cluster $CL (QDate $t0)"
empty=0
while [ "$empty" -lt 2 ]; do   # condor_q 偶爾暫時失敗也回 0 列：連續兩次空才算離開
  sleep 300
  if [ "$(condor_q "$CL" -af ProcId 2>/dev/null | wc -l)" -eq 0 ]; then empty=$((empty+1)); else empty=0
    h=$(condor_q "$CL" -const 'JobStatus==5' -af ProcId 2>/dev/null | wc -l)
    [ "$h" -gt 0 ] && say "held in $CL: $h (see condor_q $CL -held)"
  fi
done
say "cluster $CL left the queue"

# 1+2. 輸出齊全、比提交時間新；nominal 的 inclusive entries == parquet 列數。
#   不經 EOS FUSE：剛 eos mv 的目錄與 condor 經 xrootd 寫的新檔，FUSE 可能看不到（10-30 實測）；
#   用 LCG 的 XRootD stat 與 ROOT 經 root:// 讀。hza_ana 的 pyxrootd 與系統 libstdc++ 不合（GLIBCXX_3.4.30）。
( set +u; source /cvmfs/sft.cern.ch/lcg/views/LCG_107_swan/x86_64-el9-gcc13-opt/setup.sh >/dev/null 2>&1
  export X509_USER_PROXY=/tmp/x509up_u$(id -u)
  python3 - "$JL" "$P" "${t0:-0}" <<'EOF'
import os, sys, ROOT, pyarrow.parquet as pq
from XRootD import client
jl, P, t0 = sys.argv[1], sys.argv[2], int(sys.argv[3])
fs = client.FileSystem("root://eosuser.cern.ch")
def xpath(p): return p.replace("/eos/home-p/pelai/", "/eos/user/p/pelai/")
bad = 0; n = 0
for line in open(jl):
    i, o, c, s = line.rstrip("\n").split("\t"); n += 1
    st, info = fs.stat(xpath(o))
    if not st.ok or info.size == 0:
        print("missing", o); bad += 1; continue
    if info.modtime < t0:
        print("old", o); bad += 1; continue
    if c != "nominal":
        continue
    sy = os.path.basename(os.path.dirname(i))
    n_pq = pq.ParquetFile(i).metadata.num_rows
    f = ROOT.TFile.Open("root://eosuser.cern.ch/" + xpath(o))
    trees = [k.GetName() for k in f.GetListOfKeys() if k.GetName().endswith("inclusive")]
    n_root = sum(f.Get(t).GetEntries() for t in trees); f.Close()
    ok = n_root == n_pq; bad += not ok
    print("%s %-22s parquet %7d root(%s) %7d" % ("ok  " if ok else "FAIL", sy, n_pq, ",".join(trees), n_root))
print("SUMMARY outputs=%d bad=%d" % (n, bad))
sys.exit(1 if bad else 0)
EOF
) > "$L/post_score_recon.txt" 2>&1 || stop "outputs/p2root reconciliation failed (logs/post_score_recon.txt)"
say "outputs and p2root reconciliation OK: $(tail -1 "$L/post_score_recon.txt")"

# 3. signal chain → limit chain
bash "$D/run_sig_chain.sh" --go > "$L/sig_chain.out" 2>&1 || stop "run_sig_chain.sh failed (logs/sig_chain.out)"
say "signal chain done"
bash "$D/run_limit_chain.sh" --go > "$L/limit_chain.out" 2>&1 || stop "run_limit_chain.sh failed (logs/limit_chain.out)"
say "limit chain done"
touch "$L/post_score.done"
