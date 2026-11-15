#!/usr/bin/env bash
# 10-30 apply 實際 70/70 完成（eos stat 驗證），只因 FUSE 負向快取讓 4 個新檔暫時看不到而 STOP。
# 等掛載點同步 → 驗 70 個 → 補 apply.done → run_sig_chain.sh --from effjson → run_limit_chain.sh
set -o pipefail
D=/afs/cern.ch/work/p/pelai/HZa/flashgg_run3/CMSSW_14_1_0_pre4/src/flashggFinalFit/shellScripts/phidzee2_20261031; L=$D/logs
say() { echo "[$(date '+%F %T')] $*"; }
( source /afs/cern.ch/work/p/pelai/HZa/HiggsZaAna/Parquet2Rootfile/eos_fresh.sh; eos_mount_sync /eos/home-p/pelai/HZa/root_MVAcut/sig ) || { say "STOP: mount not in sync"; echo "mount sync" > $L/post_score.STOP; exit 1; }
n=$(ls /eos/home-p/pelai/HZa/root_MVAcut/sig/mA_M*/output_*.root 2>/dev/null | wc -l)
[ "$n" -eq 70 ] || { say "STOP: apply outputs $n != 70"; echo "apply $n" > $L/post_score.STOP; exit 1; }
say "apply outputs OK after mount sync: 70"; touch $L/apply.done; rm -f $L/post_score.STOP
bash $D/run_sig_chain.sh --go --from effjson >> $L/sig_chain.out 2>&1 || { say "STOP: run_sig_chain.sh failed (logs/sig_chain.out)"; echo sigchain > $L/post_score.STOP; exit 1; }
say "signal chain done"
bash $D/run_limit_chain.sh --go > $L/limit_chain.out 2>&1 || { say "STOP: run_limit_chain.sh failed (logs/limit_chain.out)"; echo limitchain > $L/post_score.STOP; exit 1; }
say "limit chain done"; touch $L/post_score.done
