#!/usr/bin/env bash
# Phase 0, step 2 (raven): copy the 24 runs of PRJNA899931 to gannet as FASTQ, with checks.
#   setsid nohup bash code/raven/01-mirror-sra.sh > mirror.log 2>&1 &
#   bash code/raven/01-mirror-sra.sh SRR22311363 SRR22312592      # only these runs
#
# For each run: prefetch (.sra, validated by vdb-validate) -> fasterq-dump --split-3 -> pigz
# -> both mates must hold exactly the read count NCBI lists (metadata/sra_runs.tsv, `spots`)
# -> rsync to gannet -> MD5 recomputed on gannet must match -> one row per file added to
# raw/PRJNA899931/mirror_manifest.tsv. The dashboard counts runs from that ledger.
# Safe to rerun: runs already in the ledger are skipped. About 28 GB down, about 60 GB up.
source "$(dirname "$0")/env.sh"
need prefetch fasterq-dump vdb-validate pigz seqkit rsync md5sum

RUNS=${*:-$(awk -F'\t' 'NR>1{print $1}' "$REPO/metadata/sra_runs.tsv")}
LEDGER=$W/fastq/mirror_manifest.tsv
mkdir -p "$W"/{sra,fastq,logs,tmp}; cd "$W"
# start from the ledger on gannet if there is one, so a fresh work dir does not redo runs
if curl -fsS "$GURL/raw/$BIOPROJECT/mirror_manifest.tsv" -o "$LEDGER.remote" 2>/dev/null; then cp "$LEDGER.remote" "$LEDGER"; fi
[ -f "$LEDGER" ] || printf 'run\tfile\treads\tbytes\tmd5\tdate\n' > "$LEDGER"

fail=0
for run in $RUNS; do
  if [ "$(grep -c -P "^$run\t" "$LEDGER" || true)" -ge 2 ]; then log "$run already on gannet"; continue; fi
  want=$(awk -F'\t' -v r="$run" 'NR==1{for(i=1;i<=NF;i++) if($i=="spots") k=i; next} $1==r{print $k}' "$REPO/metadata/sra_runs.tsv")
  [ -n "$want" ] || { log "$run is not in metadata/sra_runs.tsv"; fail=1; continue; }
  log "$run: fetching ($want pairs expected)"
  if ! { prefetch --max-size 50g -O sra "$run" && vdb-validate "sra/$run"; } > "logs/$run.prefetch.log" 2>&1; then
    log "$run: download or validation FAILED (logs/$run.prefetch.log)"; fail=1; continue
  fi
  if ! fasterq-dump --split-3 --threads 8 --temp tmp -O fastq "sra/$run" > "logs/$run.dump.log" 2>&1; then
    log "$run: fasterq-dump FAILED"; fail=1; continue
  fi
  rm -f "fastq/$run.fastq"                                   # unpaired leftovers, if any
  pigz -f -p "$THREADS" "fastq/${run}_1.fastq" "fastq/${run}_2.fastq"
  n1=$(nreads "fastq/${run}_1.fastq.gz"); n2=$(nreads "fastq/${run}_2.fastq.gz")
  if [ "$n1" != "$want" ] || [ "$n2" != "$want" ]; then
    log "$run: read count $n1 / $n2, expected $want: NOT uploaded"; fail=1; continue
  fi
  rsync -a "fastq/${run}_1.fastq.gz" "fastq/${run}_2.fastq.gz" "$GANNET/raw/$BIOPROJECT/"
  good=1; rows=""
  for m in 1 2; do
    f=${run}_$m.fastq.gz
    here=$(md5sum "fastq/$f" | cut -d' ' -f1)
    there=$(ssh "$GHOST" "md5sum $GPATH/raw/$BIOPROJECT/$f" | cut -d' ' -f1)
    [ "$here" = "$there" ] || { good=0; log "$run: MD5 differs on gannet for $f"; }
    rows+="$run\t$f\t$want\t$(stat -c %s "fastq/$f")\t$here\t$(date +%F)\n"
  done
  [ $good = 1 ] || { fail=1; continue; }
  printf "$rows" >> "$LEDGER"
  rsync -a "$LEDGER" "$GANNET/raw/$BIOPROJECT/mirror_manifest.tsv"
  rm -rf "sra/${run:?}"
  log "$run: on gannet and verified"
done
done_runs=$(awk 'NR>1{print $1}' "$LEDGER" | sort -u | wc -l)
log "ledger holds $done_runs of $(($(wc -l < "$REPO/metadata/sra_runs.tsv") - 1)) runs. FASTQ copies stay in $W/fastq for the gates."
exit $fail
