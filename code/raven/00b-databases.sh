#!/usr/bin/env bash
# Phase 0 (raven, once): fetch the two databases gate A needs.
#   setsid nohup bash code/raven/00b-databases.sh > databases.log 2>&1 &
#
#   Kraken2 standard (archaea, bacteria, viral, plasmid, human, UniVec_Core), prebuilt,
#     from the Kraken2 index collection on AWS: about 91 GB to download, more unpacked.
#   SortMeRNA rRNA references (release 4.3.4), 237 MB.
# Then:  export KRAKEN_DB=$W/db/k2_standard_20261022
#        export SORTMERNA_DB=$W/db/sortmerna/smr_v4.3_default_db.fasta
# Resumable: downloads continue, unpacking is skipped once done.
source "$(dirname "$0")/env.sh"
K2=${K2_RELEASE:-k2_standard_20261022}
D=$W/db; mkdir -p "$D/$K2" "$D/sortmerna"; cd "$D"

if [ ! -f sortmerna/done ]; then
  wget -q -c -O sortmerna/database.tar.gz https://github.com/sortmerna/sortmerna/releases/download/v4.3.4/database.tar.gz
  tar -xzf sortmerna/database.tar.gz -C sortmerna
  touch sortmerna/done
  log "SortMeRNA references: $(ls sortmerna/*.fasta | tr '\n' ' ')"
fi

if [ ! -f "$K2/done" ]; then
  log "downloading $K2"
  wget -q -c -O "$K2.tar.gz" "https://genome-idx.s3.amazonaws.com/kraken/$K2.tar.gz"
  if wget -q -O "$K2.md5" "https://genome-idx.s3.amazonaws.com/kraken/$K2.md5"; then
    want=$(awk '{print $1}' "$K2.md5"); got=$(md5sum "$K2.tar.gz" | cut -d' ' -f1)
    [ "$want" = "$got" ] || { log "MD5 mismatch for $K2.tar.gz ($got, expected $want)"; exit 1; }
    log "MD5 matches the published value"
  else
    log "no published MD5 for $K2; size is $(stat -c %s "$K2.tar.gz") bytes"
  fi
  tar -xzf "$K2.tar.gz" -C "$K2"
  [ -f "$K2/hash.k2d" ] || { log "hash.k2d missing after unpacking"; exit 1; }
  rm -f "$K2.tar.gz"
  touch "$K2/done"
fi
log "databases ready: KRAKEN_DB=$D/$K2  SORTMERNA_DB=$D/sortmerna/smr_v4.3_default_db.fasta"
