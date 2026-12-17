#!/usr/bin/env bash
# Phase 1, rRNA community (raven): classify the SortMeRNA rRNA pairs from gate A with
# Kraken2, then summarize phylum shares and bacterial rRNA load via 16-rrna-community.py.
#   KRAKEN_DB=... bash code/raven/16-rrna-community.sh            # all 12 oysters
#   KRAKEN_DB=... bash code/raven/16-rrna-community.sh BC.7.1     # named oysters
#
# Uses the same Kraken2 database and --confidence 0.1 setting as 03-gate-a.sh and
# 20-nbay-screen.sh. Writes $W/rrna-taxa/<sample>.report and analyses/14-rrna-community/.
source "$(dirname "$0")/env.sh"
need kraken2
[ -f "$KRAKEN_DB/hash.k2d" ] || { echo "export KRAKEN_DB=<Kraken2 database dir> first (00-setup.sh lists them)"; exit 1; }
D=$W/rrna-taxa; mkdir -p "$D"
OUT=$REPO/analyses/14-rrna-community; mkdir -p "$OUT"
S=${*:-$(all_samples)}

for s in $S; do
  [ -f "$D/$s.report" ] && continue
  r1=$(ls "$W/gate-a/$s"/rrna_fwd.f*q* 2>/dev/null | head -1)
  r2=$(ls "$W/gate-a/$s"/rrna_rev.f*q* 2>/dev/null | head -1)
  [ -f "$r1" ] && [ -f "$r2" ] || { echo "$s: gate A rRNA FASTQs not found in $W/gate-a/$s"; exit 1; }
  log "$s: Kraken2 on rRNA pairs"
  kraken2 --db "$KRAKEN_DB" --threads "$THREADS" --paired --confidence 0.1 \
          --report "$D/$s.report" --output - "$r1" "$r2" > /dev/null 2> "$D/$s.log"
done

log "summarizing rRNA community"
python3 -I "$REPO/code/raven/16-rrna-community.py" "$D" "$REPO/analyses/00-gates/gate_a.tsv" "$OUT"
ssh "$GHOST" "mkdir -p $GPATH/metatranscriptome/rrna-taxa"
rsync -a --include '*.report' --exclude '*' "$D/" "$GANNET/metatranscriptome/rrna-taxa/"
log "rRNA community done: $OUT"
