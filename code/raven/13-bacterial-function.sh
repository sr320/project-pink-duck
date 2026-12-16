#!/usr/bin/env bash
# Phase 1, bacterial function (raven): protein search of every non-oyster, non-rRNA read.
#   THREADS=20 bash code/raven/13-bacterial-function.sh            # all 12
#   THREADS=20 bash code/raven/13-bacterial-function.sh BC.7.2     # named oysters
#
# Kraken2 (gate A) left 76-94 % of these reads unclassified, and about three quarters of what
# it called bacterial was Delftia, a common reagent contaminant, in every library. So all
# reads go to DIAMOND, not only the Kraken2 bacterial ones, and the taxon of the best hit is
# kept, so contaminant genera can be separated from everything else before scoring function.
#
# Read 1 only: the two mates are not independent evidence. Database: the eggNOG 5 proteins
# already on raven (EGGNOG_DIR). Subjects are named <taxid>.<protein>.
# The frame column also tells RNA from DNA: this library type is stranded, so true
# transcripts give read 1 mostly on one strand, while contaminating DNA gives about half.
source "$(dirname "$0")/env.sh"
DMND=${DIAMOND:-/home/shared/diamond-2.1.8}; EMAPPER=${EMAPPER:-$HOME/.local/bin/emapper.py}
EG=${EGGNOG_DIR:-/home/shared/16TB_HDD_01/sr320/eggnog-data/emapperdb-5.0.2}
[ -f "$EG/eggnog_proteins.dmnd" ] || { echo "set EGGNOG_DIR"; exit 1; }
F=$W/bacterial-function; mkdir -p "$F/tmp"; cd "$F"
S=${*:-$(all_samples)}
for s in $S; do
  [ -f "$s.done" ] && continue
  log "$s: DIAMOND"
  "$DMND" blastx -d "$EG/eggnog_proteins.dmnd" -q "$W/gate-a/$s/nonrrna_fwd.fq.gz" -o "$s.hits.tsv.gz" --compress 1 \
     -f 6 qseqid sseqid pident length evalue bitscore qframe -k 1 -e 1e-5 --min-orf 20 -p "$THREADS" -b 6 -c 1 -t "$F/tmp" > "$s.log" 2>&1
  # one row per protein: reads, reads on a forward frame, summed identity
  zcat "$s.hits.tsv.gz" | awk -F'\t' -v OFS='\t' '!seen[$1]++{n[$2]++; if($7>0) f[$2]++; p[$2]+=$3} END{for(k in n) print k,n[k],f[k]+0,p[k]/n[k]}' | sort -k2,2nr > "$s.proteins.tsv"
  touch "$s.done"; log "$s: $(awk '{x+=$2} END{print x+0}' "$s.proteins.tsv") reads with a protein hit"
done
[ "$(ls ./*.done | wc -l)" -ge 12 ] || { log "not all 12 done; stopping before annotation"; exit 0; }

# annotate each distinct protein once
if [ ! -f annotate.done ]; then
  log "eggNOG annotation"
  cat ./*.proteins.tsv | cut -f1 | sort -u | awk -v OFS='\t' '{print $1,$1,"1e-50","500"}' > seeds.tsv
  "$EMAPPER" -m no_search --annotate_hits_table seeds.tsv --data_dir "$EG" -o all --output_dir "$F" --cpu "$THREADS" --override > annotate.log 2>&1
  touch annotate.done
fi
ssh "$GHOST" "mkdir -p $GPATH/metatranscriptome/function"
gzip -kf all.emapper.annotations
rsync -a ./*.proteins.tsv all.emapper.annotations.gz "$GANNET/metatranscriptome/function/"
log "bacterial function done"
