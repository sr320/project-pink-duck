#!/usr/bin/env bash
# Phase 1, host expression (raven): gene counts from the gate A alignments, then DESeq2.
#   bash code/raven/10-host-expression.sh
#
# Uses host.bam from 03-gate-a.sh; nothing is re-mapped. Counts are made for all three
# strand settings, and 10-host-expression.R uses the one the data support.
# Multi-mapping pairs are not counted (featureCounts default), which matters in this
# assembly because uncollapsed haplotigs make some genes map twice.
source "$(dirname "$0")/env.sh"
FC=${FEATURECOUNTS:-$(command -v featureCounts || echo /home/shared/subread-2.0.5-Linux-x86_64/bin/featureCounts)}
RS=${RSCRIPT:-/usr/bin/Rscript}
[ -x "$FC" ] || { echo "featureCounts not found; set FEATURECOUNTS"; exit 1; }
H=$W/host-expression; mkdir -p "$H"; cd "$H"
OUT=$REPO/analyses/10-host-expression; mkdir -p "$OUT"

bams=(); for s in $(all_samples); do [ -f "$W/gate-a/$s/done" ] || { echo "$s: gate A not done"; exit 1; }; bams+=("$W/gate-a/$s/host.bam"); done
# 26 exon rows (mitochondrial rRNA and tRNA) have no gene name and stop featureCounts
awk -F'\t' '$3=="exon" && /gene_name/' "$W/reference/genes.gtf" > exons.gtf
for st in 0 1 2; do
  [ -f "genes.s$st.done" ] && continue
  log "featureCounts, strand setting $st"
  "$FC" -T "$THREADS" -p --countReadPairs -s $st -t exon -g gene_name -a exons.gtf -o "genes.s$st.tsv" "${bams[@]}" > "genes.s$st.log" 2>&1
  touch "genes.s$st.done"
done

# gene -> product name, from the mRNA and lnc_RNA rows of the GFF
awk -F'\t' '$3=="mRNA"||$3=="lnc_RNA"||$3=="transcript"{g="";p="";n=split($9,a,";"); for(i=1;i<=n;i++){if(a[i]~/^gene=/)g=substr(a[i],6); if(a[i]~/^product=/)p=substr(a[i],9)}
  sub(/%2C transcript variant.*/,"",p); sub(/ transcript variant.*/,"",p); gsub(/%2C/,",",p); if(g!=""&&!(g in s)){s[g]=1; print g"\t"p}}' \
  "$W/reference/${GENOME}_genomic.gff" > products.tsv

log "DESeq2"
"$RS" "$REPO/code/raven/10-host-expression.R" "$REPO/metadata/samples.tsv" "$H" "$OUT"
ssh "$GHOST" "mkdir -p $GPATH/host-expression"
rsync -a --include '*.tsv' --include '*.summary' --include '*.rds' --exclude '*' "$H/" "$GANNET/host-expression/"
log "host expression done: $OUT"
