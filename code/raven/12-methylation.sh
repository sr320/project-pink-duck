#!/usr/bin/env bash
# Phase 1, host methylation (raven): gene-level tables from the gate B CpG calls.
#   bash code/raven/12-methylation.sh
#
# Uses cpg.bed from 04-gate-b.sh. If 11-relatedness.sh has finished, CpGs on a C/T or G/A
# SNP are dropped first. Feature classes: CDS, UTR/other exon, intron, 1 kb upstream of a
# gene, intergenic; each CpG goes to the first class it overlaps, in that order.
source "$(dirname "$0")/env.sh"
need bedtools
RS=${RSCRIPT:-/usr/bin/Rscript}
M=$W/methylation; mkdir -p "$M"; cd "$M"
OUT=$REPO/analyses/12-methylation; mkdir -p "$OUT"
GFF=$W/reference/${GENOME}_genomic.gff; BED=$W/reference/genes.bed; FAI=$(cat "$W/reference/genome_used.txt").fai
SNP=$W/relatedness/ct_snps.bed; [ -f "$REPO/analyses/11-relatedness/snp_summary.tsv" ] && masked=yes || { SNP=/dev/null; masked=no; }
log "SNP mask applied: $masked"

awk -F'\t' -v OFS='\t' '$3=="CDS"{print $1,$4-1,$5}' "$GFF" | sort -k1,1 -k2,2n | bedtools merge -i - > cds.bed
awk -F'\t' -v OFS='\t' '$3=="exon"{print $1,$4-1,$5}' "$GFF" | sort -k1,1 -k2,2n | bedtools merge -i - > exon.bed
cut -f1,2 "$FAI" > sizes.txt
bedtools flank -i "$BED" -g sizes.txt -l 1000 -r 0 -s | cut -f1-3 | sort -k1,1 -k2,2n > up1k.bed

printf 'sample\tclass\tsites\tmeth\tunmeth\n' > classes.tsv; printf 'sample\tgene\tsites\tmeth\tunmeth\n' > genes.tsv
for s in $(all_samples); do
  # the mitochondrial genome is unmethylated, so it measures conversion and is kept apart
  awk '$1!="NC_007175.2"' "$W/gate-b/$s/cpg.bed" | bedtools intersect -v -a - -b "$SNP" > "$s.bed"
  awk -v s="$s" -v OFS='\t' '$1=="NC_007175.2"{n++;m+=$4;u+=$5} END{print s,"mitochondrion",n+0,m+0,u+0}' "$W/gate-b/$s/cpg.bed" >> classes.tsv
  rest=$s.bed
  for c in cds exon gene up1k; do
    b=$c.bed; [ $c = gene ] && b=$BED
    bedtools intersect -u -a "$rest" -b "$b" | awk -v s="$s" -v c="$c" -v OFS='\t' '{n++;m+=$4;u+=$5} END{print s,c,n+0,m+0,u+0}' >> classes.tsv
    bedtools intersect -v -a "$rest" -b "$b" > "$s.next"; mv "$s.next" "$s.rest"; rest=$s.rest
  done
  awk -v s="$s" -v OFS='\t' '{n++;m+=$4;u+=$5} END{print s,"intergenic",n+0,m+0,u+0}' "$rest" >> classes.tsv; rm -f "$s.rest"
  bedtools intersect -a "$BED" -b "$s.bed" -wa -wb | awk -v s="$s" -v OFS='\t' '$1!="NC_007175.2"{g=$4;m[g]+=$11;u[g]+=$12;n[g]++} END{for(g in m) print s,g,n[g],m[g],u[g]}' | sort -k2,2 >> genes.tsv
done
sed -i 's/\texon\t/\tUTR or non-coding exon\t/; s/\tgene\t/\tintron\t/; s/\tup1k\t/\t1 kb upstream\t/; s/\tcds\t/\tCDS\t/' classes.tsv
sed -i '1s/.*/sample\tclass\tsites\tmeth\tunmeth/' classes.tsv

log "gene-level models"
"$RS" "$REPO/code/raven/12-methylation.R" "$REPO/metadata/samples.tsv" "$M" "$OUT" "$masked" "$W/host-expression"
ssh "$GHOST" "mkdir -p $GPATH/methylation/genes"
rsync -a genes.tsv classes.tsv "$M"/gene_methylation*.tsv "$GANNET/methylation/genes/"
log "methylation done: $OUT"
