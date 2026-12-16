#!/usr/bin/env bash
# Phase 0, step 3 (raven): reference genome, annotation and indexes for C_virginica-3.0.
#   setsid nohup bash code/raven/02-reference.sh > reference.log 2>&1 &
#
# Builds: genome FASTA (MD5-checked against NCBI), gene BED, HISAT2 index with splice sites,
# Bismark (bowtie2) index. Copies FASTA, GFF and gene BED to gannet; indexes stay on raven.
#
# PLAN.md calls for the haplotig-masked genome for alignment. This script uses the NCBI
# primary assembly unless MASKED_FA points at the masked FASTA (same sequence names), in
# which case the indexes are built from that instead. Resumable (.done markers).
source "$(dirname "$0")/env.sh"
need hisat2-build bismark_genome_preparation samtools md5sum curl

NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/022/765/$GENOME
R=$W/reference; mkdir -p "$R"; cd "$R"

if [ ! -f fetch.done ]; then
  for f in ${GENOME}_genomic.fna.gz ${GENOME}_genomic.gff.gz md5checksums.txt; do curl -fsSL -O "$NCBI/$f"; done
  for f in ${GENOME}_genomic.fna.gz ${GENOME}_genomic.gff.gz; do
    [ "$(md5sum "$f" | cut -d' ' -f1)" = "$(grep "/$f\$" md5checksums.txt | cut -d' ' -f1)" ] || { echo "MD5 mismatch: $f"; exit 1; }
  done
  gunzip -kf ${GENOME}_genomic.fna.gz ${GENOME}_genomic.gff.gz
  touch fetch.done
fi
FA=$R/${GENOME}_genomic.fna; GFF=$R/${GENOME}_genomic.gff
if [ -n "${MASKED_FA:-}" ]; then
  [ -f "$MASKED_FA" ] || { echo "MASKED_FA=$MASKED_FA not found"; exit 1; }
  FA=$MASKED_FA; log "aligning to the haplotig-masked genome: $FA"
else
  log "MASKED_FA not set: using the NCBI primary assembly (see header)"
fi
echo "$FA" > genome_used.txt
samtools faidx "$FA"

# genes as BED (0-based), name = the `gene` attribute, biotype in column 7
awk -F'\t' -v OFS='\t' '$3=="gene"{g="";b="";n=split($9,a,";");
  for(i=1;i<=n;i++){ if(a[i]~/^gene=/) g=substr(a[i],6); if(a[i]~/^gene_biotype=/) b=substr(a[i],14) }
  if(g!="") print $1,$4-1,$5,g,".",$7,b}' "$GFF" | sort -k1,1 -k2,2n > genes.bed
log "$(wc -l < genes.bed) genes, $(awk '$7=="protein_coding"' genes.bed | wc -l) protein-coding"

if [ ! -f hisat2.done ]; then
  mkdir -p hisat2
  if command -v gffread >/dev/null && command -v hisat2_extract_splice_sites.py >/dev/null; then
    gffread "$GFF" -T -o genes.gtf
    hisat2_extract_splice_sites.py genes.gtf > hisat2/splice.txt
    hisat2_extract_exons.py genes.gtf > hisat2/exons.txt
    hisat2-build -p "$THREADS" --ss hisat2/splice.txt --exon hisat2/exons.txt "$FA" hisat2/cvir > hisat2/build.log 2>&1
  else
    log "gffread or the HISAT2 helper scripts not found: building the index without splice sites"
    hisat2-build -p "$THREADS" "$FA" hisat2/cvir > hisat2/build.log 2>&1
  fi
  touch hisat2.done
fi

if [ ! -f bismark.done ]; then
  mkdir -p bismark; ln -sf "$FA" bismark/genome.fa
  bismark_genome_preparation --bowtie2 --parallel $((THREADS/2)) bismark > bismark/build.log 2>&1
  touch bismark.done
fi

ssh "$GHOST" "mkdir -p $GPATH/reference/$GENOME"
rsync -a ${GENOME}_genomic.fna.gz ${GENOME}_genomic.gff.gz md5checksums.txt genes.bed genome_used.txt "$GANNET/reference/$GENOME/"
log "reference ready in $R"
