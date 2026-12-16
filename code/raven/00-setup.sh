#!/usr/bin/env bash
# Phase 0, step 1 (run on raven, once): check tools, disk and the gannet tree.
# Changes nothing except creating the project directories on raven and gannet.
#   bash code/raven/00-setup.sh
source "$(dirname "$0")/env.sh"

log "repo $REPO at commit $(commit); work dir $W"
ok=1
need prefetch fasterq-dump vdb-validate pigz fastp hisat2 hisat2-build samtools kraken2 \
     trim_galore bismark bismark_genome_preparation deduplicate_bismark bismark_methylation_extractor \
     bowtie2 bedtools seqkit rsync md5sum || ok=0
command -v sortmerna >/dev/null || echo "note: sortmerna not found; gate A will skip rRNA removal and say so"
command -v gffread >/dev/null || echo "note: gffread not found; the HISAT2 index will be built without splice sites"

mkdir -p "$W"/{sra,fastq,reference,gate-a,gate-b,logs,tmp}
echo; df -h "$W" | sed 's/^/  /'
free_gb=$(df -BG --output=avail "$W" | tail -1 | tr -dc 0-9)
[ "$free_gb" -ge 300 ] || { echo "LOW DISK: ${free_gb} GB free; the mirror and both gates want about 300 GB"; ok=0; }

echo
if [ -n "$KRAKEN_DB" ] && [ -f "$KRAKEN_DB/hash.k2d" ]; then
  echo "Kraken2 database: $KRAKEN_DB"
else
  echo "KRAKEN_DB is not set. Kraken2 databases found under /home/shared (pick one and export KRAKEN_DB):"
  find /home/shared -maxdepth 4 -name hash.k2d 2>/dev/null | sed 's|/hash.k2d||; s/^/  /' || true
  ok=0
fi
[ -f "$SORTMERNA_DB" ] && echo "SortMeRNA reference: $SORTMERNA_DB" || echo "SORTMERNA_DB is not set (optional): an rRNA FASTA such as smr_v4.3_default_db.fasta"

echo; log "gannet: creating $GPATH"
if ssh -o BatchMode=yes "$GHOST" "mkdir -p $GPATH/{raw/$BIOPROJECT,reference,host-expression,metatranscriptome,methylation,integration} && chmod 755 $GPATH $GPATH/* && df -h $GPATH | tail -1"; then
  echo "pink-duck setup test $(date)" | ssh "$GHOST" "cat > $GPATH/write_test.txt"
  curl -fsS "$GURL/write_test.txt" && echo "  gannet write and HTTPS read both work"
  ssh "$GHOST" "rm -f $GPATH/write_test.txt"
else
  echo "CANNOT reach gannet over SSH with key auth from this machine"; ok=0
fi

echo
if [ $ok = 1 ]; then log "setup OK: next is 01-mirror-sra.sh"; else log "setup incomplete: fix the items above"; exit 1; fi
