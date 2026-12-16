#!/usr/bin/env bash
# Gate A (raven): how many non-rRNA bacterial read pairs are in the total-RNA libraries?
#   bash code/raven/03-gate-a.sh                     # BC.7.1 (deep NS batch) and BC.7.2 (shallow DB batch)
#   bash code/raven/03-gate-a.sh all                 # all 12 oysters
#   bash code/raven/03-gate-a.sh BC.9.1 BC.12.3      # named oysters
#
# Per oyster: fastp -> HISAT2 to oyster (pairs that do not align concordantly are kept)
# -> SortMeRNA removes rRNA (skipped, and flagged, if not installed) -> Kraken2.
# Bacterial pairs = pairs Kraken2 places under Bacteria (taxid 2) after rRNA removal.
# Writes analyses/00-gates/gate_a.tsv in the repo: commit it, and the dashboard shows it.
# Threshold (PLAN.md): at least 200,000 such pairs in most samples.
source "$(dirname "$0")/env.sh"
need fastp hisat2 samtools kraken2 seqkit
[ -f "$KRAKEN_DB/hash.k2d" ] || { echo "export KRAKEN_DB=<Kraken2 database dir> first (00-setup.sh lists them)"; exit 1; }
IDX=$W/reference/hisat2/cvir; [ -f "$IDX.1.ht2" ] || [ -f "$IDX.1.ht2l" ] || { echo "run 02-reference.sh first"; exit 1; }

case "${1:-}" in "") S="BC.7.1 BC.7.2";; all) S=$(all_samples);; *) S="$*";; esac
OUT=$REPO/analyses/00-gates/gate_a.tsv; mkdir -p "$(dirname "$OUT")"
HDR='sample\ttreatment\tbucket\trna_batch\traw_pairs\tclean_pairs\tpct_oyster\tnon_oyster_pairs\trrna_pairs\tnon_rrna_pairs\tbacteria_pairs\tarchaea_pairs\teukaryote_pairs\tunclassified_pairs\trrna_removed\tcommit'
[ -f "$OUT" ] || printf "$HDR\n" > "$OUT"
G=$W/gate-a; mkdir -p "$G"; cd "$G"
clade() { awk -F'\t' -v t="$2" '$5==t{print $2; f=1} END{if(!f) print 0}' "$1"; }   # Kraken2 report: clade count for a taxid

for s in $S; do
  run=$(col "$s" rna_run); [ -n "$run" ] || { log "$s: not in metadata/samples.tsv"; continue; }
  d=$G/$s; mkdir -p "$d"
  if [ ! -f "$d/done" ]; then
    r1=$W/fastq/${run}_1.fastq.gz; r2=$W/fastq/${run}_2.fastq.gz
    if [ ! -f "$r1" ]; then
      log "$s: pulling $run from gannet"
      for m in 1 2; do curl -fsS -o "$W/fastq/${run}_$m.fastq.gz" "$GURL/raw/$BIOPROJECT/${run}_$m.fastq.gz"; done
    fi
    log "$s: fastp"
    fastp -i "$r1" -I "$r2" -o "$d/t_1.fq.gz" -O "$d/t_2.fq.gz" --detect_adapter_for_pe --trim_front1 15 --trim_front2 15 \
          -l 50 -w 16 -j "$d/fastp.json" -h "$d/fastp.html" 2> "$d/fastp.log"
    log "$s: HISAT2"
    hisat2 -p "$THREADS" -x "$IDX" -1 "$d/t_1.fq.gz" -2 "$d/t_2.fq.gz" --un-conc-gz "$d/nonhost_%.fq.gz" \
           --summary-file "$d/hisat2.txt" --new-summary 2> "$d/hisat2.err" | samtools sort -@ 8 -m 2G -o "$d/host.bam" -
    samtools index "$d/host.bam"
    in1=$d/nonhost_1.fq.gz; in2=$d/nonhost_2.fq.gz; rrna=NA
    if command -v sortmerna >/dev/null && [ -f "$SORTMERNA_DB" ]; then
      log "$s: SortMeRNA"
      rm -rf "${d:?}/smr"
      sortmerna --ref "$SORTMERNA_DB" --reads "$in1" --reads "$in2" --paired_out --fastx --out2 \
          --aligned "$d/rrna" --other "$d/nonrrna" --workdir "$d/smr" --threads "$THREADS" > "$d/sortmerna.log" 2>&1
      in1=$(ls "$d"/nonrrna_fwd.f*q*); in2=$(ls "$d"/nonrrna_rev.f*q*)
      rrna=$(nreads "$(ls "$d"/rrna_fwd.f*q*)")
      rm -rf "${d:?}/smr"
    else
      log "$s: no SortMeRNA or SORTMERNA_DB; rRNA NOT removed (the bacteria count will include rRNA reads)"
    fi
    log "$s: Kraken2"
    kraken2 --db "$KRAKEN_DB" --threads "$THREADS" --paired --confidence 0.1 \
            --report "$d/kraken.report" --output - "$in1" "$in2" > /dev/null 2> "$d/kraken.log"
    echo "$rrna" > "$d/rrna_pairs"; touch "$d/done"
  fi
  raw=$(col "$s" rna_pairs)
  clean=$(nreads "$d/t_1.fq.gz")
  nonhost=$(nreads "$d/nonhost_1.fq.gz")
  rrna=$(cat "$d/rrna_pairs"); if [ "$rrna" = NA ]; then nonr=$nonhost; flag=no; else nonr=$((nonhost-rrna)); flag=yes; fi
  row="$s\t$(col "$s" treatment)\t$(col "$s" bucket)\t$(col "$s" rna_batch)\t$raw\t$clean\t$(awk -v a="$nonhost" -v b="$clean" 'BEGIN{printf "%.1f", 100*(1-a/b)}')\t$nonhost\t$rrna\t$nonr"
  row+="\t$(clade "$d/kraken.report" 2)\t$(clade "$d/kraken.report" 2157)\t$(clade "$d/kraken.report" 2759)\t$(clade "$d/kraken.report" 0)\t$flag\t$(commit)"
  { grep -v -P "^$s\t" "$OUT" || true; } > "$OUT.tmp"; printf "$row\n" >> "$OUT.tmp"; mv "$OUT.tmp" "$OUT"
  log "$s: $(clade "$d/kraken.report" 2) bacterial pairs (rRNA removed: $flag)"
done
ssh "$GHOST" "mkdir -p $GPATH/metatranscriptome/gate-a"
rsync -a --include '*/' --include 'kraken.report' --include 'hisat2.txt' --include 'fastp.json' --exclude '*' "$G/" "$GANNET/metatranscriptome/gate-a/"
echo; column -t -s$'\t' "$OUT"
echo; echo "Next: record the result in data/phases.yaml (gate A: measured, status), commit analyses/00-gates/gate_a.tsv, push."
