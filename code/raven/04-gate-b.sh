#!/usr/bin/env bash
# Gate B (raven): how many genes get enough CpG calls from the MBD-BS libraries?
#   bash code/raven/04-gate-b.sh                 # BC.7.1 and BC.7.2
#   bash code/raven/04-gate-b.sh all             # all 12 oysters, then the across-sample count
#
# Per oyster: Trim Galore (10 bp off both ends of both reads) -> Bismark paired,
# non-directional (Pico Methyl-Seq), relaxed score -> pairs that fail are re-mapped as
# single reads -> deduplicate -> extract CpG -> sum per gene.
# A "CpG call" is one read covering one CpG. Threshold (PLAN.md): at least 2,000 genes
# with 20 or more calls in 10 of 12 samples.
# Writes analyses/00-gates/gate_b.tsv (per oyster) and analyses/00-gates/gate_b_genes.tsv
# (genes reaching the minimum in N oysters). Commit both.
# Settings to vary: CLIP (bp off each end), SCORE (Bismark --score_min), MINCALLS.
source "$(dirname "$0")/env.sh"
need trim_galore bismark deduplicate_bismark bismark_methylation_extractor bedtools samtools
BG=$W/reference/bismark; [ -d "$BG/Bisulfite_Genome" ] || { echo "run 02-reference.sh first"; exit 1; }
BED=$W/reference/genes.bed
MINCALLS=${MINCALLS:-20}; SCORE=${SCORE:-L,0,-0.6}; CLIP=${CLIP:-10}

case "${1:-}" in "") S="BC.7.1 BC.7.2";; all) S=$(all_samples);; *) S="$*";; esac
OUT=$REPO/analyses/00-gates/gate_b.tsv; mkdir -p "$(dirname "$OUT")"
HDR='sample\ttreatment\tbucket\tmbd_library\traw_pairs\ttrimmed_pairs\tpe_aligned_pairs\tse_aligned_reads\tpct_pairs_aligned\tcpg_calls\tcpg_sites\tpct_cpg_meth\tpct_chh_meth\tgenes_with_calls\tgenes_ge_min\tmin_calls\tcommit'
[ -f "$OUT" ] || printf "$HDR\n" > "$OUT"
G=$W/gate-b; mkdir -p "$G"; cd "$G"
P=$((THREADS/4)); [ $P -ge 1 ] || P=1
rpt() { grep -h "$2" $1 | head -1 | awk -F'\t' '{print $NF}' | tr -d '% '; }    # last field of a Bismark report line

for s in $S; do
  run=$(col "$s" mbd_run); [ -n "$run" ] || { log "$s: not in metadata/samples.tsv"; continue; }
  d=$G/$s; mkdir -p "$d"
  if [ ! -f "$d/done" ]; then
    r1=$W/fastq/${run}_1.fastq.gz; r2=$W/fastq/${run}_2.fastq.gz
    if [ ! -f "$r1" ]; then
      log "$s: pulling $run from gannet"
      for m in 1 2; do curl -fsS -o "$W/fastq/${run}_$m.fastq.gz" "$GURL/raw/$BIOPROJECT/${run}_$m.fastq.gz"; done
    fi
    log "$s: Trim Galore"
    trim_galore --paired --cores 4 -q 20 --clip_r1 "$CLIP" --clip_r2 "$CLIP" --three_prime_clip_r1 "$CLIP" --three_prime_clip_r2 "$CLIP" \
                --length 40 -o "$d/trim" "$r1" "$r2" > "$d/trim.log" 2>&1
    t1=$d/trim/${run}_1_val_1.fq.gz; t2=$d/trim/${run}_2_val_2.fq.gz
    log "$s: Bismark paired"
    bismark --genome "$BG" --non_directional --score_min "$SCORE" -p $P --unmapped -o "$d/pe" --temp_dir "$d/bt" -1 "$t1" -2 "$t2" > "$d/pe.log" 2>&1
    log "$s: Bismark single-end on the pairs that failed"
    for u in "$d/pe/$(basename "$t1")_unmapped_reads_1.fq.gz" "$d/pe/$(basename "$t2")_unmapped_reads_2.fq.gz"; do
      bismark --genome "$BG" --non_directional --score_min "$SCORE" -p $P -o "$d/se" --temp_dir "$d/bt" "$u" >> "$d/se.log" 2>&1
    done
    deduplicate_bismark --paired --output_dir "$d/pe" "$d"/pe/*_pe.bam > "$d/dedup.log" 2>&1
    for b in "$d"/se/*_bismark_bt2.bam; do deduplicate_bismark --single --output_dir "$d/se" "$b" >> "$d/dedup.log" 2>&1; done
    bismark_methylation_extractor --paired-end --no_overlap --bedGraph --gzip --parallel $P -o "$d/meth" "$d"/pe/*.deduplicated.bam > "$d/extract.log" 2>&1
    bismark_methylation_extractor --single-end --bedGraph --gzip --parallel $P -o "$d/meth" "$d"/se/*.deduplicated.bam >> "$d/extract.log" 2>&1
    # one row per CpG position: chrom start end meth unmeth, summed over paired and single-end calls
    zcat "$d"/meth/*.bismark.cov.gz | awk -v OFS='\t' '{k=$1 FS $2; m[k]+=$5; u[k]+=$6} END{for(k in m){split(k,a,FS); print a[1],a[2]-1,a[2],m[k],u[k]}}' \
      | sort -k1,1 -k2,2n > "$d/cpg.bed"
    # per gene: gene, CpG sites, methylated calls, unmethylated calls, total calls
    bedtools intersect -a "$BED" -b "$d/cpg.bed" -wa -wb -sorted \
      | awk -v OFS='\t' '{g=$4; m[g]+=$11; u[g]+=$12; n[g]++} END{for(g in m) print g,n[g],m[g],u[g],m[g]+u[g]}' | sort > "$d/genes.tsv"
    rm -rf "${d:?}/bt"; touch "$d/done"
  fi
  trimmed=$(rpt "$d/pe/*_PE_report.txt" 'Sequence pairs analysed in total')
  pe=$(rpt "$d/pe/*_PE_report.txt" 'Number of paired-end alignments with a unique best hit')
  se=$(grep -h 'Number of alignments with a unique best hit' "$d"/se/*_SE_report.txt | awk -F'\t' '{x+=$NF} END{print x+0}')
  chh=$(rpt "$d/pe/*_PE_report.txt" 'C methylated in CHH context')
  read -r calls sites pct < <(awk '{c+=$4+$5; m+=$4; n++} END{printf "%d %d %.1f\n", c, n, (c?100*m/c:0)}' "$d/cpg.bed")
  gany=$(wc -l < "$d/genes.tsv"); gmin=$(awk -v k="$MINCALLS" '$5>=k' "$d/genes.tsv" | wc -l)
  row="$s\t$(col "$s" treatment)\t$(col "$s" bucket)\t$(col "$s" mbd_library)\t$(col "$s" mbd_pairs)\t$trimmed\t$pe\t$se\t$(awk -v a="$pe" -v b="$trimmed" 'BEGIN{printf "%.1f", 100*a/b}')\t$calls\t$sites\t$pct\t$chh\t$gany\t$gmin\t$MINCALLS\t$(commit)"
  { grep -v -P "^$s\t" "$OUT" || true; } > "$OUT.tmp"; printf "$row\n" >> "$OUT.tmp"; mv "$OUT.tmp" "$OUT"
  log "$s: $calls CpG calls; $gmin genes with >= $MINCALLS calls"
done

# across oysters: how many genes reach MINCALLS in at least N of them?
n=$(ls "$G"/*/genes.tsv 2>/dev/null | wc -l)
awk -v k="$MINCALLS" '$5>=k{c[$1]++} END{for(g in c) h[c[g]]++; for(i in h) print i"\t"h[i]}' "$G"/*/genes.tsv | sort -k1,1nr \
  | awk -v OFS='\t' -v n="$n" 'BEGIN{print "oysters_passing","genes","genes_in_at_least","oysters_run"} {cum+=$2; print $1,$2,cum,n}' > "$REPO/analyses/00-gates/gate_b_genes.tsv"
ssh "$GHOST" "mkdir -p $GPATH/methylation/gate-b"
rsync -a --include '*/' --include 'genes.tsv' --include 'cpg.bed' --include '*_report.txt' --exclude '*' "$G/" "$GANNET/methylation/gate-b/"
echo; column -t -s$'\t' "$OUT"; echo; column -t -s$'\t' "$REPO/analyses/00-gates/gate_b_genes.tsv"
echo; echo "Gate B reads genes_in_at_least on the row oysters_passing = 10, once all 12 are run."
echo "Next: record the result in data/phases.yaml (gate B), commit analyses/00-gates/, push."
