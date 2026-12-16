#!/usr/bin/env bash
# Screen (raven): are Stevick et al. 2021 gut metatranscriptomes (PRJNA598635, Narragansett Bay)
# fit for testing bacterial function against host expression?
#   KRAKEN_DB=... SORTMERNA_DB=... bash code/raven/20-nbay-screen.sh <label>=<run> ...
# Same steps and settings as 03-gate-a.sh and 13-bacterial-function.sh, in their own directory
# ($W/nbay), then Kraken2 on the rRNA pairs and the strand test of 15-bacterial-strand.py.
source "$(dirname "$0")/env.sh"
need fastp hisat2 samtools kraken2 seqkit sortmerna
DMND=${DIAMOND:-/home/shared/diamond-2.1.8}
EG=${EGGNOG_DIR:-/home/shared/16TB_HDD_01/sr320/eggnog-data/emapperdb-5.0.2}
N=$W/nbay; mkdir -p "$N/fastq" "$N/proteins" "$N/tmp"; cd "$N"
OUT=$REPO/analyses/16-nbay-screen; mkdir -p "$OUT"
clade() { awk -F'\t' -v t="$2" '$5==t{print $2; f=1} END{if(!f) print 0}' "$1"; }
genus() { awk -F'\t' -v g="$2" '$4=="G"{n=$6; gsub(/^ +/,"",n); if(n==g){print $2; f=1}} END{if(!f) print 0}' "$1"; }
for x in "$@"; do
  s=${x%%=*}; run=${x##*=}; d=$N/$s; mkdir -p "$d"; [ -f "$d/done" ] && continue
  # files and MD5 from the European copy of the archive
  info=$(curl -fsS "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" | awk -F'\t' -v r="$run" 'NR==1{for(i=1;i<=NF;i++) c[$i]=i} NR==2{print $c["fastq_ftp"] "\t" $c["fastq_md5"]}')
  for m in 1 2; do
    f=fastq/${run}_$m.fastq.gz
    u=$(cut -f1 <<<"$info" | tr ';' '\n' | grep "_$m.fastq.gz"); k=$(cut -f1 <<<"$info" | tr ';' '\n' | grep -n "_$m.fastq.gz" | cut -d: -f1)
    md=$(cut -f2 <<<"$info" | cut -d';' -f"$k")
    [ -f "$f" ] || { log "$s: downloading $u"; curl -fsS --retry 5 -C - -o "$f.part" "https://$u"; mv "$f.part" "$f"; }
    echo "$md  $f" | md5sum -c -
  done
  log "$s: fastp"
  fastp -i "fastq/${run}_1.fastq.gz" -I "fastq/${run}_2.fastq.gz" -o "$d/t_1.fq.gz" -O "$d/t_2.fq.gz" --detect_adapter_for_pe --trim_front1 15 --trim_front2 15 -l 50 -w 16 -j "$d/fastp.json" -h "$d/fastp.html" 2> "$d/fastp.log"
  log "$s: HISAT2"
  hisat2 -p "$THREADS" -x "$W/reference/hisat2/cvir" -1 "$d/t_1.fq.gz" -2 "$d/t_2.fq.gz" --un-conc-gz "$d/nonhost_%.fq.gz" --summary-file "$d/hisat2.txt" --new-summary 2> "$d/hisat2.err" | samtools sort -@ 8 -m 2G -o "$d/host.bam" -
  samtools index "$d/host.bam"
  log "$s: SortMeRNA"; rm -rf "${d:?}/smr"
  sortmerna --ref "$SORTMERNA_DB" --reads "$d/nonhost_1.fq.gz" --reads "$d/nonhost_2.fq.gz" --paired_out --fastx --out2 --aligned "$d/rrna" --other "$d/nonrrna" --workdir "$d/smr" --threads "$THREADS" > "$d/sortmerna.log" 2>&1
  rm -rf "${d:?}/smr"
  for k in nonrrna rrna; do log "$s: Kraken2 $k"; kraken2 --db "$KRAKEN_DB" --threads "$THREADS" --paired --confidence 0.1 --report "$d/$k.report" --output - "$d/${k}_fwd.fq.gz" "$d/${k}_rev.fq.gz" > /dev/null 2>> "$d/kraken.log"; done
  log "$s: DIAMOND"
  "$DMND" blastx -d "$EG/eggnog_proteins.dmnd" -q "$d/nonrrna_fwd.fq.gz" -o "$d/hits.tsv.gz" --compress 1 -f 6 qseqid sseqid pident length evalue bitscore qframe -k 1 -e 1e-5 --min-orf 20 -p "$THREADS" -b 6 -c 1 -t "$N/tmp" > "$d/diamond.log" 2>&1
  zcat "$d/hits.tsv.gz" | awk -F'\t' -v OFS='\t' '!seen[$1]++{n[$2]++; if($7>0) f[$2]++; p[$2]+=$3} END{for(k in n) print k,n[k],f[k]+0,p[k]/n[k]}' | sort -k2,2nr > "proteins/$s.proteins.tsv"
  touch "$d/done"; log "$s: done"
done
printf 'sample\trun\tclean_pairs\tpct_oyster\tnon_oyster_pairs\trrna_pairs\tnon_rrna_pairs\tbacteria_pairs\tdelftia_pairs\trrna_bacteria_pairs\trrna_delftia_pairs\n' > "$OUT/reads.tsv"
for x in "$@"; do s=${x%%=*}; d=$N/$s
  c=$(nreads "$d/t_1.fq.gz"); n=$(nreads "$d/nonhost_1.fq.gz"); r=$(nreads "$d/rrna_fwd.fq.gz")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$s" "${x##*=}" "$c" "$(awk -v a="$n" -v b="$c" 'BEGIN{printf "%.1f",100*(1-a/b)}')" "$n" "$r" "$((n-r))" "$(clade "$d/nonrrna.report" 2)" "$(genus "$d/nonrrna.report" Delftia)" "$(clade "$d/rrna.report" 2)" "$(genus "$d/rrna.report" Delftia)" >> "$OUT/reads.tsv"
done
python3 -I "$REPO/code/raven/15-bacterial-strand.py" "$N/proteins" "$EG/eggnog.taxa.db" "$OUT" 10
cat "$OUT/reads.tsv" "$OUT/strand.tsv"; log "screen done"
