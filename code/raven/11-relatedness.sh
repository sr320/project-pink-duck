#!/usr/bin/env bash
# Phase 1, genotypes from the RNA-seq (raven): relatedness among the 12 oysters, and a list
# of C/T and G/A SNPs to drop from the methylation calls.
#   THREADS=10 bash code/raven/11-relatedness.sh
#
# One bcftools job per chromosome. Biallelic SNPs, QUAL >= 30, every genotype from at least
# 10 reads. Allele-specific expression biases RNA genotypes toward homozygous, so these
# distances rank pairs of oysters; they are not pedigree coefficients.
source "$(dirname "$0")/env.sh"
BCF=${BCFTOOLS:-$(command -v bcftools || echo /home/shared/bcftools-1.14/bcftools)}
PLINK=${PLINK:-/home/shared/plink_linux_x86_64_20230116/plink}
FA=$(cat "$W/reference/genome_used.txt")
V=$W/relatedness; mkdir -p "$V/chr"; cd "$V"
OUT=$REPO/analyses/11-relatedness; mkdir -p "$OUT"
ls $(for s in $(all_samples); do echo "$W/gate-a/$s/host.bam"; done) > bams.txt
# BAMs have no read groups, so bcftools names samples by path: give it the oyster names
awk -F/ '{print $0"\t"$(NF-1)}' bams.txt > rename.txt

export BCF FA V
one() { [ -f "$V/chr/$1.done" ] && return 0
  "$BCF" mpileup -f "$FA" -b "$V/bams.txt" -r "$1" -q 20 -Q 20 -B -d 500 -a FORMAT/DP,FORMAT/AD -Ou 2>> "$V/chr/$1.log" \
    | "$BCF" call -mv -Ou 2>> "$V/chr/$1.log" | "$BCF" view -m2 -M2 -v snps -i 'QUAL>=30' -Ob -o "$V/chr/$1.bcf" && touch "$V/chr/$1.done"; }
export -f one
log "calling SNPs"
grep '^NC_0357' "$FA.fai" | sort -k2,2nr | cut -f1 | xargs -P "$THREADS" -I{} bash -c 'set -euo pipefail; one {}'
"$BCF" concat $(ls chr/*.bcf | sort) -Ou | "$BCF" reheader -s rename.txt - | "$BCF" view -Ob -o all.bcf
"$BCF" index -f all.bcf

# every C/T or G/A SNP, with no depth filter: such a site cannot be read as methylation
"$BCF" query -i '(REF="C"&ALT="T")||(REF="T"&ALT="C")||(REF="G"&ALT="A")||(REF="A"&ALT="G")' -f '%CHROM\t%POS0\t%POS\n' all.bcf > ct_snps.bed

"$BCF" filter -S . -e 'FMT/DP<10' all.bcf -Ou | "$BCF" view -i 'F_MISSING=0 && MAF>=0.1' -Ov -o shared.vcf
"$PLINK" --vcf shared.vcf --double-id --allow-extra-chr --set-missing-var-ids '@:#' --indep-pairwise 50 5 0.5 --out prune > prune.log
"$PLINK" --vcf shared.vcf --double-id --allow-extra-chr --set-missing-var-ids '@:#' --extract prune.prune.in --distance square 1-ibs --genome full --out rel > rel.log
{ printf 'snps_called\tct_ga_snps\tsnps_typed_in_all\tsnps_after_pruning\n'
  printf '%s\t%s\t%s\t%s\n' "$("$BCF" view -H all.bcf | wc -l)" "$(wc -l < ct_snps.bed)" "$(grep -vc '^#' shared.vcf)" "$(wc -l < prune.prune.in)"; } > "$OUT/snp_summary.tsv"
{ printf 'sample'; cut -f1 rel.mdist.id | awk '{printf "\t%s",$1} END{print ""}'; paste <(cut -f1 rel.mdist.id) rel.mdist; } > "$OUT/genetic_distance.tsv"
awk -v OFS='\t' 'NR==1{print "oyster_1","oyster_2","pi_hat","ibs"; next} {print $1,$3,$10,$12}' rel.genome | { read -r h; echo "$h"; sort -k3,3nr; } > "$OUT/pairs.tsv"
ssh "$GHOST" "mkdir -p $GPATH/host-expression/genotypes"
rsync -a all.bcf ct_snps.bed "$GANNET/host-expression/genotypes/"
log "relatedness done"; cat "$OUT/snp_summary.tsv"; head "$OUT/pairs.tsv"
