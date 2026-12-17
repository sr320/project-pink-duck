#!/usr/bin/env bash
# Phase 1, MBD read-density readout and mitochondrial conversion QC (raven).
#   bash code/raven/12b-mbd-density.sh
#
# Second, independent methylation readout from PLAN.md section 4.3: fragment density per
# gene from all deduplicated MBD-BS alignments (PE fragments + SE rescued reads), rather
# than only CpG calls. Also checks unconverted reads (>50% CHH methylated) genome-wide
# and on the mitochondrion (NC_007175.2) to diagnose BC.9.1's 31.5% mtDNA CpG methylation.
source "$(dirname "$0")/env.sh"
need bedtools samtools
RS=${RSCRIPT:-/usr/bin/Rscript}
D=$W/methylation/density; mkdir -p "$D"; cd "$D"
OUT=$REPO/analyses/12-methylation; mkdir -p "$OUT"
BED=$W/reference/genes.bed

log "mitochondrial and genome-wide unconverted-read QC"
python3 -I - "$REPO/metadata/samples.tsv" "$W/gate-b" "$OUT/mt_qc.tsv" <<'PY'
import sys, glob, subprocess

meta_path, gate_b, out_path = sys.argv[1:4]
rows = [l.rstrip("\n").split("\t") for l in open(meta_path)]
hdr = rows[0]
ix = {k: i for i, k in enumerate(hdr)}

out = []
for r in rows[1:]:
    s = r[ix["sample"]]
    bam = glob.glob(f"{gate_b}/{s}/pe/*_pe.deduplicated.bam")[0]
    p = subprocess.Popen(["samtools", "view", bam], stdout=subprocess.PIPE, text=True)
    tot_r = unconv_r = mt_tot = mt_unconv = 0
    mt_Z_all = mt_z_all = mt_Z_clean = mt_z_clean = 0
    for l in p.stdout:
        f = l.rstrip("\n").split("\t")
        tot_r += 1
        xm = next((t[5:] for t in f[11:] if t.startswith("XM:Z:")), "")
        H, h = xm.count("H"), xm.count("h")
        is_unconv = (H + h >= 10) and (H / (H + h) >= 0.5)
        if is_unconv:
            unconv_r += 1
        if f[2] == "NC_007175.2":
            mt_tot += 1
            Z, z = xm.count("Z"), xm.count("z")
            mt_Z_all += Z; mt_z_all += z
            if is_unconv:
                mt_unconv += 1
            else:
                mt_Z_clean += Z; mt_z_clean += z
    p.wait()
    pct = lambda a, b: f"{100*a/b:.2f}" if b else "NA"
    out.append([
        s, r[ix["treatment"]], r[ix["bucket"]], r[ix["mbd_library"]],
        tot_r, unconv_r, pct(unconv_r, tot_r),
        mt_tot, mt_unconv, pct(mt_unconv, mt_tot),
        pct(mt_Z_all, mt_Z_all + mt_z_all),
        pct(mt_Z_clean, mt_Z_clean + mt_z_clean),
    ])

with open(out_path, "w") as o:
    print("sample\ttreatment\tbucket\tmbd_library\tall_pe_reads\tall_unconv_reads\tall_unconv_pct\tmt_pe_reads\tmt_unconv_reads\tmt_unconv_pct\tmt_cpg_meth_pct_all\tmt_cpg_meth_pct_excl_unconv", file=o)
    for row in out:
        print(*row, sep="\t", file=o)
PY

log "counting deduplicated MBD fragments per gene"
printf 'sample\ttreatment\tbucket\tmbd_library\tpe_fragments\tse_reads\tnuclear_fragments\tmt_fragments\tgenic_fragments\tpct_genic\tmt_per_million\n' > "$OUT/mbd_density_samples.tsv"
printf 'sample\tgene\tlength_bp\tfragments\n' > gene_fragments.tsv

for s in $(all_samples); do
  if [ ! -f "$s.counts.tsv" ]; then
    pe_bam=$(ls "$W/gate-b/$s/pe/"*_pe.deduplicated.bam)
    # Bismark PE BAMs are queryname-ordered; emit one interval per concordant fragment
    bedtools bamtobed -bedpe -i "$pe_bam" 2>/dev/null \
      | awk -v OFS='\t' '$1==$4 && $1!="."{s=($2<$5?$2:$5); e=($3>$6?$3:$6); print $1,s,e}' > "$s.pe.bed"
    : > "$s.se.bed"
    for b in "$W/gate-b/$s/se/"*_bismark_bt2.deduplicated.bam; do
      [ -f "$b" ] || continue
      bedtools bamtobed -i "$b" | cut -f1-3 >> "$s.se.bed"
    done
    cat "$s.pe.bed" "$s.se.bed" | sort -k1,1 -k2,2n > "$s.frags.bed"
    awk '$1!="NC_007175.2"' "$s.frags.bed" > "$s.nuc.bed"
    # count fragments overlapping each nuclear gene
    bedtools intersect -a "$BED" -b "$s.nuc.bed" -c -sorted \
      | awk -v s="$s" -v OFS='\t' '$1!="NC_007175.2"{print s,$4,$3-$2,$8}' > "$s.counts.tsv"
    n_pe=$(wc -l < "$s.pe.bed")
    n_se=$(wc -l < "$s.se.bed")
    n_nuc=$(wc -l < "$s.nuc.bed")
    n_mt=$(awk '$1=="NC_007175.2"' "$s.frags.bed" | wc -l)
    n_gen=$(bedtools intersect -u -a "$s.nuc.bed" -b "$BED" -sorted | wc -l)
    printf '%s\t%s\t%s\t%s\t%s\n' "$n_pe" "$n_se" "$n_nuc" "$n_mt" "$n_gen" > "$s.totals.tsv"
    rm -f "$s.pe.bed" "$s.se.bed" "$s.frags.bed" "$s.nuc.bed"
  fi
  read -r n_pe n_se n_nuc n_mt n_gen < "$s.totals.tsv"
  pct_gen=$(awk -v a="$n_gen" -v b="$n_nuc" 'BEGIN{printf "%.2f", (b?100*a/b:0)}')
  mt_pm=$(awk -v a="$n_mt" -v b="$n_nuc" 'BEGIN{printf "%.1f", (b?1e6*a/(a+b):0)}')
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$s" "$(col "$s" treatment)" "$(col "$s" bucket)" "$(col "$s" mbd_library)" \
    "$n_pe" "$n_se" "$n_nuc" "$n_mt" "$n_gen" "$pct_gen" "$mt_pm" >> "$OUT/mbd_density_samples.tsv"
  cat "$s.counts.tsv" >> gene_fragments.tsv
done

log "MBD read-density models"
"$RS" "$REPO/code/raven/12b-mbd-density.R" "$REPO" "$W" "$D" "$OUT"
ssh "$GHOST" "mkdir -p $GPATH/methylation/density"
rsync -a gene_fragments.tsv mbd_density_logrpkm.tsv "$GANNET/methylation/density/"
log "MBD read-density check done: $OUT"
