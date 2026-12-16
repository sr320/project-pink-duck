#!/usr/bin/env bash
# Phase 1, exon usage (raven): reads per exon bin, then 22-exon-usage.R.
#   bash code/raven/22-exon-usage.sh
# DEXSeq is not installed on raven; limma diffSplice asks the same question of the same bins.
source "$(dirname "$0")/env.sh"
FC=${FEATURECOUNTS:-$(command -v featureCounts || echo /home/shared/subread-2.0.5-Linux-x86_64/bin/featureCounts)}
X=$W/exon-usage; mkdir -p "$X"; cd "$X"; OUT=$REPO/analyses/18-exon-usage; mkdir -p "$OUT"
# Cut all exons at every exon boundary; keep the pieces that belong to one gene only.
python3 -I - "$W/host-expression/exons.gtf" > bins.saf <<'P'
import sys, re, collections
ev = collections.defaultdict(list)
for l in open(sys.argv[1]):
    f = l.rstrip("\n").split("\t"); g = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
    ev[f[0], f[6]] += [(int(f[3]), 1, g), (int(f[4]) + 1, -1, g)]
n = collections.Counter(); print("GeneID\tChr\tStart\tEnd\tStrand")
for (c, st), e in sorted(ev.items()):
    e.sort(key=lambda t: t[0]); on = collections.Counter(); prev = None
    for pos, d, g in e:
        if prev is not None and pos - prev >= 10 and len(on) == 1:
            k = next(iter(on)); n[k] += 1; print(f"{k}:{n[k]:03d}", c, prev, pos - 1, st, sep="\t")
        on[g] += d
        if not on[g]: del on[g]
        prev = pos
P
log "$(($(wc -l < bins.saf) - 1)) exon bins"
if [ ! -f bins.done ]; then
  bams=(); for s in $(all_samples); do bams+=("$W/gate-a/$s/host.bam"); done
  "$FC" -T "$THREADS" -p --countReadPairs -s 2 -O -F SAF -a bins.saf -o bins.tsv "${bams[@]}" > bins.log 2>&1; touch bins.done
fi
log "exon usage models"; /usr/bin/Rscript "$REPO/code/raven/22-exon-usage.R" "$REPO" "$W"; log "exon usage done"
