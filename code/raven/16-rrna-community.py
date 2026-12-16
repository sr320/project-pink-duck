# Phase 1, community from rRNA reads: Kraken2 reports of the rRNA pairs, one row per oyster.
#   python3 -I code/raven/16-rrna-community.py <rrna-taxa dir> analyses/00-gates/gate_a.tsv analyses/14-rrna-community
# Phylum shares are percentages of the pairs placed in Bacteria. Genus calls from rRNA against
# the Kraken2 standard database are approximate, so tests are at phylum level only.
# Test: exact two-sided rank-sum over all 924 splits of 12 oysters into 6 + 6, Benjamini-Hochberg
# over the phyla listed. Oysters share buckets (two per arm), so these p values are optimistic.
import sys, os, itertools
D, GATE, OUT = sys.argv[1:4]
PHY = "Pseudomonadota Fusobacteriota Mycoplasmatota Bacteroidota Bacillota Actinomycetota Cyanobacteriota Spirochaetota".split()
GEN = "Delftia Vibrio".split()
gate = [l.rstrip("\n").split("\t") for l in open(GATE)]
clean = {r[0]: int(r[gate[0].index("clean_pairs")]) for r in gate[1:]}
batch = {r[0]: r[gate[0].index("rna_batch")] for r in gate[1:]}
S = [f"BC.{b}.{i}" for b in (7, 9, 11, 12) for i in (1, 2, 3)]
rows = []
for s in S:
    d = {}
    for l in open(f"{D}/{s}.report"):
        p = l.rstrip("\n").split("\t"); d.setdefault((p[3], p[5].strip()), int(p[1]))
    b = d[("D", "Bacteria")]
    rows.append([s, "control" if s[3] in "79" else "enriched", s.split(".")[1], batch[s], b, round(1e6 * b / clean[s])]
                + [round(100 * d.get(("P", x), 0) / b, 2) for x in PHY] + [round(100 * d.get(("G", x), 0) / b, 3) for x in GEN])
os.makedirs(OUT, exist_ok=True)
H = ["sample", "treatment", "bucket", "rna_batch", "bacterial_rrna_pairs", "per_million_clean_pairs"] + PHY + GEN
with open(f"{OUT}/community.tsv", "w") as o:
    for r in [H] + rows: print(*r, sep="\t", file=o)
def ranks(v):
    q = sorted(v); return [q.index(x) + (q.count(x) + 1) / 2 for x in v]
res = []
for x in ["per_million_clean_pairs"] + PHY:
    v = [r[H.index(x)] for r in rows]; k = ranks(v); dev = lambda c: abs(sum(k[i] for i in c) - 39)
    obs = dev(range(6)); c = list(itertools.combinations(range(12), 6))
    m = [sum(v[i:i + 3]) / 3 for i in (0, 3, 6, 9)]
    res.append([x] + [round(y, 2) for y in m] + [sum(dev(i) >= obs - 1e-9 for i in c) / len(c)])
fam = sorted(res[1:], key=lambda r: r[-1]); q = 1
for i in range(len(fam) - 1, -1, -1): q = min(q, fam[i][5] * len(fam) / (i + 1)); fam[i].append(f"{q:.3f}")
res[0].append("NA")
with open(f"{OUT}/phylum_tests.tsv", "w") as o:
    print("measure mean_bucket7 mean_bucket9 mean_bucket11 mean_bucket12 p_exact padj_phyla".replace(" ", "\t"), file=o)
    for r in res: r[5] = f"{r[5]:.4f}"; print(*r, sep="\t", file=o)
