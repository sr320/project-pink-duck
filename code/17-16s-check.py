# Phase 1, check of the rRNA community against 16S V6 from the same animals.
#   python3 -I code/17-16s-check.py <dir> analyses/14-rrna-community/community.tsv analyses/15-16s-check
# <dir> holds three files from hputnam/Cvir_Nut_Int (private; used with the Putnam lab's
# agreement) at commit e7fcd1939318e2c08451af8eddb6a5393c53b5b3:
#   output/16S_allv6/QIIME2/downstream-analysis/{feature-table-unfiltered,taxonomy}.tsv
#   metadata/PJ_V6Samples_Metadata.txt
# Bacteria only, chloroplast and mitochondria removed, 18 Northern gut samples, six buckets.
# Shares use two denominators: all bacterial reads, and only those assigned to a phylum, since
# the unassigned share itself differs between arms. p values: exact two-sided rank-sum. With
# three buckets per arm the smallest possible bucket-level p is 0.10. SILVA puts Mycoplasma in
# Firmicutes, so that row is not comparable with Bacillota in the rRNA table.
import sys, os, itertools, collections
D, COMM, OUT = sys.argv[1:4]
PH = {"Fusobacteriota": "Fusobacteriota", "Pseudomonadota": "Proteobacteria", "Actinomycetota": "Actinobacteriota",
      "Firmicutes_with_Mycoplasma": "Firmicutes", "Bacteroidota": "Bacteroidota", "Spirochaetota": "Spirochaetota",
      "Cyanobacteriota": "Cyanobacteria", "unassigned": "?"}
B = (7, 8, 9, 10, 11, 12); O = [f"BC.{b}.{i}" for b in B for i in (1, 2, 3)]
tax = {l.split("\t")[0]: l.split("\t")[1] for l in open(f"{D}/taxonomy.tsv")}
meta = {}
for l in open(f"{D}/PJ_V6Samples_Metadata.txt"):
    p = l.rstrip("\n").split("\t")
    if p[1].startswith("BC.") and p[2] == "gut": meta[p[0]] = p[1][:-1]
c = collections.defaultdict(collections.Counter)
with open(f"{D}/feature-table-unfiltered.tsv") as f:
    next(f); h = next(f).rstrip("\n").split("\t"); ix = [(i, meta[x]) for i, x in enumerate(h) if x in meta]
    for l in f:
        p = l.rstrip("\n").split("\t"); t = tax.get(p[0], "")
        if not t.startswith("d__Bacteria") or "Chloroplast" in t or "Mitochondria" in t: continue
        q = t.split("; "); ph = q[1][3:] if len(q) > 1 else "?"
        for i, o in ix:
            v = float(p[i]); c[o]["total"] += v; c[o][ph] += v
            if "Delftia" in t: c[o]["delftia"] += v
def ranks(v):
    s = sorted(v); return [s.index(x) + (s.count(x) + 1) / 2 for x in v]
def exact(v, e):
    k = ranks(v); e = list(e); mu = len(e) * (len(v) + 1) / 2; d = lambda s: abs(sum(k[i] for i in s) - mu)
    n = [d(s) >= d(e) - 1e-9 for s in itertools.combinations(range(len(v)), len(e))]; return sum(n) / len(n)
def rho(a, b):
    a, b = ranks(a), ranks(b); m = (len(a) + 1) / 2
    return sum((x - m) * (y - m) for x, y in zip(a, b)) / (sum((x - m) ** 2 for x in a) * sum((y - m) ** 2 for y in b)) ** .5
def share(o, k, assigned): return 100 * c[o][PH[k]] / (c[o]["total"] - (c[o]["?"] if assigned else 0))
R = [l.rstrip("\n").split("\t") for l in open(COMM)]; R = {r[0]: dict(zip(R[0], r)) for r in R[1:]}
S12 = [o for o in O if o in R]
os.makedirs(OUT, exist_ok=True)
with open(f"{OUT}/phylum_shares_16s.tsv", "w") as f:
    print("sample", "treatment", "bucket", "bacterial_reads", *PH, "Delftia", sep="\t", file=f)
    for o in O:
        b = int(o.split(".")[1])
        print(o, "enriched" if b > 9 else "control", b, int(c[o]["total"]), *[round(share(o, k, False), 2) for k in PH], round(100 * c[o]["delftia"] / c[o]["total"], 3), sep="\t", file=f)
with open(f"{OUT}/phylum_tests_16s.tsv", "w") as f:
    print("phylum", "denominator", *[f"mean_bucket{b}" for b in B], "p_18_oysters", "p_same_12_oysters", "p_6_buckets", "rho_with_rrna", sep="\t", file=f)
    for k in PH:
        for a in (False, True):
            if k == "unassigned" and a: continue
            v = [share(o, k, a) for o in O]; w = [share(o, k, a) for o in S12]; m = [sum(v[i:i + 3]) / 3 for i in range(0, 18, 3)]
            r = f"{rho(w, [float(R[o][k]) for o in S12]):.2f}" if k in R[S12[0]] else "NA"
            print(k, "assigned" if a else "all", *[round(x, 2) for x in m], *[f"{x:.4f}" for x in (exact(v, range(9, 18)), exact(w, range(6, 12)), exact(m, (3, 4, 5)))], r, sep="\t", file=f)
