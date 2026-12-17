# Phase 2 input: 16S V6 reads per genus for the 12 oysters that have RNA-seq and MBD-BS.
#   python3 -I code/30-16s-genera.py <dir with the files of code/17-16s-check.py> <out.tsv>
# The table is a working file and is not committed (source repository is private).
import sys, collections
D, OUT = sys.argv[1:3]; O = [f"BC.{b}.{i}" for b in (7, 9, 11, 12) for i in (1, 2, 3)]
tax = {l.split("\t")[0]: l.split("\t")[1] for l in open(f"{D}/taxonomy.tsv")}; meta = {}
for l in open(f"{D}/PJ_V6Samples_Metadata.txt"):
    p = l.rstrip("\n").split("\t")
    if p[2] == "gut" and p[1][:-1] in O: meta[p[0]] = p[1][:-1]
c = collections.defaultdict(collections.Counter)
with open(f"{D}/feature-table-unfiltered.tsv") as f:
    next(f); ix = [(i, meta[x]) for i, x in enumerate(next(f).rstrip("\n").split("\t")) if x in meta]
    for l in f:
        p = l.rstrip("\n").split("\t"); t = tax.get(p[0], "")
        if not t.startswith("d__Bacteria") or "Chloroplast" in t or "Mitochondria" in t: continue
        q = t.split("; ")
        if len(q) < 2: continue
        k = ";".join(q[1:6]).replace(" ", "_")
        for i, o in ix: c[k][o] += float(p[i])
with open(OUT, "w") as f:
    print("genus", *O, sep="\t", file=f)
    for k in sorted(c):
        if sum(c[k].values()) > 0: print(k, *[int(c[k][o]) for o in O], sep="\t", file=f)
