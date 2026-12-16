# Phase 1, bacterial function (raven): are the bacterial protein hits RNA or contaminating DNA?
#   python3 -I code/raven/15-bacterial-strand.py <dir with *.proteins.tsv> <eggnog.taxa.db> <outdir> [top]
#
# The libraries are reverse-stranded: read 1 of a transcript matches its protein on a reverse
# frame. Mollusc proteins (Aplysia) give about 0.1 % forward-frame reads, so a group near 50 % is DNA.
# The animal total is higher because some animal entries (Pantholops) are bacterial contamination.
# RNA reads are estimated per group as reads - 2 x forward reads (DNA contributes equally to
# both frames); the maximum counts every reverse-frame read as RNA. Groups:
#   Burkholderiales   Delftia and relatives, Cupriavidus
#   rRNA-like ORFs    spurious proteins annotated on rRNA genes, which collect leftover rRNA:
#                     called when a protein holds > 0.2 % of an oyster's bacterial reads outside
#                     Burkholderiales at >= 98 % identity and it is not single-stranded (> 10 % forward)
#   antisense ORFs    proteins with 5+ reads of which > 90 % are forward: no transcript of the
#                     protein can give that, and left in they would cancel real RNA in the estimate
#   other bacteria    everything else in Bacteria
import sys, os, glob, sqlite3, collections
P, DB, OUT = sys.argv[1:4]; TOP = int(sys.argv[4]) if len(sys.argv) > 4 else 0
SAMPLES = [f"BC.{b}.{i}" for b in (7, 9, 11, 12) for i in (1, 2, 3)]
db = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
lin, name = {}, {}
for t, n, tr in db.execute("select taxid, spname, track from species"):
    name[t] = n; lin[t] = tr
merged = dict(db.execute("select taxid_old, taxid_new from merged"))
def group(t):
    tr = "," + (lin.get(t) or lin.get(merged.get(t), "")) + ","
    if ",80840," in tr: return "Burkholderiales"
    if ",2," in tr: return "bacteria"
    if ",33208," in tr: return "animal"
    return "other"
cache = {}
rows, taxa = [], collections.defaultdict(list)
have = sorted(os.path.basename(f)[:-len(".proteins.tsv")] for f in glob.glob(f"{P}/*.proteins.tsv"))
for s in [x for x in SAMPLES if x in have] + [x for x in have if x not in SAMPLES]:
    f = f"{P}/{s}.proteins.tsv"
    if not os.path.exists(f): continue
    recs = []
    for l in open(f):
        p, n, fw, pid = l.rstrip("\n").split("\t"); t = int(p.split(".")[0])
        if t not in cache: cache[t] = group(t)
        recs.append([p, t, int(n), int(fw), float(pid), cache[t]])
    nb = sum(r[2] for r in recs if r[5] == "bacteria")
    g = collections.defaultdict(lambda: [0, 0, 0]); tx = collections.defaultdict(lambda: [0, 0, 0])
    for r in recs:
        if r[5] == "bacteria":
            r[5] = "antisense" if r[2] >= 5 and r[3] > 0.9 * r[2] else "rrna_like" if r[2] > 0.002 * nb and r[4] >= 98 and r[3] > 0.1 * r[2] else "other_bacteria"
        for k, d in ((r[5], g), (r[1], tx)):
            if d is tx and r[5] != "other_bacteria": continue
            d[k][0] += r[2]; d[k][1] += r[3]; d[k][2] += 1
    delf = [sum(r[i] for r in recs if r[1] == 398578) for i in (2, 3)]
    ob = g["other_bacteria"]
    pct = lambda a, b: f"{100*a/b:.1f}" if b else "NA"
    an = g["animal"]
    rows.append([s, ("control" if s[3] in "79" else "enriched") if s in SAMPLES else "NA", sum(r[2] for r in recs), an[0], pct(an[1], an[0]),
                 delf[0], pct(delf[1], delf[0]), g["Burkholderiales"][0], pct(g["Burkholderiales"][1], g["Burkholderiales"][0]),
                 g["rrna_like"][0], g["antisense"][0], ob[0], pct(ob[1], ob[0]), max(0, ob[0] - 2 * ob[1]), ob[0] - ob[1], ob[2]])
    for t, v in tx.items(): taxa[t].append((s, *v))
    if TOP:
        print(s, "rRNA-like:", [(r[0], r[2], round(r[3] / r[2], 2)) for r in sorted(recs, key=lambda r: -r[2]) if r[5] == "rrna_like"][:6])
        print("   top other taxa:", [(name.get(t, t), v[0], round(v[1] / v[0], 2), v[2]) for t, v in sorted(tx.items(), key=lambda z: -z[1][0])[:TOP]])
        print("   top single-stranded taxa:", [(name.get(t, t), v[0] - 2 * v[1], v[2]) for t, v in sorted(tx.items(), key=lambda z: -(z[1][0] - 2 * z[1][1]))[:TOP]])
        print("   top proteins:", [(r[0], r[2], round(r[3] / r[2], 2), round(r[4])) for r in sorted(recs, key=lambda r: -r[2]) if r[5] == "other_bacteria"][:8])
os.makedirs(OUT, exist_ok=True)
with open(f"{OUT}/strand.tsv", "w") as o:
    print("sample treatment reads_with_hit animal_reads animal_pct_forward delftia_reads delftia_pct_forward burkholderiales_reads burkholderiales_pct_forward rrna_like_reads antisense_orf_reads other_bacteria_reads other_bacteria_pct_forward other_bacteria_rna_est other_bacteria_rna_max other_bacteria_proteins".replace(" ", "\t"), file=o)
    for r in rows: print(*r, sep="\t", file=o)
