#!/usr/bin/env python3
"""Phase 4: draft manuscript figures, from the committed result tables only.

    python3 code/40-figures.py          # from the repo root; needs matplotlib 3.7+, pandas, numpy

Writes PNG and PDF to analyses/40-synthesis/. Every value plotted is read from analyses/ or metadata/.
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

R = Path(__file__).resolve().parent.parent
A, OUT = R / "analyses", R / "analyses" / "40-synthesis"
CON, ENR, INK, SUB, GRID, AXIS = "#2a78d6", "#eb6834", "#191919", "#666666", "#e7e7e7", "#c2c2c2"
ARM = {"control": CON, "enriched": ENR}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"], "font.size": 8, "axes.titlesize": 9, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.edgecolor": AXIS, "axes.labelcolor": SUB, "xtick.color": SUB, "ytick.color": SUB, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "axes.axisbelow": True,
                     "pdf.fonttype": 42, "savefig.dpi": 200, "figure.constrained_layout.use": True})
read = lambda p: pd.read_csv(A / p, sep="\t")
DOT = dict(s=42, edgecolor="white", linewidth=1.2, zorder=3)


def save(fig, name):
    for e in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{e}", metadata={"CreationDate": None} if e == "pdf" else None)
    plt.close(fig)


def arms(fig):
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=k, markersize=6) for k, c in ARM.items()], loc="outside lower center", ncol=2, frameon=False)


def ref(ax, v, text, x=True):
    (ax.axvline if x else ax.axhline)(v, color=SUB, lw=1.2, ls=(0, (5, 3)), zorder=1)
    if x:
        ax.text(v, 1.0, text + " ", transform=ax.get_xaxis_transform(), ha="right", va="bottom", color=SUB, fontsize=7)


def by_bucket(ax, d, col, buckets, title, ylab, log=False):
    for i, b in enumerate(buckets):
        q = d[d.bucket == b].sort_values(col)
        ax.scatter(i + np.linspace(-.18, .18, len(q)), q[col], color=ARM[q.treatment.iloc[0]], **DOT)
        ax.plot([i - .3, i + .3], [q[col].mean()] * 2, color=INK, lw=1.2, zorder=2)
    ax.set_xticks(range(len(buckets)), buckets); ax.set_xlabel("bucket"); ax.set_ylabel(ylab); ax.set_title(title); ax.grid(axis="x", visible=False)
    if log: ax.set_yscale("log")
    else: ax.set_ylim(bottom=0)


s = pd.read_csv(R / "metadata/samples.tsv", sep="\t")

# 1. design and depth
g, st, gb = read("00-gates/gate_a.tsv"), read("13-bacterial-function/strand.tsv"), read("00-gates/gate_b.tsv")
fig, ax = plt.subplots(1, 3, figsize=(7.4, 3.5), sharey=True); y = np.arange(len(s))[::-1]; col = s.treatment.map(ARM)
d = s.merge(st, on="sample", suffixes=("", "_s")).merge(gb, on="sample", suffixes=("", "_b")).set_index("sample").loc[s["sample"]]
ax[0].barh(y, s.rna_pairs / 1e6, color=col, height=.6); ax[0].set_title("a  RNA-seq depth\n"); ax[0].set_xlabel("read pairs (M)")
ax[0].set_yticks(y, s["sample"] + " (" + s.rna_batch + ")")
ax[1].hlines(y, d.other_bacteria_rna_est, d.other_bacteria_rna_max, color=AXIS, lw=2); ax[1].scatter(d.other_bacteria_rna_est, y, color=col, **DOT)
ax[1].set_xscale("log"); ax[1].set_xlim(1e3, 4e5); ref(ax[1], 2e5, "needed: 200,000"); ax[1].set_title("b  Bacterial mRNA\n"); ax[1].set_xlabel("reads, estimate to maximum")
ax[2].barh(y, d.genes_ge_min, color=col, height=.6); ax[2].set_title("c  Methylation coverage\n"); ax[2].set_xlabel("genes with 20+ CpG calls")
for a in ax: a.grid(axis="y", visible=False)
arms(fig); save(fig, "fig1_design_depth")

# 2. community
c, p16 = read("14-rrna-community/community.tsv"), read("15-16s-check/phylum_shares_16s.tsv")
c["vibrio_load"] = c.per_million_clean_pairs * c.Vibrio / 100
for q in ("Fusobacteriota", "Actinomycetota"): p16[q] = 100 * p16[q] / (100 - p16.unassigned)
fig, ax = plt.subplots(2, 4, figsize=(7.6, 4.6)); B4, B6 = [7, 9, 11, 12], [7, 8, 9, 10, 11, 12]
by_bucket(ax[0, 0], c, "Fusobacteriota", B4, "a  Fusobacteriota\n    rRNA (active)", "% of bacterial rRNA"); by_bucket(ax[0, 1], p16, "Fusobacteriota", B6, "b  Fusobacteriota\n    16S (present)", "% of assigned 16S")
by_bucket(ax[0, 2], c, "Actinomycetota", B4, "c  Actinomycetota\n    rRNA (active)", "% of bacterial rRNA"); by_bucket(ax[0, 3], p16, "Actinomycetota", B6, "d  Actinomycetota\n    16S (present)", "% of assigned 16S")
c["load_k"] = c.per_million_clean_pairs / 1e3
by_bucket(ax[1, 0], c, "load_k", B4, "e  Bacterial rRNA load", "thousand per M clean pairs"); by_bucket(ax[1, 1], c, "Vibrio", B4, "f  Vibrio share", "% of bacterial rRNA")
by_bucket(ax[1, 2], c, "vibrio_load", B4, "g  Vibrio load", "pairs per M clean pairs"); ax[1, 3].axis("off")
ax[1, 3].text(0, .95, "One dot per oyster;\nline = bucket mean.\n\nVibrio's share is lower in\nenriched oysters (f) because\ntotal bacterial rRNA is\nhigher (e). Its load is\nnot lower (g).", va="top", color=SUB, transform=ax[1, 3].transAxes)
arms(fig); save(fig, "fig2_bacterial_community")

# 3. concordance between layers, within buckets
L, dl = read("30-integration/layer_concordance.tsv"), read("32-density-checks/density_layers.tsv")
short = {"bacteria (rRNA)": "bacteria, rRNA", "bacteria (16S)": "bacteria, 16S", "host expression": "expression", "host methylation": "CpG methylation"}
rows = [(f"{short[r.layer_1]} – {short[r.layer_2]}", r.p_shape, r.p_shape_tissue, r.role) for r in L.itertuples()]
rows += [(f"{short[r.layer]} – MBD density", r.p_shape, r.p_shape_tissue, "added") for r in dl.itertuples()]
grp = lambda n: 0 if n.startswith("bacteria, rRNA – bacteria") else 1 if n.startswith("bacteria") else 2
rows.sort(key=lambda r: grp(r[0])); yy, z = [], 0.
for i, r in enumerate(rows): z -= 1 + (.9 if i == 0 or grp(r[0]) != grp(rows[i - 1][0]) else 0); yy.append(z)
fig, ax = plt.subplots(figsize=(6.6, 4.1))
for (n, p1, p2, _), q in zip(rows, yy):
    ax.plot([p1, p2], [q, q], color=AXIS, lw=1.5, zorder=2); ax.scatter(p1, q, color=INK, **DOT); ax.scatter(p2, q, color="white", s=34, edgecolor=INK, linewidth=1.3, zorder=3)
ax.set_xscale("log"); ax.set_xlim(1.05, 5e-4); ax.set_yticks(yy, [r[0] for r in rows]); ax.grid(axis="y", visible=False); ref(ax, .05, "p = 0.05")
for g0, t in enumerate(("Positive control", "Bacteria against the host", "Within the host")): ax.text(1.0, max(q for q, r in zip(yy, rows) if grp(r[0]) == g0) + .55, t, color=SUB, fontsize=7.5, style="italic", va="bottom")
ax.set_ylim(min(yy) - .6, 0); ax.set_xlabel("permutation p (1,296 within-bucket shuffles; stronger link to the right)"); ax.set_title("Which layers vary together among oysters of the same bucket?\n")
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=INK, label="bucket and batch removed"), Line2D([], [], marker="o", ls="", markerfacecolor="white", color=INK, label="tissue mixture removed too")], loc="outside lower center", ncol=2, frameon=False)
save(fig, "fig3_layer_concordance")

# 4. candidate host gene sets against bacterial measures
gs = read("31-sensitivity/gene_sets.tsv"); P = list(dict.fromkeys(gs.predictor)); S = list(dict.fromkeys(gs.set))
names = {"Vibrio_rRNA_load": "Vibrio load", "Vibrio_rRNA_CLR": "Vibrio, rRNA (CLR)", "Vibrio_16S_CLR": "Vibrio, 16S (CLR)", "bacterial_load": "bacterial load", "community_PC1": "community axis 1"}
div = LinearSegmentedColormap.from_list("d", ["#0f4a96", "#519ced", "#efefef", "#eb6263", "#9c1f20"])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.9), sharey=True); lim = np.ceil(gs[gs.model.isin(["batch", "batch + relatedness"])].mean_t.abs().max() * 10) / 10
for a, m, t in zip(ax, ("batch", "batch + relatedness"), ("a  Batch in the model", "b  Batch and relatedness")):
    q = gs[gs.model == m]; M = q.pivot(index="set", columns="predictor", values="mean_t").loc[S, P]; pv = q.pivot(index="set", columns="predictor", values="p_shuffled_oysters").loc[S, P]
    im = a.pcolormesh(M.values, cmap=div, vmin=-lim, vmax=lim, edgecolor="white", linewidth=1.5); a.invert_yaxis()
    for i, j in zip(*np.where(pv.values < .05)): a.text(j + .5, i + .5, f"{pv.values[i, j]:.2g}", ha="center", va="center", fontsize=6.5, color="white" if abs(M.values[i, j]) > .6 * lim else INK)
    a.set_xticks(np.arange(len(P)) + .5, [names.get(x, x) for x in P], rotation=40, ha="right"); a.set_yticks(np.arange(len(S)) + .5, [f"{x} ({n})" for x, n in zip(S, gs.drop_duplicates('set').genes)]); a.set_title(t); a.grid(False); a.tick_params(length=0)
    for k in a.spines.values(): k.set_visible(False)
cb = fig.colorbar(im, ax=ax, shrink=.7, pad=.02); cb.set_label("mean t of the set's genes"); cb.outline.set_visible(False)
fdr = gs.fdr.min(); fig.supxlabel(f"Numbers: uncorrected p below 0.05. No set passes a 5 % false discovery rate (lowest {fdr:.2f}).", fontsize=7.5, color=SUB); save(fig, "fig4_host_sets")

# 5. treatment, against the two bucket pairings that ignore it, and library order
sp, us, md = read("17-host-models/de_by_split.tsv"), read("18-exon-usage/usage_by_split.tsv"), read("12-methylation/mbd_density_samples.tsv")
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.9), width_ratios=[1.25, 1, 1]); lab = ["treatment\n7+9 v 11+12", "7+11 v 9+12", "7+12 v 9+11"]; x = np.arange(3)
for off, cl, cc, t in ((-.17, "deseq2", SUB, "treatment only"), (.17, "limma_related_bucket", INK, "+ relatedness, bucket")):
    b = ax[0].bar(x + off, sp[cl], .3, color=cc if cl != "deseq2" else AXIS, label=t); ax[0].bar_label(b, fontsize=7, color=INK)
ax[0].set_xticks(x, lab, fontsize=6.5); ax[0].set_ylabel("genes at FDR 5 %"); ax[0].set_title("a  Expression by pairing"); ax[0].legend(frameon=False, fontsize=7, loc="upper left"); ax[0].set_ylim(0, 215); ax[0].grid(axis="x", visible=False)
o = np.arange(1, 13); d = gb.assign(n=gb.mbd_library.str[3:].astype(int)).sort_values("n"); m2 = md.assign(n=md.mbd_library.str[3:].astype(int)).sort_values("n")
ax[1].scatter(d.n, d.pct_cpg_meth, color=d.treatment.map(ARM), **DOT); ax[1].set_title("b  Captured CpG methylation"); ax[1].set_ylabel("% of CpG calls")
ax[2].scatter(m2.n, m2.pct_genic, color=m2.treatment.map(ARM), **DOT); ax[2].set_title("c  Capture specificity"); ax[2].set_ylabel("% of fragments in genes")
for a in ax[1:]: a.set_xticks([1, 3, 6, 9, 12]); a.set_xlabel("MBD library number")
arms(fig); save(fig, "fig5_treatment_confounding")

# 6. methylation and expression
de, wi = read("12-methylation/methylation_by_expression.tsv"), read("32-density-checks/density_within_genes.tsv")
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.9), width_ratios=[1, 1, 1.35])
for a, cl, t, yl in ((ax[0], "mean_expression_vst", "a  Between genes: level", "mean expression (vst)"), (ax[1], "residual_sd", "b  Between genes: spread", "expression SD, level removed")):
    a.plot(de.methylation_decile, de[cl], color=INK, lw=2); a.scatter(de.methylation_decile, de[cl], color=INK, **DOT); a.set_title(t); a.set_ylabel(yl); a.set_xlabel("methylation decile"); a.set_xticks([1, 4, 7, 10])
pick = [("density, all genes", "density v expression", "all"), ("  + relatedness", "density v expression, relatedness in model", "all")] + [(f"density, quartile {i}", "density v expression", f"density variability quartile {i}") for i in range(1, 5)] + [("CpG %, all genes", "CpG % v expression", "all")]
v = [wi[(wi.comparison == b) & (wi.genes == cc)].iloc[0] for _, b, cc in pick]; y = np.arange(len(v))[::-1]
bb = ax[2].barh(y, [q.mean_r for q in v], .6, color=[INK if q.p_mean_r < .05 else AXIS for q in v]); ax[2].bar_label(bb, [f"{q.mean_r:.2f}" for q in v], padding=2, fontsize=7)
ax[2].set_yticks(y, [k for k, _, _ in pick]); ax[2].set_title("c  Within genes, across oysters"); ax[2].set_xlabel("mean correlation with expression"); ax[2].grid(axis="y", visible=False); ax[2].margins(x=.15)
fig.supxlabel("c: bucket and batch removed. Quartiles run from steadiest (1) to most variable (4) MBD density. Dark bars: p < 0.05 by within-bucket shuffling.", fontsize=7, color=SUB); save(fig, "fig6_methylation_expression")

# 7. power
pw = read("31-sensitivity/power.tsv"); fig, ax = plt.subplots(1, 2, figsize=(6.4, 3), sharey=True)
for a, sh, t in zip(ax, (.1, .3), ("a  Link affects 10 % of genes", "b  Link affects 30 % of genes")):
    q = pw[pw.share_of_genes == sh]
    for cl, k, ls in (("power_shape", "layer test", "-"), ("power_any_gene_fdr05", "any single gene, FDR 5 %", (0, (1.5, 1.5)))):
        a.plot(q.r2_per_gene, q[cl], color=INK, lw=2, ls=ls, label=k); a.scatter(q.r2_per_gene, q[cl], color=INK, **DOT)
    ref(a, .8, "", x=False); a.text(0, .815, "80 %", color=SUB, fontsize=7); a.set_title(t); a.set_xlabel("share of each gene's variation explained"); a.set_ylim(0, 1.05); a.set_xticks([0, .3, .5, .7, .9])
ax[0].set_ylabel("chance of finding the link"); fig.legend(*ax[0].get_legend_handles_labels(), loc="outside lower center", ncol=2, frameon=False); save(fig, "fig7_power")

# 8. summary of links
fig, ax = plt.subplots(figsize=(7.2, 3.5)); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(.6, 5); ax.grid(False)
box = {"N": (1.2, 2.9, "Nutrient\nenrichment"), "C": (4.1, 4.4, "Gut bacteria:\nwhich are present"), "F": (4.1, 1.3, "Gut bacteria:\nwhat they do"), "E": (8.4, 4.4, "Host gene\nexpression"), "M": (8.4, 1.3, "Host DNA\nmethylation")}
for x0, y0, t in box.values(): ax.text(x0, y0, t, ha="center", va="center", fontsize=8.5, bbox=dict(boxstyle="round,pad=.55", fc="#f9f9f9", ec=AXIS))
STY = {"seen": dict(color=INK, lw=2.2), "unclear": dict(color=SUB, lw=1.8, ls=(0, (5, 3))), "none": dict(color=AXIS, lw=1.8), "untested": dict(color=AXIS, lw=1.8, ls=(0, (1, 2.5)))}
def link(a0, b0, k, t, xy, sh=24): ax.annotate("", b0, a0, arrowprops=dict(arrowstyle="-|>", shrinkA=0, shrinkB=0, mutation_scale=11, **STY[k])); ax.text(*xy, t, fontsize=7, color=SUB, ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1))
link((2.05, 3.35), (2.95, 4.1), "seen", "Actinomycetota lower\n(3 v 3 buckets, p = 0.10)", (1.45, 4.05)); link((2.05, 2.45), (2.95, 1.6), "untested", "too little\nbacterial mRNA", (1.75, 1.75))
link((5.3, 4.5), (7.5, 4.5), "none", "no link found", (6.4, 4.75)); link((5.3, 4.0), (7.5, 1.8), "unclear", "hint, lost with\ntissue mixture", (5.6, 3.15))
link((5.3, 1.75), (7.5, 4.0), "untested", "", (7, 3)); link((5.3, 1.2), (7.5, 1.2), "untested", "not tested", (6.4, .95)); link((8.4, 1.95), (8.4, 3.75), "unclear", "read density only;\ncopy number or\nmapping possible", (9.25, 2.85))
ax.legend(handles=[Line2D([], [], label=t, **STY[k]) for k, t in (("seen", "seen"), ("unclear", "unclear"), ("none", "tested, not found"), ("untested", "could not be tested"))], loc="lower left", ncol=4, frameon=False, bbox_to_anchor=(0, -.12))
ax.set_title("What these 12 oysters can and cannot say"); save(fig, "fig8_summary")
print("figures written to", OUT)
