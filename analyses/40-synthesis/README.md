# Phase 4 synthesis: what 12 oysters can and cannot say

Draft, 2026-12-16, for the data in hand. To be revised if the pooled gut metatranscriptomes arrive.
Figures are drawn by `code/40-figures.py` from the result tables in this repository.

## In short

The question was whether what gut bacteria do shapes the oyster's DNA methylation and gene expression. **The data give no support for it, and the central part could not be tested**, because the libraries hold too little bacterial mRNA to measure function.

- Which bacteria are present shows no link to host gene expression. A moderate link could have been missed.
- A faint link between bacteria and methylation disappears once tissue mixture is accounted for.
- No host gene responds to nutrient enrichment once relatedness and bucket are in the model.
- The clearest correlate of host expression is how related the oysters are.

![Summary of links](fig8_summary.png)

*Figure 8. Solid black: seen. Dashed: unclear. Solid grey: tested, not found. Dotted: could not be tested. Not drawn: captured-read methylation is lower in enriched oysters, which capture could explain (figure 5).*

## Verdict on each hypothesis

All five stay open: none was tested fully as written, and the tests that could be run had little power.

| | Hypothesis | Tested as written? | What the nearest test shows | What would settle it |
|---|---|---|---|---|
| H1 | Bacterial function varies among oysters and shifts with enrichment | No | Composition only. Actinomycetota are lower in all three enriched buckets than in all three controls (p = 0.10 with buckets as the unit, the lowest possible). Fusobacteriota are mostly one bucket. | The 12 pooled metatranscriptomes (6 buckets per arm over two sites) |
| H2 | Bacterial metabolite pathways covary with host one-carbon and epigenetic genes | No | With composition in place of function, no host gene set passes a 5 % false discovery rate (figure 4) | Bacterial function per oyster, in more oysters |
| H3 | Gene-body methylation covaries with the same bacterial modules, and with expression | Partly | Bacteria: no link that survives controls, by CpG methylation or MBD read density. Expression: more methylated genes are more expressed and steadier, but within a gene the link across oysters is weak or unexplained (below) | Capture-free methylation data with copy number |
| H4 | Methylation carries part of the bacteria-expression link | No | There is no bacteria-expression link to explain | H2 and H3 first |
| H5 | Host expression follows pathogens through immune genes | Partly | Immune genes follow neither *Vibrio* nor total bacterial load. Virulence genes and hemocytes could not be measured | Pathogen qPCR or histology |

## The evidence

![Design and depth](fig1_design_depth.png)

*Figure 1. Bacterial mRNA falls short of the 200,000 reads needed in every oyster, even at the upper bound (b). Methylation coverage is adequate (c). NS and DB are the RNA batches.*

![Bacterial community](fig2_bacterial_community.png)

*Figure 2. Vibrio's share falls with enrichment only because total bacterial rRNA rises about threefold; its load does not fall. 16S covers two more buckets than the RNA.*

![Layer concordance](fig3_layer_concordance.png)

*Figure 3. Do oysters of the same bucket that resemble each other in one layer also do so in another? The positive control, two views of the same bacteria, is found. Bacteria against host expression is not. Distances are by profile shape; p values are not corrected for the number of pairs.*

![Host gene sets](fig4_host_sets.png)

*Figure 4. Candidate host gene sets against bacterial measures. Nitric oxide genes come nearest, but there are four of them, and no set survives correction.*

![Treatment](fig5_treatment_confounding.png)

*Figure 5. (a) A simple treatment test finds 49 genes, but a pairing of buckets that ignores treatment finds 163. (b, c) Methylation and capture specificity both fall along the library order, in which all controls come first, so treatment and capture cannot be separated.*

![Methylation and expression](fig6_methylation_expression.png)

*Figure 6. (a, b) Between genes, methylation goes with higher and steadier expression. (c) Within genes, MBD read density follows expression, but mostly in genes whose density varies most between oysters.*

**The density result needs care.** MBD read density tracks expression within genes (mean r 0.14, p = 0.0008), and relatedness or tissue mixture does not remove it. Mean r climbs from 0.03 in the steadiest quarter of genes to 0.33 in the most variable, while the percentage of methylated CpGs barely follows expression (0.04, p = 0.09). An oyster with an extra gene copy, or haplotypes that map better to the reference, would show more DNA reads and more RNA reads without any change in methylation. The reads were mapped to the unmasked genome, which makes this more likely. We report the link as unexplained.

## Power statement

![Power](fig7_power.png)

*Figure 7. Links of known strength planted in the real data, 200 runs per point. Layer test: profile shape, alpha 5 %.*

1. **Bacteria against host, within buckets.** If bacteria explained half the variation in 30 % of genes, the layer test would find it about half the time. If the link touched 10 % of genes, about one time in five. Links become likely to be found only when bacteria explain about 70 % of the variation in 30 % of genes. The null result rules out a dominant effect, not a moderate one.
2. **A single pre-chosen pair of variables.** With bucket and batch in the model, 6 residual degrees of freedom remain, so a partial correlation must pass about 0.71 to reach p < 0.05, before any correction.
3. **Treatment.** Enrichment was applied to buckets. With buckets as the unit, the smallest possible two-sided exact p depends only on their number:

| Buckets per arm | 2 (RNA, methylation) | 3 (16S) | 4 | 5 | 6 |
|---|---|---|---|---|---|
| Smallest possible p | 0.33 | 0.10 | 0.029 | 0.008 | 0.002 |

   Sequencing the same 12 oysters deeper does not change this row. Four per arm is the bare minimum, and six leaves room for overlap between arms.

4. **Possible bias toward the null.** Relatedness was estimated from the same RNA reads as expression. If expression leaked into it, models that include it are conservative.

## Recommendation on sequencing

In order of value for this project:

1. **Get the pooled gut metatranscriptomes** (no new sequencing). They hold 11 to 76 M non-oyster pairs each. With six buckets per arm over two sites they can test H1, if both sites are analysed. They cannot test H2 to H4, because only four of those buckets have host data.
2. **New methylation libraries from remaining DNA, not deeper sequencing of the old ones.** This changes our earlier advice. The existing libraries were enriched by methyl-capture that varied in step with treatment, and more reads would keep that problem.
   - Method: EM-seq or WGBS without capture, in one batch, with treatments and buckets randomized over library order, and unmethylated and methylated spike-in controls.
   - Depth: about 15x of the 684 Mb genome needs 10 Gb, or 34 M mapped pairs of 2 x 150 bp. About half of the pairs mapped here, so plan for about 70 M pairs per oyster.
   - It also gives gene copy number and relatedness from DNA, which address the two weak points above.
3. **More buckets before more depth.** If oysters from other buckets were kept, RNA and DNA from at least two more buckets per arm would do more for treatment tests than any extra reads from these 12. Buckets 8 and 10, which already have 16S data, take the design to three per arm, still short of four.
4. **Bacterial function per oyster needs a new library type.** Matching 200,000 bacterial mRNA reads by depth alone would take 5 to 99 times the current sequencing (median 34). Host and bacterial rRNA depletion, or microbe-enriched gut contents, is the realistic route. Extraction and library blanks are essential, given the *Delftia* DNA in every library here.

None of this shows cause. That needs manipulation: supplementing butyrate or folate, or disturbing the gut bacteria, with sampling over time.

## Still open

- Which MBD libraries were captured together? "Library order" here is the HPB number, not a confirmed capture date.
- Does the density-expression link survive mapping to the haplotig-masked genome, as the plan intended? Not run; the masked sequence is needed.
- Is there DNA or tissue left from these or other buckets?
- Were blanks sequenced, and were histology or pathogen qPCR recorded?

Depth and cost figures should be checked with the sequencing facility before they go into a proposal.
