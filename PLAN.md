# Analysis plan: do bacterial function and metabolites shape oyster epigenetics and gene expression?

Dataset: NCBI BioProject PRJNA899931, "Point Judith Oyster Nutrition" (*Crassostrea virginica* gut, nutrient-enriched vs. ambient).
Companion material: `hputnam/Cvir_Nut_Int` (private; used with the Putnam lab's agreement), Stevick (2019) dissertation Ch. 3, Hamilton (2018) thesis and Hamilton et al. (2026) MEPS supplement, and the draft manuscript outline.

## 1. What the data can and cannot support

### What is in hand

| Layer | Source | Samples | Notes |
|---|---|---|---|
| Host + microbial RNA | PRJNA899931, 12 RNA-seq runs | 12 gut samples | Zymo RiboFree **total** RNA (not poly-A selected), 2x101 bp. Two batches: "NS" 34–48 M pairs, "DB" 11–13 M pairs. |
| Host DNA methylation | PRJNA899931, 12 Bisulfite-Seq runs | same 12 | MBD enrichment + Pico Methyl-Seq, 2x300 bp, **0.86–1.5 M pairs per sample**. |
| 16S V6 amplicons | Stevick's deposit; processed tables in the repo (`output/16S_allv6`) | same 12 individuals (BC.7.1g … BC.12.3g) plus 6 more Northern gut samples | ASV table, taxonomy and tree already built. |
| 16S V4V5 (gut) | repo `output/16S_gutv4v5` | to be confirmed | Only denoising outputs are in the repo. |
| Bucket-level gut metatranscriptomes | Stevick (2019) Ch. 3; read statistics in `metadata/metatranscriptome_pools.tsv` | one pool per bucket: all 6 Northern and 6 Southern buckets | Equimolar RNA pools, Ribo-Zero Gold (Epidemiology), TruSeq, NovaSeq S4 2x150 bp at Yale; 36 pools in all (gut, inner shell, outer shell); 24–77 M QC pairs per gut pool. Each pool is the RNA of the same three oysters per bucket. Only 2–56% of reads map to oyster. Not public: PRJNA599137 holds only the 12 individual libraries again. |
| Per-oyster size | `metadata/samples.tsv` | same 12 | Mass, width and length at sampling. |
| Environment / phenotype | repo `metadata/PJ_V6Samples_Metadata.tsv` | per bucket | Growth, biomass, mortality, N2 and N2O flux at 18 and 24 °C, August NH4/NO3/NO2. |

The 12 animals are 3 oysters from each of 4 buckets at the Northern site (Billington Cove): buckets 7 and 9 ambient, 11 and 12 enriched with Milorganite, deployed June–August 2017.

### Experimental design

From Hamilton (2018), Stevick (2019), the Putnam lab repository and the experiment schematic deck.

- **Animals.** Farmed juvenile *C. virginica* (about 3.5 cm) bought from a farm in Point Judith Pond, Rhode Island.
- **Site.** Billington Cove, at the head of Point Judith Pond (the "Northern" site, 41°25'17"N 71°30'09"W). It is the warmer, fresher, higher-chlorophyll, lower-oxygen and higher-nitrogen end of the pond. A second, Southern site (Bluff Hill Cove) was part of the field study but is not in this BioProject.
- **Units.** Six mesh-sided 5-gallon buckets at the site, 30 oysters each: three ambient (7, 8, 9) and three enriched (10, 11, 12).
- **Treatment.** Milorganite slow-release fertilizer pellets, aiming for 20 µM added inorganic nitrogen (about 2% phosphorus).
- **Layout.** Buckets of the same treatment sat about 1 m apart; the two treatment groups sat about 10 m apart, to keep fertilizer out of the ambient buckets. Treatment is therefore confounded with position.
- **Duration.** Deployed 8 June 2017; sampled for molecular work in August 2017; gas-flux incubations on 5 September 2017.
- **Sampling.** Three oysters per bucket; a gut-tissue piece of more than 30 mg from a consistent location, into RNAlater. DNA and RNA were co-extracted from the same piece, so all three assays describe the same tissue sample.
- **Assays.** 16S V6 on all 18 Northern gut samples. RNA-seq and MBD-BS on 12 of them: buckets 7 and 9 (ambient) and 11 and 12 (enriched). Buckets 8 and 10 have 16S only.
- **Bucket-level covariates.** Growth, biomass, mortality, N2 and N2O flux at 18 and 24 °C, and August NH4, NO3 and NO2 at high and low tide.
- **Tissue.** "Gut" is a mixture: in rough order of abundance, epithelium, digestive diverticula, connective tissue, mucous cells, algal food, hemocytes and gonad.

The deck's conceptual model has two tracks, and this plan keeps both:

1. **Methylation and expression within the host:** gene-body methylation, and its relationship to the amount and the variation of expression.
2. **Bacteria, expression and methylation,** by two routes:
   - *Pathogen route.* More nutrients shift the community toward pathogenic members, which draw a host defence response.
   - *Metabolite route.* The nutrient-driven shift changes holobiont metabolic pathways, which could supply cofactors that influence methylation.

The deck expects the RNA-seq to carry immune signal (especially from hemocytes), digestion, and most other processes including reproduction.

### Constraints that shape the design

1. **True replication is 2 buckets per treatment.** Oysters within a bucket are pseudo-replicates for the treatment effect. The treatment contrast alone cannot carry the hypothesis.
2. **The enrichment contrast was weak in the water.** August NH4 at high tide was 38–40 µM in enriched buckets and 39–55 µM in ambient ones (repo metadata). The 16S community still differs by treatment (PERMANOVA R² = 0.18, p = 0.002, n = 18).
3. **The MBD-BS data are extremely shallow.** The repo's Bismark summary shows about 13% of pairs aligning, roughly 95–150 k unique pairs and 250–400 k CpG calls per sample out of ~14 M CpGs in the genome. Single-CpG differential methylation is not possible. Only aggregated, gene-level or feature-level methylation can be attempted.
   - The Putnam lab's meeting notes (April 2023) confirm 2x300 bp sequencing at URI on a single flow cell, so the SRA label "NovaSeq 6000" is wrong and the deposit is probably the whole run. More depth means resequencing.
   - Their first Bismark iteration mapped 21–26% of pairs and the second 11–18%, so mapping is sensitive to trimming and there is room to recover reads.
   - MBD capture was done in two batches: nine samples on the first day and three the next (repo README). If tubes were processed in library order, bucket 12 is its own capture batch.
4. **There is no metabolomics.** "Bacterial metabolites" can only be inferred from expressed or predicted metabolic pathways. Every metabolite claim is a claim about pathway activity.
5. **The design is cross-sectional.** One time point and one tissue give association, not causation. The plan tests whether the data are *consistent with* microbial influence and whether the alternative (host or environment drives both) can be reduced.
6. **RNA batch differs 3–4x in depth** but is balanced (3 control and 3 enriched in each batch), so it can be modelled.
7. **"Gut" tissue is a mixture** of digestive gland, epithelium, connective tissue, hemocytes and gonad. Tissue composition is a major source of both expression and methylation variance.
8. **Treatment is confounded with position.** The ambient and enriched bucket groups were about 10 m apart, so a treatment effect cannot be separated from a location effect within the cove.
9. The existing host count matrix has separate R1 and R2 columns per sample. The meeting notes record this as a known script error that did not combine R1 and R2. Requantify rather than reuse.
10. **Host fraction differs sharply between pools.** In Stevick's bucket-level gut metatranscriptomes, 2–6% of reads map to oyster in buckets 7, 8, 9 and 10, but 35% and 56% in buckets 11 and 12, the two enriched buckets that have individual-level data. The Southern pools split the same way (4–8% or 46–54%) without following treatment. Whatever causes this (bacterial or algal load, gut fullness, or the piece of tissue taken), microbial read yield will differ several-fold between samples and must be modelled, not assumed constant.
11. **Others are working on these data.** The meeting notes show Putnam lab members analysing the RNA-seq and MBD-BS in 2023. Coordinate before duplicating work.

### Consequence

Treat this as an **individual-level covariation study (n = 12, blocked by bucket)** with treatment as one source of variation, and use a small, pre-specified set of mechanistic links rather than an all-by-all screen. The total-RNA libraries are the key asset: the same library gives host expression and bacterial expression from the same piece of tissue.

## 2. Hypotheses, stated so they can fail

Bacterial products with known epigenetic routes define the candidate set:

| Bacterial function (KEGG modules / marker genes) | Metabolite | Host route |
|---|---|---|
| Folate synthesis (`folB/K/P/C/A`), cobalamin synthesis (`cob/cbi`), methionine and SAM (`metE/H/K`), betaine/choline (`betA/B`) | folate, B12, methionine, betaine | One-carbon cycle → SAM:SAH ratio → DNMT activity |
| Butyrate, propionate, acetate synthesis (`buk/ptb/but`, `mmdA/pduP`, `ackA/pta`) | SCFAs | HDAC inhibition, acetyl-CoA supply |
| Denitrification and nitrification (`narG/napA`, `nirS/nirK`, `norB`, `nosZ`, `amoA`) | NO, N2O, NH4 | NO inhibits Fe/2-OG dioxygenases (TET, JmjC); this ties directly to the nitrogen treatment |
| Queuosine synthesis (`queA–queG`, `tgt`) | queuine | DNMT2-dependent tRNA methylation |
| NAD, biotin, riboflavin synthesis | cofactors | Sirtuins, histone biotinylation, FAD-dependent demethylases |
| Polyamine synthesis (`speA–E`) | putrescine, spermidine | Competes for SAM |
| LPS and flagellin expression | MAMPs | TLR/NF-κB-driven chromatin remodelling |

- **H1.** Bacterial functional activity in the gut varies among oysters and shifts with enrichment, particularly nitrogen and one-carbon modules.
- **H2.** Activity of the candidate bacterial modules covaries with expression of the matching host pathways: one-carbon enzymes (MAT, AHCY, MTHFR, MTR, BHMT, SHMT), epigenetic machinery (DNMT1, DNMT3, TET, MBD2/3, HDACs, sirtuins, KDMs), and NO/immune sensing.
- **H3.** Host gene-body methylation covaries with the same bacterial modules, and methylation covaries with expression level, expression variability or exon usage.
- **H4.** Microbe–expression associations are partly accounted for by methylation (the chain microbe → methylation → expression), more than expected under permutation.

- **H5 (pathogen route, the rival explanation).** Enrichment raises the activity of opportunistic pathogens (for example *Vibrio*, *Arcobacter*, *Mycoplasma*, and the protists *Perkinsus* and *Haplosporidium*), and host expression tracks that through immune and hemocyte genes instead of through one-carbon and chromatin genes.

H2–H4 are the metabolite route of the deck and H5 is its pathogen route. They predict different things, which is what makes them separable in one dataset:

| | Metabolite route | Pathogen route |
|---|---|---|
| Bacterial side | Biosynthesis modules (folate, B12, SCFA, queuosine, N cycle) | Pathogen load, virulence and secretion-system genes, LPS and flagellin |
| Host expression | One-carbon enzymes, DNMT/TET/HDAC | TLR/NF-κB, antimicrobial peptides, apoptosis, hemocyte markers |
| Host methylation | Shifts in gene-body methylation not explained by cell mixture | Shifts that disappear once hemocyte share is in the model |

A methylation or expression shift that follows hemocyte infiltration is a change in tissue composition, not in epigenetic state. The tissue-composition covariates of section 4.1 are what tell these apart.

The deck's first track is the baseline for H3: before any link to bacteria, describe gene-body methylation in the gate-B gene set and its relationship to expression level and to expression variability among oysters.

Each is compared against matched negative controls (section 6).

## 3. Phase 0: feasibility gates (do these before anything else)

Run on 2 samples first (one NS, one DB), then all 12.

**What is already known for the gates.** The Putnam lab reports host mapping of "80% and above generally" for the 12 RNA-seq libraries, which would leave up to about 20% non-host reads (roughly 2–9 M pairs per sample before rRNA removal). Stevick's Ribo-Zero pools from the same buckets carry 11–76 M non-oyster pairs each. Gate A therefore looks likely to pass, and a bucket-level function layer exists even if it does not. For gate B, earlier global CpG methylation of captured reads was 65–73% in the six control oysters and 46–65% in the six enriched ones; this is the first thing to re-measure, because capture batch may explain part of it.

**Gate A, microbial read yield.** Map RNA reads to the host, take unmapped pairs, remove rRNA, classify. Proceed with sample-level metatranscriptomics if at least ~200 k non-rRNA bacterial pairs per sample in most samples. If not: aggregate functions to coarse modules only, and lean on 16S-predicted function plus the Stevick bucket-level metatranscriptomes.

**Gate B, methylation recoverability.** Re-map with settings suited to Pico Methyl-Seq (section 4.3). Count genes with ≥ 20 CpG calls in ≥ 10 of 12 samples. Proceed with gene-level methylation if ≥ ~2,000 genes pass. If not: methylation is reduced to global and feature-class summaries, H3 and H4 are reported as underpowered, and resequencing is the recommendation.

**Gate C, metadata reconciliation.** Build one sample sheet linking SRR, library name (HPB1–12, NS/DB 1–6), sample name, bucket, treatment, RNA batch and 16S ID. Confirm with the Putnam lab whether the MBD-BS libraries or DNA still exist. Deeper sequencing of those 12 libraries would change what this project can claim more than any analysis choice. (Revised 2026-12-16: new libraries without methyl-capture are the better choice; see section 8.)

## 4. Phase 1: per-layer processing

Reference: *C. virginica* C_virginica-3.0 (GCF_002022765.2) with the haplotig-masked version for alignment, as the manuscript notes specify, and the NCBI annotation for gene models.

### 4.1 Host expression
- fastp trimming; HISAT2 or STAR paired-end alignment; featureCounts or StringTie gene counts. Keep the unmapped pairs.
- DESeq2 with `~ batch + treatment`; bucket handled with limma `duplicateCorrelation` or a bucket-level pseudobulk sensitivity analysis.
- Measured covariates: oyster mass, width and length (`metadata/samples.tsv`).
- Covariates derived from the data: tissue-composition scores from marker genes (gonad and sex, digestive gland, hemocyte), and SNP-based relatedness from the RNA-seq (bcftools or ANGSD) to give the genetic distance matrix the manuscript notes call for.
- WGCNA or similar to reduce ~25 k expressed genes to module eigengenes.
- Exon usage (DEXSeq; run with limma diffSplice, which raven has) and per-gene expression variability, because gene-body methylation in bivalves relates to these more than to mean expression.

### 4.2 Bacterial function (the predictor)
- Unmapped pairs → SortMeRNA (keep the rRNA fraction as a taxonomic profile of the *active* community) → Kraken2 or Kaiju against a database with bacteria, archaea, protists, algae and oyster pathogens (*Perkinsus*, *Haplosporidium*), so diet and parasites are separated from bacteria.
- Bacterial mRNA → HUMAnN (or DIAMOND to KEGG/eggNOG) → KO, module and pathway tables. If depth allows, co-assemble across samples (rnaSPAdes or MEGAHIT) and annotate for genes missing from reference databases.
- Normalise as centred log-ratio within the bacterial fraction. Record bacterial load (bacterial reads / host reads) as its own variable.
- Collapse KOs into the candidate metabolite modules of section 2 and score each per sample.
- Score a pathogen panel for H5: read share of known bivalve pathogens and opportunists, plus virulence, secretion-system, LPS and flagellin genes.
- **Bucket-level layer from Stevick's pooled gut metatranscriptomes.** Process the 12 gut pools (6 Northern, 6 Southern) through the same pipeline. They are deeper and mostly non-host, so they give the best-resolved picture of bacterial function per bucket, validate the module scores from the individual libraries (bucket mean of individuals against the pool), and add the Southern site as a second, independent look at H1. Stevick annotated them with Kraken2 and SAMSA2 against SEED subsystems, where "nitrosative stress" and "nitric oxide synthase" are categories that bear on the NO route.
- What Stevick (2019, Ch. 3) already found in these pools, from the full dissertation:
  - Sample type (gut, inner shell, outer shell) explained more of community structure and function than site or enrichment. Across tissues, enrichment had its clearest effect on the outer shell.
  - Northern gut, the comparison that matters here: enrichment shifted 16S composition (adonis2 R² = 0.11, p = 0.002, individual oysters). In the pools it raised "regulation and cell signaling" and lowered RNA metabolism, antibiotic resistance, protein processing, mono-, di- and oligosaccharides, and fatty acids (SEED level 2, adjusted p < 0.01). Whole-profile tests were not significant (function R² = 0.43, p = 0.10; active taxa R² = 0.51, p = 0.10), and with three pools per arm 0.10 is the smallest p a permutation test can give.
  - No nitrogen-metabolism pathway responded to enrichment in the gut. Compared with shell biofilms, gut pools had higher nitrosative stress, nitrogen fixation and ammonia assimilation, and lower nitrous oxide reductase (*nosF*).
  - Only 5 ± 2% of non-host reads received a function with DIAMOND against RefSeq/SEED (35 ± 7% a taxon). Expect similar annotation rates here; plan module scores around that.
  - Caveat (my reading, not Stevick's): two of the three Northern enriched gut pools are the high-host pools (35% and 56% oyster), so the Northern gut contrast is partly a contrast in host fraction. The dissertation notes more host reads in gut and inner shell than outer shell but does not explain the spread among gut pools.
- Pool methods to match: Trimmomatic, HISAT2 to the oyster genome keeping unaligned pairs, PEAR merge, Kraken2 and Bracken, DIAMOND to RefSeq with SEED subsystems (SAMSA2), DESeq2.
- Supporting evidence: 16S V6 ASV table (present community) and PICRUSt2 predictions flagged as low confidence because V6 is ~60 bp.

### 4.3 Host methylation
- Trim hard (10 bp from each end, clip to ≤ 150 bp to remove adapter read-through from short inserts).
- Bismark with `--non_directional`, relaxed `--score_min L,0,-0.6`; map as pairs, then map unaligned R1 and R2 as single-end and merge. Deduplicate. Check conversion from CHH and from the mitochondrial genome.
- Do not use per-CpG tests. Aggregate methylated and unmethylated counts per gene body, per exon/intron set, and per promoter-proximal window; model with a beta-binomial (e.g. `aod`, `glmmTMB`, or methylKit region mode with low coverage thresholds).
- Second, independent readout: MBD capture itself. Read density per gene in an enriched library is a proxy for methylation level (MEDIPS/QSEA-style), and uses every aligned read rather than only CpG calls.
- Mask C/T and G/A SNP positions using variants called from the RNA-seq.
- Put MBD capture batch in every methylation model, and report results with and without bucket 12.
- Summaries that survive low coverage: global CpG methylation of captured reads, methylation by feature class, and gene-level methylation for the gate-B gene set.

### 4.4 Epigenetic state without methylation data
Expression of the methylation and chromatin machinery and of one-carbon enzymes (H2) is a full-depth readout and is the best-powered link in the study. It does not depend on gate B.

## 5. Phase 2: integration, in order of statistical strength

1. **Global concordance.** Procrustes (PROTEST) and Mantel tests between ordinations of bacterial function, host expression and host methylation, with permutations restricted within batch and with bucket as a blocking factor. Partial Mantel controlling for genetic distance and tissue composition. One test per pair of layers, so no multiplicity problem.
2. **Targeted tests (H2, H3).** Each candidate bacterial module score against its matched host gene set, using a gene-set test (limma `camera`/`roast` with the module score as a continuous covariate, batch and tissue-composition covariates included). About 7 modules by 3–4 host sets, FDR-controlled.
3. **Module-level screen.** Bacterial module scores against host expression eigengenes and gene-level methylation, Spearman with permutation p-values. Report effect sizes and intervals; with n = 12 only |ρ| above roughly 0.7 is detectable.
4. **Multi-omic factor models.** DIABLO/sPLS (the repo already exports 16S for this) and MOFA2 for visualisation and hypothesis generation, with leave-one-bucket-out cross-validation. Treated as descriptive.
5. **Methylation–expression coupling.** Within the gate-B gene set: methylation against expression level, variability and exon usage, then whether the genes whose expression tracks bacterial modules are the ones whose methylation tracks them too (enrichment test).
6. **Mediation (H4).** For the top bacterial module and host gene module only: is the microbe–expression association reduced when methylation is included? Reported as exploratory with a permutation null.
7. **Treatment as an instrument-like check.** Do the effects of enrichment on host layers run through bacterial function? With 2 buckets per arm this is a consistency check only.

## 6. Guarding against the obvious alternative explanations

- **Host or environment drives both.** Adjust for tissue composition, sex/gonad signal, relatedness, bucket and bacterial load. An association that vanishes with these covariates is not evidence for the hypothesis.
- **Specificity.** Compare candidate modules against random KO sets matched for size and abundance, and against housekeeping modules (ribosomal proteins, RNA polymerase) that track bacterial biomass rather than metabolite output.
- **Present vs. active.** A link seen with expressed function (metatranscriptome) but not with 16S abundance supports function over mere presence.
- **Reverse causation** cannot be excluded from these data. The write-up should say so and name the experiment that would: antibiotic or gnotobiotic manipulation, metabolite supplementation (butyrate, folate, NO donors), with a time series.
- **Multiplicity.** Candidate tests are fixed in advance (section 2); everything else is labelled exploratory.

## 7. Outputs

- Sample sheet and reproducible pipeline (Quarto or Rmd, one per phase, following the existing repo layout).
- Gate report: bacterial read yield per sample, CpG and gene coverage per sample.
- Figures: study design and data depth; bacterial taxonomy (present vs. active) and candidate module activity by treatment and bucket; global concordance across layers; candidate module vs. host pathway associations with controls; methylation–expression coupling; a summary model of supported and unsupported links.
- A power statement and a specific recommendation on resequencing.

## 8. Recommended additions, in priority order

1. **New EM-seq or WGBS libraries from remaining DNA**, without methyl-capture and in randomized order (revised 2026-12-16; this first read "resequence the 12 MBD-BS libraries"). Deeper sequencing of the existing libraries would keep their uneven capture, which follows treatment, and could not separate methylation from gene copy number. Details and depth: `analyses/40-synthesis/README.md`.
2. Add the other Northern gut samples and the Southern site if RNA and DNA remain; n = 12 from 4 buckets is the binding limit on every test.
3. Shotgun metagenomics on the same DNA to give gene content for normalising transcripts (expression per gene copy).
4. Targeted metabolomics on archived tissue for SCFAs, SAM/SAH, folates, and nitrite/nitrate, if any tissue was kept.

## 9. Open questions for collaborators

- Which MBD-BS libraries were in each of the two capture batches?
- Who in the Putnam lab is still analysing these data, and how should this work be divided?
- Which 16S V4V5 samples exist, and do they cover these 12 oysters?
- Where Stevick's 36 Point Judith pooled metatranscriptomes are. Her BioProject PRJNA599137 does not hold them: its 12 RNA runs have exactly the read counts of our 12 individual libraries (`metadata/stevick_rna_runs.tsv`). Ask Stevick or Gómez-Chiarri for the files.
- Whether to add PRJNA598635 (Stevick et al. 2021), 25 individual gut metatranscriptomes from five Narragansett Bay sites (8-23 M pairs each, 34 GB), as a second test of bacterial function against host expression. It has no methylation data and no enrichment treatment. Two were screened on 2026-12-16 (`analyses/16-nbay-screen/`): almost no Delftia, but at most 4,400 and 12,600 bacterial mRNA pairs against the 200,000 of gate A. Recommendation: do not download the other 23.
- Were histology, sex, or pathogen qPCR recorded for these individuals?

## 10. Compute and storage: gannet, Raven, Klone

The conventions below are carried over from the PLAN.md of project-herring-copy and project-nama-cush. Items marked "check" have not been tested for this project.

### Size of the job

The 24 runs are 23.4 GB (RNA-seq, 64.9 Gb) plus 4.5 GB (MBD-BS, 7.3 Gb) as SRA files, about 60 GB as gzipped FASTQ. This is a small dataset. Raven can hold all of it and run most of the analysis; Klone is for the few steps that are either database-heavy, memory-heavy, or many independent jobs.

### gannet: the single home for data

- Tree: `/volume1/v1_web/project-pink-duck/`, served at `https://gannet.fish.washington.edu/v1_web/project-pink-duck/` (to be created; check).
- Layout: `raw/PRJNA899931/` (FASTQ plus `mirror_manifest.tsv` with MD5 and bytes), `reference/`, `host-expression/`, `metatranscriptome/`, `methylation/`, `integration/`, each with a `manifest.tsv`.
- Nothing large is committed. Small per-sample tables (counts summaries, module scores, gene-level methylation, statistics) go in `analyses/` in the repo, and the dashboard reads them.
- Copies on Raven and Klone are working copies, cleared once results are on gannet and verified against the manifest.

### Where each step runs

| Step | Host | Why |
|---|---|---|
| Download the 24 runs from SRA, convert, checksum, upload to gannet | **Raven** | Has key access to gannet; needs no Hyak time |
| Reference: C_virginica-3.0, haplotig-masked copy, HISAT2 and Bismark indexes | **Raven** | One-off, minutes to hours |
| Gates A and B on two samples, then all 12 | **Raven** | Fast turnaround while settings are still changing |
| Host alignment, counts, exon usage, SNP calling for relatedness | **Raven** | 12 samples; 48 threads and 247 GB are ample |
| rRNA removal (SortMeRNA) and Kraken2 with the standard database | **Raven** | Standard database fits in memory |
| Bismark re-mapping and gene-level methylation | **Raven** | About 1 M pairs per sample |
| Bismark parameter sweep (trim length × score threshold × paired or single-end) | **Klone**, array on `ckpt-all` | Dozens of short independent jobs |
| Functional annotation of bacterial reads (HUMAnN or DIAMOND against UniRef90/KEGG, eggNOG) | **Klone**, array on `ckpt-all`, one task per sample | Slowest step by far; large databases on `/gscratch`; restartable per sample |
| Kraken2 or Kaiju against a large database (nt, or one with protists and algae) | **Klone**, `srlab cpu-g2-mem2x` (503 GB) | Database larger than Raven's memory allows comfortably |
| Metatranscriptome co-assembly (rnaSPAdes or MEGAHIT) and annotation | **Klone**, `srlab cpu-g2-mem2x` | Memory; not preemptible, so not on `ckpt-all` |
| Permutation nulls for the integration tests (10,000 permutations × module pairs, restricted within batch and bucket) | **Klone**, array on `ckpt-all` | Embarrassingly parallel; each task minutes |
| Resequenced MBD-BS or WGBS, if it arrives (section 8) | **Klone**, array on `ckpt-all` | 20–30 M pairs × 12 is the first step here that outgrows one node |
| DESeq2, WGCNA, DIABLO, MOFA2, figures, dashboard | **Raven** (RStudio Server) or a Mac | Small tables pulled from gannet |

### Klone rules

- Account `srlab`. Preemptible tasks on `ckpt-all`, each capped under 4 h 30 min and written to restart (one sample or one permutation chunk per task, skip if the output exists).
- Non-preemptible work on the first with room, checked with `hyakalloc`: `coenv compute`, then `srlab cpu-g2-mem2x`, then `coenv cpu-g2`.
- Work, logs and temp under `/gscratch/srlab/$USER/pink-duck/`; large disposable inputs under `/gscratch/scrubbed/$USER/pink-duck/`. Do not export `TMPDIR`. Repo checkout in `/gscratch/srlab/$USER/github/`.
- Apptainer with biocontainers pinned by tag, pulled serially before the array starts.
- Login needs 2FA, so a person submits each head job. Scripts live in `code/klone/*.sbatch` and print the commit they ran from.
- Inputs are staged from gannet over HTTPS. Whether Klone can write to gannet is recorded differently across projects; test once at setup, and if it fails pull results to Raven and upload from there (check).

### Raven rules

- Scratch on the NVMe RAID0 volume; check `df -h` first. Data there is not safe until it is also on gannet.
- Scripts in `code/raven/`, numbered by phase, each ending by writing its summary table to `analyses/` and uploading large outputs to gannet with a manifest.

### Order of compute

1. Raven: create the gannet tree, mirror the 24 runs, build references.
2. Raven: gates A and B on BC.7.1 (NS batch) and BC.7.2 (DB batch), then on all 12.
3. Klone: Bismark sweep only if gate B is marginal; functional annotation array only if gate A passes.
4. Raven: host expression, methylation aggregation, module scores.
5. Klone: permutation arrays. Raven: integration models and figures.

## 11. Dashboard

A GitHub Pages dashboard in the style of project-nama-cush and project-herring-copy.

- `site/index.html` is static and reads `site/data.json`.
- `scripts/build_dashboard.py` assembles `data.json` from the repository and from gannet. Nothing on the page is typed in.
- `.github/workflows/pages.yml` rebuilds on every push to `main` and every three hours, so mirror and upload progress on gannet shows without a commit.

What to edit as work moves:

| File | Holds |
|---|---|
| `data/phases.yaml` | Status and note per phase, the three feasibility gates with thresholds and measured values, open decisions |
| `data/findings.yaml` | The answer so far, one card per hypothesis (H1–H4) with a verdict, and dated findings |
| `data/compute.yaml` | Each compute step, its host (Raven or Klone) and status |
| `data/data_host.yaml` | Where the large files live on gannet |
| `metadata/samples.tsv`, `metadata/sra_runs.tsv` | The 12 oysters and 24 runs |
| `analyses/**/**.tsv` | Result tables named in `findings.yaml`; shown under the card that cites them |

Preview locally with `python3 scripts/build_dashboard.py` then `python3 -m http.server --directory site`.
