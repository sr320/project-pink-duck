# Phase 0 on raven

Five scripts, run in order from a checkout of this repo on raven. Phase 0 is complete
for all 12 oysters (see `data/phases.yaml` and `analyses/00-gates/`).

| Step | Script | Time (guess) | What it leaves |
|---|---|---|---|
| 1 | `00-setup.sh` | 1 min | Tool, disk and gannet checks; the gannet tree |
| 2 | `01-mirror-sra.sh` | 2–4 h | 48 FASTQ files on gannet with `mirror_manifest.tsv` |
| 3 | `02-reference.sh` | 2–3 h | Genome, gene BED, HISAT2 and Bismark indexes |
| 4 | `03-gate-a.sh` | 1–2 h for two oysters | `analyses/00-gates/gate_a.tsv` |
| 5 | `04-gate-b.sh` | under 1 h for two oysters | `analyses/00-gates/gate_b.tsv`, `gate_b_genes.tsv` |

## Once

```bash
mamba env create -f code/raven/environment.yml
```

The scripts add the `pinkduck` env to `PATH` themselves if it exists; otherwise they use
whatever is on `PATH`. `00-setup.sh` lists anything missing.

`00b-databases.sh` downloads the Kraken2 standard database (91 GB) and the SortMeRNA rRNA
references into `$W/db` and prints the two exports to use.

Two things the scripts cannot guess:

- `KRAKEN_DB`: a Kraken2 database directory. `00-setup.sh` lists the ones under `/home/shared`.
- `SORTMERNA_DB` (optional): an rRNA reference FASTA. Without it gate A skips rRNA removal,
  says so in the table, and the bacterial count then includes rRNA reads.

## Run

```bash
export KRAKEN_DB=/path/to/kraken2/standard
bash code/raven/00-setup.sh
setsid nohup bash code/raven/01-mirror-sra.sh > mirror.log 2>&1 &
setsid nohup bash code/raven/02-reference.sh > reference.log 2>&1 &
bash code/raven/03-gate-a.sh          # BC.7.1 and BC.7.2 first
bash code/raven/04-gate-b.sh
```

Steps 2 and 3 are independent and can run together. Then run both gates with `all`.

## After each gate

1. Look at the table the script prints.
2. Edit the gate in `data/phases.yaml`: fill `measured`, set `status` to `pass`, `marginal` or `fail`.
3. Commit `analyses/00-gates/` and `data/phases.yaml`, and push. The dashboard shows the table
   under the gate and counts mirrored runs from gannet by itself.

## Notes

- Scratch is `/home/shared/16TB_HDD_01/$USER/pink-duck` (override with `PINKDUCK_WORK`). Nothing
  there is safe until it is on gannet.
- Every script is resumable: finished runs and oysters are skipped. To redo an oyster, delete
  its `done` file in `gate-a/<oyster>/` or `gate-b/<oyster>/`.
- `02-reference.sh` uses the NCBI primary assembly unless `MASKED_FA` points at the
  haplotig-masked FASTA that PLAN.md calls for.
- Gate B settings worth varying if mapping is poor: `CLIP=10` (bp off each read end),
  `SCORE=L,0,-0.6` (Bismark `--score_min`). The klone sweep in PLAN.md section 10 is for this.

## Phase 1

| Script | Does | Needs |
|---|---|---|
| `05-contaminant-genera.py` | Splits the gate A bacterial pairs into common reagent-contaminant genera and the rest | gate A |
| `10-host-expression.sh` (`.R`) | Gene counts, DESeq2, candidate gene sets | gate A BAMs |
| `11-relatedness.sh` | SNPs from the RNA-seq, genetic distance, C/T SNP mask | gate A BAMs |
| `14-relatedness-expression.R` | Expression distance against genetic distance | 10 and 11 |
| `12-methylation.sh` (`.R`) | Methylation per gene and feature class; run again after 11 to apply the mask | gate B |
| `12b-mbd-density.sh` (`.R`) | Independent MBD fragment read-density readout per gene and mitochondrial unconverted-read QC | gate B, 10, 11, 12 |
| `13-bacterial-function.sh` | DIAMOND of all non-oyster, non-rRNA reads against eggNOG 5, then annotation | gate A |
| `15-bacterial-strand.py` | Strand test: are the bacterial protein hits RNA or contaminating DNA? | 13 |
| `16-rrna-community.sh` (`.py`) | Kraken2 classification of SortMeRNA rRNA pairs, then phylum shares and bacterial rRNA load | gate A |
| `32-density-checks.R` | MBD read density against bacteria, expression and CpG methylation; whether the density-expression link sits in the most variable genes | 12b and 30 |
| `20-nbay-screen.sh` | Downloads Narragansett Bay gut runs (PRJNA598635) from ENA and screens them: oyster share, contamination, bacterial mRNA | reference, databases of gate A and 13 |
| `21-host-models.R` | Tissue composition, expression with kinship and bucket as random effects, co-expression modules; every treatment test repeated for the other two bucket pairings | 10, 11, 12 and 16 |
| `22-exon-usage.sh` (`.R`) | Reads per exon bin, differential exon usage, usage variability against methylation | 10, 12 and 21 |

## Phase 2

| Script | Does | Needs |
|---|---|---|
| `../30-16s-genera.py` | 16S reads per genus for the 12 oysters (run where the private 16S files are) | files of `17-16s-check.py` |
| `30-integration.R` | Links between bacterial composition, host expression and methylation, shuffled within buckets, with a false-positive check | 10, 11, 12, 16, 21 and the genus table |
| `31-sensitivity.R` (Phase 3) | Pathogen route, leave-one-bucket-out, analysis choices, power; reuses the objects built by 30 | 30 and 15-16s-check |

`featureCounts`, `bcftools`, `plink` and `diamond` come from `/home/shared`, and R from `/usr/bin`.
