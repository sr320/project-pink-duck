# project-pink-duck

Do gut bacterial function and metabolites shape host DNA methylation and gene expression in the eastern
oyster (*Crassostrea virginica*)? A reanalysis of NCBI BioProject PRJNA899931 (12 gut samples, ambient vs.
nutrient-enriched, Point Judith Pond, RI), with the 16S tables and notes in
[hputnam/Cvir_Nut_Int](https://github.com/hputnam/Cvir_Nut_Int).

- [Dashboard](https://sr320.github.io/project-pink-duck/): phases, feasibility gates, hypotheses, the 12
  oysters and where each compute step runs. Rebuilt by `scripts/build_dashboard.py`
  (`.github/workflows/pages.yml`) on every push to `main` and every three hours. Preview locally with
  `python3 scripts/build_dashboard.py` then `python3 -m http.server --directory site`.
- [PLAN.md](PLAN.md): hypotheses, what the data can support, analyses, compute (gannet, raven, klone) and
  order of work.
- `data/phases.yaml`, `data/findings.yaml`, `data/compute.yaml`: edit these as work moves; the dashboard
  reads them.
- `data/data_host.yaml`: where the large files live on gannet. Nothing large is committed.
- `metadata/samples.tsv`, `metadata/sra_runs.tsv`: the 12 oysters and 24 SRA runs.

## Pipeline scripts

The raven scripts for Phases 0–3 (SRA mirror, reference, feasibility gates, host expression, relatedness, methylation and MBD read density, bacterial strand/rRNA/16S checks, exon usage, integration, and sensitivity analyses) are documented in [code/raven/README.md](code/raven/README.md). Phase 0 is complete and Phases 1–3 are complete for the individual-oyster layers; the Phase 4 synthesis, with draft figures, is in [analyses/40-synthesis](analyses/40-synthesis/README.md); bacterial functional pathway tests await the pooled gut metatranscriptomes (see `data/phases.yaml` and the dashboard).
