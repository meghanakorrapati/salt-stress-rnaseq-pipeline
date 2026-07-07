# rnaseq-de-pipeline

A Nextflow DSL2 RNA-seq differential expression pipeline:

```
FastQC -> STAR (index + align) -> featureCounts -> DESeq2 -> MultiQC
```

Built around a small synthetic "salt stress vs control" plant RNA-seq dataset
with known ground-truth differential expression, so the whole pipeline can be
exercised end to end without any real sequencing data.

## Pipeline

| Step | Tool | Module |
|---|---|---|
| Read QC | FastQC | [modules/fastqc.nf](modules/fastqc.nf) |
| Genome indexing | STAR | [modules/star_index.nf](modules/star_index.nf) |
| Alignment | STAR | [modules/star_align.nf](modules/star_align.nf) |
| Quantification | subread featureCounts | [modules/featurecounts.nf](modules/featurecounts.nf) |
| Differential expression | DESeq2 | [modules/deseq2.nf](modules/deseq2.nf), [bin/deseq2_analysis.R](bin/deseq2_analysis.R) |
| Aggregate report | MultiQC | [modules/multiqc.nf](modules/multiqc.nf) |

The workflow is wired up in [main.nf](main.nf); process resources and profiles
are configured in [nextflow.config](nextflow.config).

## Requirements

- [Nextflow](https://www.nextflow.io/) >= 23.04, which requires Java 17+
- Either:
  - **Docker**, and the image built from the [Dockerfile](Dockerfile), or
  - **conda/mamba**, using [environment.yml](environment.yml)

## Quickstart

Run against the bundled synthetic test data:

```bash
# conda profile (builds/reuses a conda env from environment.yml automatically)
nextflow run main.nf -profile test,conda

# OR docker profile (requires the image to be built first)
docker build -t rnaseq-de-pipeline:latest .
nextflow run main.nf -profile test,docker
```

Results are published under `results_test/`, including:

- `results_test/fastqc/` - per-sample QC reports
- `results_test/star_index/`, `results_test/star_align/` - STAR index and BAMs
- `results_test/featurecounts/counts.txt` - gene-level count matrix
- `results_test/deseq2/DE_results.csv` - differential expression results
- `results_test/multiqc/multiqc_report.html` - aggregated QC/alignment report
- `results_test/pipeline_info/` - Nextflow execution report, trace, timeline, DAG

## Running on your own data

Provide a samplesheet CSV (`sample,condition,fastq_1`), a reference FASTA, and
a matching GTF:

```bash
nextflow run main.nf -profile conda \
  --samplesheet /path/to/samplesheet.csv \
  --genome /path/to/genome.fa \
  --gtf /path/to/annotation.gtf \
  --outdir results
```

Single-end FASTQ only; read length is controlled by `--read_length` (default 75,
used to set STAR's `--sjdbOverhang`).

## Synthetic test data

[assets/generate_test_data.py](assets/generate_test_data.py) generates
`test_data/`: a ~10.5kb synthetic genome (one contig per gene), a matching GTF,
and single-end 75bp FASTQ reads for 6 samples (3x `control`, 3x `salt_stress`),
simulated with per-replicate noise around each gene's target mean expression.

Ground truth baked into the simulation (see `test_data/ground_truth.json`),
for the `salt_stress vs control` contrast:

| Gene | Simulated change | Notes |
|---|---|---|
| `SOS1`  | ~6x up | Na+/H+ antiporter, salt tolerance gene |
| `HKT1`  | ~7.5x down | K+ transporter |
| `RD29A` | no change | flat in this synthetic dataset (contrast with real biology, where RD29A is stress-responsive - here it's a deliberately flat negative control) |
| all others | no change | housekeeping genes used for library-size normalization |

Regenerate the test data with:

```bash
python3 assets/generate_test_data.py
```

## Honesty note

This pipeline has been built and **verified to run successfully end to
end**: `nextflow run main.nf -profile test,conda` against the bundled
synthetic test data, on WSL2 (Ubuntu 24.04) with Nextflow 26.04.4, Java 17
(Temurin), and a mamba-built conda environment from `environment.yml`.

The real execution report, trace, timeline, and DAG from that run are
committed under `results_test/pipeline_info/`, and the full DESeq2 output is
committed under `results_test/deseq2/`. The results reproduce the expected
ground truth for the `salt_stress vs control` contrast:

| Gene | log2FoldChange | padj | Verdict |
|---|---|---|---|
| `SOS1`  | +2.59 (~6x up)   | 1.3e-42 | significant, up-regulated, as expected |
| `HKT1`  | -2.98 (~7.9x down) | 4.9e-76 | significant, down-regulated, as expected |
| `RD29A` | +0.16 | 0.22 | not significant, as expected |

A few real bugs were found and fixed while getting this to run (see commit
history / PR description): a DSL2 `workflow.onComplete` placement error, a
process memory request (4 GB) that exceeded this machine's available RAM, a
missing `GenomeInfoDbData`/`jq` runtime dependency that broke DESeq2's R
library loading, and a MultiQC output-directory name mismatch in
`modules/multiqc.nf`.

The `docker` profile and `Dockerfile` were **not** exercised in this
environment (no Docker daemon was available here - conda was used as the
tested fallback, per the project's own design). Treat the Docker path as
unverified until someone runs `docker build` and `-profile test,docker`
against it.
