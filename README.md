# Fermented-food microbiome networks

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24915310.svg)](https://doi.org/10.5281/zenodo.24915310)

Do people who regularly eat fermented plants have a differently *wired* gut
microbial community? This project builds genus-level co-occurrence networks
for fermented-plant consumers and non-consumers in the American Gut Project,
compares their structure, and tests which differences are robust.

CBIO-7205 Project 48, MBZUAI, Fall 2026.
Author: Shamsah Aldhanhani.

## Main result

Consumers' networks were **less modular** (less compartmentalized) than
non-consumers', significant against every non-consumer subsample
(permutation test, p ≤ 0.01), and had **fewer negative associations**
(4 of 5 subsamples). Both groups share a core of fibre-fermenting genera.
Full results, figures and limitations are in the report (`reports/report.html`).

## How to reproduce

Requirements:
- [Pixi](https://pixi.sh) on Linux (linux-64) or macOS (Intel or Apple silicon).
  Windows: use WSL2.
- Singularity/Apptainer, Docker or Podman, **running**, for the QIIME 2 step
  (and FastSpar on macOS). On macOS, start Docker Desktop before you begin.
- At least 8 GB of memory for the taxonomy step (on macOS, give Docker Desktop
  at least 8 GB under Settings → Resources).
- About 30 GB of free disk (data, environment and container images) and
  internet access.

```bash
git clone https://github.com/ShamsahAld/Microbiome_Fermented.git
cd Microbiome_Fermented
pixi install --locked
pixi run reproduce
```

`pixi run reproduce` downloads and verifies the data, runs every analysis step
and renders `reports/report.html`. On a fresh machine it takes about 30 minutes
(the American Gut fetch from Qiita is the slow part). On macOS, the QIIME 2 and
FastSpar steps run in Docker under emulation and take longer.

The robustness analysis (`pixi run robustness`, subsampling + 200-permutation
test) takes 4-5 hours and is run separately on an HPC
(`sbatch scripts/robustness.sbatch`). Its output tables are saved in
`reports/precomputed/`, which the report uses when the job has not been run.

## Software and container

Every tool except QIIME 2 comes from the Pixi environment (`pixi.toml`,
`pixi.lock`). QIIME 2 2024.10 is not installable through Pixi on all listed
platforms, so `scripts/assign_taxonomy.sh` runs its official image
(`quay.io/qiime2/amplicon:2024.10`) with Singularity/Apptainer or Docker.
On macOS, FastSpar (Linux-only in Bioconda) runs from
`quay.io/biocontainers/fastspar:1.0.0--h1b620e3_6` the same way.

The whole Pixi environment is also available as one container image, built
from `pixi.lock` with `containers/Dockerfile`:

- Image: `ghcr.io/shamsahald/microbiome-fermented:1.0.0` (linux/amd64)
- Digest: `sha256:944edd4e5303bb436bf10ee1cd4fdbf9db40e2a4cdd2a46d32ad2cdc2235f474`

Build it yourself from the project folder:

```bash
docker build --platform linux/amd64 -f containers/Dockerfile \
  --build-arg ENV_NAME=default -t microbiome-fermented:1.0.0 .
```

Run a pipeline step in it. The image holds the software only, so the project
folder is mounted at `/work`:

```bash
docker run --rm -v "$PWD":/work -w /work \
  ghcr.io/shamsahald/microbiome-fermented:1.0.0 python scripts/select_samples.py
```

On an HPC with Apptainer/Singularity:

```bash
apptainer build containers/microbiome-fermented.sif \
  docker://ghcr.io/shamsahald/microbiome-fermented@sha256:944edd4e5303bb436bf10ee1cd4fdbf9db40e2a4cdd2a46d32ad2cdc2235f474
apptainer exec containers/microbiome-fermented.sif python scripts/select_samples.py
```

Check: in the image, `select_samples.py` selects the same cohort (2,368
consumers, 6,642 non-consumers) and writes a byte-identical
`metadata/agp_cohort_ids.txt`.

## Pipeline

| Task | What it does |
| --- | --- |
| `download` | Greengenes2 classifier (from `metadata/sources.tsv`, md5-checked) |
| `fetch-agp` | American Gut 16S table + metadata via redbiom, checked against stored hashes |
| `select-samples` | Stool, one per person, ≥1,000 reads; consumers vs non-consumers |
| `export-asvs` | ASVs in ≥1% of samples |
| `taxonomy` | QIIME 2 classify-sklearn, Greengenes2 V4 |
| `collapse-genus` | Genus table, genera in ≥10% of samples |
| `prepare-groups` | Non-consumers downsampled to the consumer group size |
| `sparcc` | FastSpar correlations with bootstrap p-values |
| `build-networks` | Edges with \|r\| ≥ 0.3, p ≤ 0.05 |
| `topology` | Hubs, Louvain modules, modularity |
| `compare-networks` | Edge overlap, hub/module similarity, differential edges |
| `graphlets` | Graphlet degree vectors, GDV similarity |
| `plot-networks` | Network figure |
| `report` | Quarto report |

All settings (thresholds, seed) are in `config/config.yaml`; decisions and
their reasons are in `docs/decisions.md`.

## Data

| Data | Source | License / terms |
| --- | --- | --- |
| American Gut Project 16S (cohort of 9,010 stool samples) | Qiita study 10317 (EBI ERP012803), redbiom context `Deblur_2021.09-Illumina-16S-V4-150nt-ac8c0b` | Public domain (McDonald et al. 2018) |
| Greengenes2 2024.09 V4 classifier | data.qiime2.org | BSD-3 |

Raw data is never stored in Git; it is downloaded by script into `data/raw/`
and made read-only. See `data/raw/README.md` for how each file is checked.

## Repository layout

```
config/        analysis settings
data/raw/      downloaded data (not in Git, read-only)
data/processed intermediate files (not in Git)
docs/          decisions log
metadata/      data sources, sample IDs, checksums
reports/       Quarto report and precomputed robustness tables
results/       tables and figures (not in Git)
scripts/       one script per pipeline step
```

## Data availability

American Gut data: Qiita study 10317 / EBI ERP012803. The sample IDs used are in
`metadata/agp_cohort_ids.txt`. Code: this repository.

## License

Code: MIT (see `LICENSE`). Text and figures: CC BY 4.0. Data remain under the
terms of their sources.

## How to cite

See `CITATION.cff`. Please also cite Taylor et al. (2020) mSystems 5:e00901-19
and McDonald et al. (2018) mSystems 3:e00031-18 for the data.
