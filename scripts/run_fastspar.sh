#!/usr/bin/env bash
# Run SparCC (FastSpar) with bootstrap p-values for one group.
# Usage (from the repo root):  bash scripts/run_fastspar.sh consumer
set -euo pipefail

GROUP="$1"
IN="data/processed/fastspar/${GROUP}_counts.tsv"
OUT="data/processed/fastspar/${GROUP}"
THREADS="${SLURM_CPUS_PER_TASK:-4}"

# Settings from config/config.yaml
read -r ITER BOOT SEED < <(python -c "
import yaml
c = yaml.safe_load(open('config/config.yaml'))
print(c['sparcc']['iterations'], c['sparcc']['bootstraps'], c['seed'])")

mkdir -p "$OUT/boot_counts" "$OUT/boot_corr"

# FastSpar exists for Linux only. Elsewhere (e.g. macOS), run it from the
# Bioconda container with Docker.
IMAGE="quay.io/biocontainers/fastspar:1.0.0--h1b620e3_6"
if ! command -v fastspar >/dev/null; then
  if command -v docker >/dev/null; then
    docker info >/dev/null 2>&1 || {
      echo "Docker is installed but not running: start Docker Desktop and try again" >&2
      exit 1
    }
    echo "[$GROUP] FastSpar not installed here: using Docker image $IMAGE"
    dock() { docker run --rm --platform linux/amd64 -u "$(id -u):$(id -g)" \
               -v "$PWD:/data" -w /data "$IMAGE" "$@"; }
    fastspar() { dock fastspar "$@"; }
    fastspar_bootstrap() { dock fastspar_bootstrap "$@"; }
    fastspar_pvalues() { dock fastspar_pvalues "$@"; }
  else
    echo "FastSpar needs Linux, or Docker on other systems" >&2
    exit 1
  fi
fi

echo "[$GROUP] correlations"
fastspar --otu_table "$IN" --correlation "$OUT/correlation.tsv" \
  --covariance "$OUT/covariance.tsv" --iterations "$ITER" \
  --threads "$THREADS" --seed "$SEED" > /dev/null

echo "[$GROUP] $BOOT bootstrap tables"
fastspar_bootstrap --otu_table "$IN" --number "$BOOT" \
  --prefix "$OUT/boot_counts/boot" --seed "$SEED"

echo "[$GROUP] bootstrap correlations"
for f in "$OUT"/boot_counts/boot_*.tsv; do
  name=$(basename "$f")
  fastspar --otu_table "$f" --correlation "$OUT/boot_corr/cor_$name" \
    --covariance "$OUT/boot_corr/cov_$name" --iterations 5 \
    --threads "$THREADS" --seed "$SEED" > /dev/null
done

echo "[$GROUP] p-values"
fastspar_pvalues --otu_table "$IN" --correlation "$OUT/correlation.tsv" \
  --prefix "$OUT/boot_corr/cor_boot_" --permutations "$BOOT" \
  --outfile "$OUT/pvalues.tsv" --threads "$THREADS"

echo "[$GROUP] done: $OUT/correlation.tsv and $OUT/pvalues.tsv"
