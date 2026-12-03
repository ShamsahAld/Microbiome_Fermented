#!/usr/bin/env bash
# Assign taxonomy to the prevalent ASVs with QIIME 2 and the Greengenes2 V4 classifier.
# Runs the same QIIME 2 image with Singularity/Apptainer (HPC) or Docker (GitHub, laptop).
set -euo pipefail

IMAGE="quay.io/qiime2/amplicon:2024.10"
SIF="containers/qiime2-amplicon-2024.10.sif"
CLASSIFIER="data/raw/reference/gg2-2024.09-v4-classifier.qza"
OUT="data/processed"
THREADS="${SLURM_CPUS_PER_TASK:-1}"   # each job loads its own copy of the classifier

if command -v apptainer >/dev/null || command -v singularity >/dev/null; then
  RUNNER=$(command -v apptainer || command -v singularity)
  [[ -f "$SIF" ]] || "$RUNNER" pull "$SIF" "docker://$IMAGE"
  qiime() { "$RUNNER" exec --writable-tmpfs "$SIF" qiime "$@"; }
elif command -v docker >/dev/null; then
  docker info >/dev/null 2>&1 || {
    echo "Docker is installed but not running: start Docker Desktop and try again" >&2
    exit 1
  }
  qiime() { docker run --rm --platform linux/amd64 -u "$(id -u):$(id -g)" -e HOME=/tmp \
              -v "$PWD:/data" -w /data "$IMAGE" qiime "$@"; }
else
  echo "QIIME 2 needs Singularity/Apptainer or Docker" >&2
  exit 1
fi

qiime tools import --type 'FeatureData[Sequence]' \
  --input-path "$OUT/asv_seqs.fasta" --output-path "$OUT/asv_seqs.qza"
qiime feature-classifier classify-sklearn --i-classifier "$CLASSIFIER" \
  --i-reads "$OUT/asv_seqs.qza" --p-n-jobs "$THREADS" --p-reads-per-batch 1000 \
  --o-classification "$OUT/taxonomy.qza"
qiime tools export --input-path "$OUT/taxonomy.qza" --output-path "$OUT/taxonomy"
echo "wrote $OUT/taxonomy/taxonomy.tsv"
