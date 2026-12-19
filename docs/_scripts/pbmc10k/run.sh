#!/usr/bin/env bash
# The PBMC10K run behind the method pages, then its figures and numbers copied into docs/ (assets/pbmc10k/ and
# _data/pbmc10k.json). From the repository root, on the Sanger farm (a head job, which waits for the run):
#   bsub -q normal -n 2 -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o pbmc10k.%J.out \
#       bash docs/_scripts/pbmc10k/run.sh [<outdir>] [<nextflow options>]
set -euo pipefail
out=${1:-results/pbmc10k}
nextflow run . -profile sanger -c docs/_scripts/pbmc10k/pbmc10k.config --outdir "$out" \
    -with-trace "$out/pipeline_info/trace.txt" "${@:2}"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
singularity exec -B /lustre --env PYTHONNOUSERSITE=1,NUMBA_CACHE_DIR=$tmp,MPLCONFIGDIR=$tmp \
    /nfs/cellgeni/singularity/images/community.wave.seqera.io-library-python_pip_scanpy_anndata_pruned-a5329e1ed934ad90.img \
    python3 -I docs/_scripts/pbmc10k/collect_figures.py "$out" docs
