#!/usr/bin/env bash
# Optional: compare your haplotypes with those of present-day groups. Nothing is uploaded.
#   bash run_haplotypes.sh              after run.sh has finished on your file
#   bash run_haplotypes.sh --clusters   also compare with the clusters found in the same people
# Anything after that goes to Snakemake, such as -n for a dry run.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
clusters=()
if [ "${1:-}" = "--clusters" ]; then
    clusters=(--config clusters=true)
    shift
fi
for tool in snakemake beagle bcftools Rscript x86_64-conda-linux-gnu-gcc; do
    command -v "$tool" >/dev/null || {
        echo "$tool is missing. Run first: conda env create -f environment_haplotypes.yml && conda activate consumer-genome-haplotypes" >&2
        exit 1
    }
done
out=$(sed -n 's/^out_dir: *//p' config.yaml)
[ -f "$out/local_ancestry/segments.tsv" ] || { echo "No results in $out/. Run run.sh first." >&2; exit 1; }
exec snakemake -s haplotypes.smk --cores "${CORES:-2}" --resources big_job=1 --keep-going --rerun-incomplete \
    --rerun-triggers mtime --printshellcmds "${clusters[@]+"${clusters[@]}"}" "$@"
