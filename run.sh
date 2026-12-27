#!/usr/bin/env bash
# Run everything on one DNA file. Safe to rerun: finished steps are skipped.
#   bash run.sh path/to/your_file.csv     your own file (.gz is fine)
#   bash run.sh --example                 a public person, chromosome 22 only
# Anything after that goes to Snakemake, such as -n for a dry run.
set -euo pipefail

[ $# -ge 1 ] || { sed -n '3,5s/^# *//p' "${BASH_SOURCE[0]}" >&2; exit 1; }
if [ "$1" = --example ]; then
    args=(--configfile config.yaml example/config.yaml)
else
    [ -f "$1" ] || { echo "File not found: $1" >&2; exit 1; }
    args=(--config "raw_file=$(realpath "$1")")
fi
shift

cd "$(dirname "${BASH_SOURCE[0]}")"
for tool in snakemake beagle bcftools plink plink2 qpAdm aria2c javac; do
    command -v "$tool" >/dev/null || {
        echo "$tool is missing. Run first: conda env create -f environment.yml && conda activate consumer-genome-ancestry" >&2
        exit 1
    }
done
# "mtime" stops a changed setting from repeating the downloads. If one chromosome fails,
# "keep-going" lets the others finish.
exec snakemake --cores "${CORES:-2}" --resources big_job=1 download=100 --keep-going --rerun-incomplete \
    --rerun-triggers mtime --printshellcmds "$@" "${args[@]}"
