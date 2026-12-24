#!/usr/bin/env bash
# Optional: compare your variants with disease and drug databases, and write a private PDF.
# THE RESULTS ARE VERY SENSITIVE HEALTH INFORMATION. Read "Health report" in README.md first.
#   bash run_annotation.sh                after run.sh has finished on your file
#   bash run_annotation.sh --example      after run.sh --example
# Anything after that goes to Snakemake, such as -n for a dry run.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
args=(--configfile config.yaml)
out=results
if [ "${1:-}" = --example ]; then
    args+=(example/config.yaml)
    out=results_example
    shift
fi

cat >&2 <<'NOTE'
*** VERY SENSITIVE INFORMATION ***
The results can show risks of cancer, heart disease, Alzheimer's and other serious diseases, for you
and for your relatives. They can be wrong, and they are not a medical test. You cannot forget what you
read. Keep them private, and read "Health report" in README.md before you open them.

NOTE
for tool in snakemake bcftools pharmcat_pipeline haplogrep3 Yleaf weasyprint; do
    command -v "$tool" >/dev/null || {
        echo "$tool is missing. Run first: conda env create -f environment_annotation.yml && conda activate consumer-genome-annotation" >&2
        exit 1
    }
done
[ -f "$out/local_ancestry/segments.tsv" ] || { echo "No results in $out/. Run run.sh first." >&2; exit 1; }
exec snakemake -s annotation.smk --cores "${CORES:-2}" --rerun-incomplete \
    --rerun-triggers mtime --printshellcmds "$@" "${args[@]}"
