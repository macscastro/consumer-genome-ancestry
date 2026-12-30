#!/usr/bin/env bash
# Optional: compare your haplotypes with those of present-day groups. Nothing is uploaded.
#   bash run_haplotypes.sh              after run.sh has finished on your file
#   bash run_haplotypes.sh --clusters   also compare with the clusters found in the same people
#   bash run_haplotypes.sh --sparse     run even if your chip carries few of the painted SNPs
# Both flags can be given, in any order. Anything after them goes to Snakemake, such as -n for a dry run.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
flags=()
while :; do
    case "${1:-}" in
        --clusters) flags+=(--config clusters=true); shift ;;
        # The painting then rests on imputed genotypes, and the report says so.
        --sparse) flags+=(--config haplotype_min_snps=0); shift ;;
        *) break ;;
    esac
done
for tool in snakemake beagle bcftools Rscript x86_64-conda-linux-gnu-gcc; do
    command -v "$tool" >/dev/null || {
        echo "$tool is missing. Run first: conda env create -f environment_haplotypes.yml && conda activate consumer-genome-haplotypes" >&2
        exit 1
    }
done
out=$(sed -n 's/^out_dir: *//p' config.yaml)
[ -f "$out/local_ancestry/segments.tsv" ] || { echo "No results in $out/. Run run.sh first." >&2; exit 1; }
run() { snakemake -s haplotypes.smk --cores "${CORES:-2}" --resources big_job=1 --keep-going \
    --rerun-incomplete --rerun-triggers mtime --printshellcmds "$@"; }
# Which painted reference fits this file: the default one for Illumina GSA chips, else one of the
# tables in haplotypes/chips/. Listing the SNPs your file types takes a minute the first time.
run --quiet "$out/haplotypes/typed.tsv"
table=$(python scripts/haplotype_table.py --typed "$out/haplotypes/typed.tsv" \
    --report "$out/haplotypes/tables.txt")
[ -z "$table" ] || { echo "Using the reference painted for $table."; flags+=(--config "table=$table"); }
exec snakemake -s haplotypes.smk --cores "${CORES:-2}" --resources big_job=1 --keep-going --rerun-incomplete \
    --rerun-triggers mtime --printshellcmds "${flags[@]+"${flags[@]}"}" "$@"
