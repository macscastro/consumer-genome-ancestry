#!/usr/bin/env bash
# Run PharmCAT on the positions it knows. Positions that were not read stay missing.
set -euo pipefail
work=$1 health=$2 fasta=$3
shift 3
rm -rf "$work"
mkdir -p "$work" "$health"
# PharmCAT writes next to its list of positions, so it gets a copy.
cp "$(dirname "$(command -v pharmcat.jar)")"/pharmcat_positions.vcf.bgz* "$work/"
positions="$work/pharmcat_positions.vcf.bgz"

# APOE is left out: it has its place in sensitive_genes.md.
bcftools query -e 'PX="APOE"' -f '%CHROM\t%POS\n' "$positions" > "$work/positions.tsv"
bcftools concat -Ou "$@" 2> /dev/null | bcftools view -T "$work/positions.tsv" -Ou |
    bcftools annotate -x INFO,^FORMAT/GT -Oz -o "$work/drug_response.vcf.gz"
bcftools index -t "$work/drug_response.vcf.gz"
{
    pharmcat_vcf_preprocessor -G -vcf "$work/drug_response.vcf.gz" -refVcf "$positions" -refFna "$fasta" \
        -o "$work/out" -bf drug_response
    pharmcat -vcf "$work/out/drug_response.preprocessed.vcf.bgz" -o "$work/out" -bf drug_response \
        -reporterHtml -reporterCallsOnlyTsv
} > "$work/log" 2>&1 || { tail -n 30 "$work/log" >&2; exit 1; }
cp "$work"/out/drug_response*.report.html "$health/drug_response.report.html"
cp "$work"/out/drug_response*.report.tsv "$health/drug_response.tsv"
