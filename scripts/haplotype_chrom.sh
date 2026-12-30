#!/usr/bin/env bash
# Paint one chromosome of yours with the haplotypes of 1,598 public people, using ChromoPainter.
# Everything runs on this computer.
set -euo pipefail

chrom=$1; kg=$2; hgdp=$3; you=$4; gmap=$5; painter=$6; out=$7; scratch=$8
memory=$9; threads=${10}; switch_rate=${11}; mutation_rate=${12}
# Which painted reference to use: haplotypes/ for Illumina GSA files, haplotypes/chips/<chip> for others.
here=$(dirname "${BASH_SOURCE[0]}")
data="$here/../${13:-haplotypes}"
work="$scratch/haplotypes_$chrom"
rm -rf "$work"; mkdir -p "$work"
trap 'rm -rf "$work"' EXIT

# 1. The SNPs that were used to paint the reference, as far as your file has them.
gzip -dc "$data/snps.b38.tsv.gz" | awk -v c="$chrom" '$1 == c' > "$work/snps"
for name in kg hgdp; do
    bcftools view -T <(cut -f1,2 "$work/snps") -Ou "${!name}" |
        bcftools annotate -x INFO,ID,^FORMAT/GT -Oz -o "$work/$name.all.vcf.gz"
    bcftools index -f "$work/$name.all.vcf.gz"
done
bcftools isec -c none -n=2 -Oz -p "$work/shared" "$work/kg.all.vcf.gz" "$work/hgdp.all.vcf.gz"

# 2. About 2.5% of the HGDP genotypes are missing. Beagle fills them, with 1000 Genomes as its panel.
gzip -dc "$gmap" | awk -v c="$chrom" 'NR > 1 {print c, ".", $3, $1}' > "$work/map"
# Its other settings stay as they were when the reference was painted: they change the phase.
# Beagle's launcher breaks paths with spaces, so it runs inside the folder.
(cd "$work" && beagle "-Xmx$memory" ref=shared/0000.vcf.gz gt=shared/0001.vcf.gz out=hgdp map=map \
    nthreads="$threads") > "$work/beagle.out" 2>&1 || {
    echo "Beagle failed on $chrom:" >&2; tail -n 30 "$work/beagle.out" >&2; exit 1; }
bcftools index -f "$work/hgdp.vcf.gz"
bcftools merge -m none -Ob -o "$work/reference.bcf" "$work/shared/0000.vcf.gz" "$work/hgdp.vcf.gz"

# 3. Write ChromoPainter's files and paint your two copies.
python "$here/haplotype_input.py" --snps "$work/snps" --reference "$work/reference.bcf" --you "$you" \
    --people "$data/people.tsv" --map "$work/map" --out "$work"
"$painter" -g "$work/haplotypes" -r "$work/rates" -t "$work/ids" -f "$work/donors" 1 1 \
    -n "$switch_rate" -M "$mutation_rate" -s 0 -o "$work/you" > "$work/painter.out" 2>&1 || {
    echo "ChromoPainter failed on $chrom:" >&2; tail -n 10 "$work/painter.out" >&2; exit 1; }
[ "$(wc -l < "$work/you.chunklengths.out")" = 2 ] || { echo "ChromoPainter did not paint $chrom" >&2; exit 1; }
mv "$work/you.chunklengths.out" "$out"
