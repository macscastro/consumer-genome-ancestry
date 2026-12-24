#!/usr/bin/env bash
# Collect the usable genotypes of one chromosome and add gene effects and ClinVar entries.
set -euo pipefail
chrom=$1 lifted=$2 y_mt=$3 stats=$4 imputed_dir=$5 data=$6 out=$7 min_p=$8 min_af=$9
fasta="$data/genome.fa.gz"
work=$(mktemp -d)
trap 'rm -r "$work"' EXIT

one_x=no
if [ "$chrom" = chrX ] && grep -q '"sex": "XY"' "$stats"; then one_x=yes; fi

# 1. Every typed SNP of this chromosome: rsid, chromosome, position, genotype.
#    MT positions in build 37 files follow the same reference sequence as GRCh38's chrM.
if [ "$chrom" = chrM ]; then
    awk -F'\t' '$2 == "MT" {print $1 "\tchrM\t" $3 "\t" substr($4, 1, 1)}' "$y_mt" > "$work/typed.tsv"
else
    gzip -dc "$lifted" | awk -F'\t' -v c="$chrom" -v one="$one_x" '$1 == c {
        # A man has one X outside the shared ends, so two different alleles there are an error.
        if (one == "yes" && $2 > 2781479 && $2 < 155701383) {
            if (length($5) == 2 && substr($5, 1, 1) != substr($5, 2, 1)) next
            $5 = substr($5, 1, 1)
        }
        print $3 "\t" $1 "\t" $2 "\t" $5}' > "$work/typed.tsv"
fi
sort -k3,3n -o "$work/typed.tsv" "$work/typed.tsv"

# 2. From the imputation: typed SNPs (phased), and imputed ones that are common and confident.
imputed="$imputed_dir/$chrom.bcf"
if [ "$chrom" != chrM ]; then
    bcftools query -i 'INFO/IMP=0' -f '%POS\n' "$imputed" > "$work/phased.txt"
    awk 'NR == FNR {seen[$1]; next} !($3 in seen)' "$work/phased.txt" "$work/typed.tsv" > "$work/extra.tsv"
    # A position that was typed is never replaced by an imputed genotype.
    awk '{print $2 "\t" $3}' "$work/extra.tsv" > "$work/extra.pos"
    [ -s "$work/extra.pos" ] || printf '%s\t1\n' "$chrom" > "$work/extra.pos"
    # The tags of the panel are set again, because Beagle's header leaves the sample name to the input.
    bcftools view -T ^"$work/extra.pos" -Ou "$imputed" |
        bcftools view -Ob -o "$work/a.bcf" -i "INFO/IMP=0 ||
            (MAX(FMT/GP) >= $min_p && PANEL_AC/PANEL_AN >= $min_af && PANEL_AC/PANEL_AN <= 1 - $min_af)"
    sample=$(bcftools query -l "$work/a.bcf")
    bcftools index "$work/a.bcf"
else
    cp "$work/typed.tsv" "$work/extra.tsv"
    sample=YOU
fi

# 3. Typed SNPs that the panel lacks. The reference genome tells which allele is the usual one.
bcftools convert --tsv2vcf "$work/extra.tsv" -c ID,CHROM,POS,AA -f "$fasta" -s "$sample" \
    -Ob -o "$work/raw.bcf" 2> "$work/convert.log" || { cat "$work/convert.log" >&2; exit 1; }
bcftools norm -m -any -Ob -o "$work/b.bcf" "$work/raw.bcf" 2> /dev/null
bcftools index "$work/b.bcf"
if [ "$chrom" = chrM ]; then
    cp "$work/b.bcf" "$out/calls/$chrom.bcf"
else
    bcftools concat -a -Ob -o "$out/calls/$chrom.bcf" "$work/a.bcf" "$work/b.bcf" 2> "$work/log" ||
        { cat "$work/log" >&2; exit 1; }
fi
bcftools index -f "$out/calls/$chrom.bcf"

# 4. Variants that you carry, with gene effects and ClinVar entries, as a table.
effects=(cat)
if [ "$chrom" != chrM ]; then
    effects=(bcftools csq -f "$fasta" -g "$data/genes.gff3.gz" -p a --verbosity 0 -Ou -)
fi
clinvar=INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN,INFO/CLNSIGCONF,INFO/GENEINFO,INFO/RS,INFO/VARID:=ID
bcftools view -c 1 -Ou "$out/calls/$chrom.bcf" | "${effects[@]}" |
    bcftools view -Ob -o "$work/carried.bcf"
bcftools index "$work/carried.bcf"
bcftools annotate -a "$data/clinvar.bcf" -c "$clinvar" -Ob -o "$work/annotated.bcf" "$work/carried.bcf"
# Tags that are absent from a chromosome have to exist in the header.
{
    for tag in PANEL_AC PANEL_AN BCSQ; do
        echo "##INFO=<ID=$tag,Number=.,Type=String,Description=\"$tag\">"
    done
    echo '##INFO=<ID=IMP,Number=0,Type=Flag,Description="Imputed">'
    echo '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">'
} > "$work/tags"
bcftools view -h "$work/annotated.bcf" > "$work/header"
while read -r line; do
    id=${line#*ID=}
    grep -q "ID=${id%%,*}," "$work/header" || echo "$line"
done < "$work/tags" > "$work/missing"
bcftools annotate -h "$work/missing" -Ou "$work/annotated.bcf" | bcftools query \
    -f '%CHROM\t%POS\t%ID\t%REF\t%ALT[\t%GT\t%GP]\t%IMP\t%PANEL_AC\t%PANEL_AN\t%BCSQ\t%VARID\t%CLNSIG\t%CLNREVSTAT\t%CLNDN\t%CLNSIGCONF\t%GENEINFO\t%RS\n' |
    gzip > "$out/calls/$chrom.carried.tsv.gz"
