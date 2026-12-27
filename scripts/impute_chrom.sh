#!/usr/bin/env bash
# Impute one chromosome, then repeat with some typed SNPs hidden to measure accuracy.
# Everything runs on this computer. The only network use is downloading the public panel.
set -euo pipefail

chrom=$1; lifted=$2; stats=$3; gmap=$4; outdir=$5; scratch=$6; url=$7; md5=$8
memory=$9; window=${10}; threads=${11}; min_ac=${12}; holdout=${13}; exclude=${14}; raw=${15}

here=$(dirname "${BASH_SOURCE[0]}")
work="$scratch/impute_$chrom"
ref="$work/panel.vcf.gz"
typed="$outdir/typed/$chrom.vcf.gz"
mkdir -p "$work" "$outdir"/{imputed,holdout,logs,kg_sites,match,typed}
trap 'rm -rf "$work"' EXIT

# 1. Download the panel, or check the file that was fetched ahead.
bash "$here/get_panel.sh" "$url" "$md5" "$raw"

# 2. Keep SNPs and small indels seen at least min_ac times. The same pass saves the
#    panel's genotypes at the array's SNPs, for the PCA. The panel is cut to the stretch
#    between your first and last typed SNP: Beagle stops with an error if a window has
#    no typed SNP, as at the start of chromosome 15. The shared ends of X are also left
#    out, because men have two copies there and one copy elsewhere.
people=()
[ "$exclude" = none ] || people=(-s "^$exclude")
kg_sites="$outdir/kg_sites/$chrom.bcf"
gzip -dc "$lifted" | awk -v c="$chrom" '$1 == c {print $1 "\t" $2}' > "$work/sites.tsv"
region=$(awk 'NR == 1 {c = $1; lo = $2; hi = $2}
    $2 < lo {lo = $2}
    $2 > hi {hi = $2}
    END {
        if (c == "chrX") {
            if (lo < 2781480) lo = 2781480
            if (hi > 155701382) hi = 155701382
        }
        print c ":" lo "-" hi
    }' "$work/sites.tsv")
mkfifo "$work/copy"
bcftools view -T "$work/sites.tsv" -v snps -Ob -o "$kg_sites" "$work/copy" &
sites_job=$!
bcftools view -t "$region" "${people[@]}" -V other -c "$min_ac:minor" --threads 2 -Ou "$raw" |
    bcftools annotate -x '^INFO/AC,INFO/AN' -Ou | tee "$work/copy" |
    bcftools view --threads 2 -Oz1 -o "$ref"
wait "$sites_job"
rm -f "$raw"
bcftools index -f "$ref"
bcftools index -f "$kg_sites"

# 3. Your own SNPs, matched to the panel's alleles.
python "$here/match_typed.py" --chrom "$chrom" --lifted "$lifted" --clean-stats "$stats" \
    --panel "$kg_sites" --vcf "$typed" --stats "$outdir/match/$chrom.json"
bcftools index -f "$typed"

# 4. Beagle inputs: a PLINK-style map, and the typed SNPs minus the hidden ones.
gzip -dc "$gmap" | awk -v c="$chrom" 'NR > 1 {print c, ".", $3, $1}' > "$work/map"
bcftools query -f '%CHROM\t%POS\n' "$typed" |
    awk -v p="$holdout" 'BEGIN {srand(20261222)} rand() < p' > "$work/hidden.tsv"
bcftools view -T ^"$work/hidden.tsv" -Oz -o "$work/partial.vcf.gz" "$typed"

run_beagle() {
    beagle "-Xmx$memory" ref="$ref" gt="$1" out="$2" map="$work/map" gp=true \
        window="$window" overlap=2 nthreads="$threads" seed=1 > "$work/beagle.out" 2>&1 || {
        echo "Beagle failed on $chrom:" >&2
        tail -n 30 "$work/beagle.out" >&2
        return 1
    }
}
panel_counts=(-a "$ref" -c "INFO/PANEL_AC:=INFO/AC,INFO/PANEL_AN:=INFO/AN")

# 5. Accuracy run. Compare hidden SNPs with what was imputed.
run_beagle "$work/partial.vcf.gz" "$work/holdout"
bcftools index -f "$work/holdout.vcf.gz"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' -T "$work/hidden.tsv" "$typed" \
    > "$work/truth.tsv"
bcftools annotate "${panel_counts[@]}" -Ou "$work/holdout.vcf.gz" |
    bcftools query -T "$work/hidden.tsv" \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/PANEL_AC\t%INFO/PANEL_AN[\t%GT\t%GP]\n' > "$work/guess.tsv"
awk -F'\t' 'BEGIN {OFS = "\t"; print "chrom", "pos", "ref", "alt", "truth", "panel_ac", "panel_an", "imputed", "gp"}
    NR == FNR {t[$1, $2, $3, $4] = $5; next}
    ($1, $2, $3, $4) in t {print $1, $2, $3, $4, t[$1, $2, $3, $4], $5, $6, $7, $8}' \
    "$work/truth.tsv" "$work/guess.tsv" > "$outdir/holdout/$chrom.tsv"

# 6. Final run with every typed SNP. Beagle's AF and DR2 mean nothing for one person,
#    so they are replaced by the panel's allele counts.
run_beagle "$typed" "$work/full"
cp "$work/full.log" "$outdir/logs/$chrom.beagle.log"
bcftools index -f "$work/full.vcf.gz"
fix=(cat)
if [ "$chrom" = chrX ] && grep -q '"sex": "XY"' "$stats"; then
    # A single X cannot be heterozygous, so such calls are set to missing.
    fix=(bcftools +setGT - -Ou -- -t q -n . -i 'GT="het"')
fi
bcftools annotate "${panel_counts[@]}" -x INFO/AF,INFO/DR2 -Ou "$work/full.vcf.gz" |
    "${fix[@]}" | bcftools view -Ob -o "$outdir/imputed/$chrom.bcf"
bcftools index -f "$outdir/imputed/$chrom.bcf"
