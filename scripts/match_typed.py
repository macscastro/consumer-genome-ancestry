#!/usr/bin/env python3
"""Write one chromosome of your typed SNPs as a VCF, using the panel's alleles."""
import argparse
import gzip
import json
import subprocess
from collections import Counter, defaultdict

from clean_and_lift import COMPLEMENT

CHROM_LENGTHS = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468, "chrX": 156040895,
}
# Array errors make up well under 1% of SNPs. More than this means the wrong strand or build.
MAX_MISMATCH = 0.05


def panel_variants(bcfs):
    """Return {(chrom, pos): [(ref, alt, ac, an), ...]}."""
    panel = defaultdict(list)
    for bcf in bcfs:
        cmd = ["bcftools", "query", "-f", r"%CHROM\t%POS\t%REF\t%ALT\t%AC\t%AN\n", bcf]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                chrom, pos, ref, alts, acs, an = line.split()
                for alt, ac in zip(alts.split(","), acs.split(",")):
                    if len(ref) == 1 and alt in COMPLEMENT:
                        panel[(chrom, int(pos))].append((ref, alt, int(ac), int(an)))
        if proc.returncode:
            raise SystemExit(f"bcftools query failed on {bcf}")
    return panel


def best_variant(genotype, variants):
    """The commonest panel variant whose two alleles explain the genotype."""
    fits = [v for v in variants if set(genotype) <= {v[0], v[1]}]
    return max(fits, key=lambda v: v[2]) if fits else None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("chrom", "lifted", "clean-stats", "panel", "vcf", "stats"):
        p.add_argument(f"--{name}", required=True)
    a = p.parse_args()

    with open(a.clean_stats) as fh:
        single_x = a.chrom == "chrX" and json.load(fh)["sex"] == "XY"
    panel = panel_variants([a.panel])
    counts = Counter()
    rows = []
    with gzip.open(a.lifted, "rt") as fh:
        next(fh)
        for line in fh:
            chrom, pos, rsid, _, gt = line.rstrip("\n").split("\t")
            if chrom != a.chrom:
                continue
            counts["typed"] += 1
            variants = panel.get((chrom, int(pos)))
            if not variants:
                counts["not_in_panel"] += 1
                continue
            hit = best_variant(gt, variants)
            if not hit:
                flipped = "".join(COMPLEMENT[b] for b in gt)
                counts["other_strand" if best_variant(flipped, variants) else "allele_mismatch"] += 1
                continue
            if len(gt) == 1:
                gt *= 2
            alleles = sorted("0" if b == hit[0] else "1" for b in gt)
            # A single X is written as two identical alleles: with one allele, Beagle
            # imputes the same genotypes but leaves out their probabilities.
            if single_x and len(set(alleles)) > 1:
                counts["x_het_dropped"] += 1
                continue
            counts["used"] += 1
            rows.append((int(pos), rsid or ".", hit[0], hit[1], "/".join(alleles)))

    wrong = counts["other_strand"] + counts["allele_mismatch"]
    compared = counts["used"] + counts["x_het_dropped"] + wrong
    if not counts["used"]:
        raise SystemExit(f"No SNPs on {a.chrom} match the panel.")
    if wrong > MAX_MISMATCH * compared:
        raise SystemExit(f"{wrong:,} of {compared:,} SNPs on {a.chrom} disagree with the panel's "
                         "alleles. The file is probably not on the forward strand of build 37.")

    rows.sort()
    proc = subprocess.Popen(["bcftools", "view", "-Oz", "-o", a.vcf, "-"],
                            stdin=subprocess.PIPE, text=True)
    out = proc.stdin
    out.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
    out.write(f"##contig=<ID={a.chrom},length={CHROM_LENGTHS[a.chrom]}>\n")
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
    for pos, rsid, ref, alt, gt in rows:
        out.write(f"{a.chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\t.\t.\tGT\t{gt}\n")
    out.close()
    if proc.wait():
        raise SystemExit("bcftools could not write the VCF.")
    with open(a.stats, "w") as fh:
        json.dump({"chrom": a.chrom, **counts}, fh, indent=2)


if __name__ == "__main__":
    main()
