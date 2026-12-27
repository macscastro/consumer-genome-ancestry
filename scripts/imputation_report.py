#!/usr/bin/env python3
"""Summarise imputation: accuracy on hidden SNPs, and usable variants by frequency."""
import argparse
import csv
import json
import subprocess
from collections import Counter

from clean_and_lift import MIN_KNOWN, MIN_SNPS_PER_MB

BINS = [(0, 0.005), (0.005, 0.01), (0.01, 0.05), (0.05, 0.5000001)]
CUTOFFS = [0, 0.9, 0.95, 0.99]


def bin_of(ac, an):
    af = ac / an
    maf = min(af, 1 - af)
    return next(i for i, (lo, hi) in enumerate(BINS) if lo <= maf < hi)


def label(i):
    lo, hi = BINS[i]
    return f"{100 * lo:g}-{100 * min(hi, 0.5):g}%"


def dose(gt):
    return None if "." in gt else gt.count("1")


def share(a, b):
    return f"{100 * a / b:.1f}%" if b else "n/a"


def pct(x):
    return "n/a" if x is None else f"{100 * x:.2f}%"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True)
    p.add_argument("--clean-stats", required=True)
    p.add_argument("--holdout", nargs="+", required=True)
    p.add_argument("--match", nargs="+", required=True)
    p.add_argument("--bcf", nargs="+", required=True)
    a = p.parse_args()

    # Hidden SNPs. "Informative" leaves out pairs where truth and guess are both two
    # copies of the common allele, which would make rare variants look easy.
    acc = [[Counter() for _ in CUTOFFS] for _ in BINS]
    for path in a.holdout:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ac, an = int(r["panel_ac"]), int(r["panel_an"])
                truth, guess = dose(r["truth"]), dose(r["imputed"])
                gp = max(map(float, r["gp"].split(",")))
                common = 2 if ac / an > 0.5 else 0
                informative = truth != common or guess != common
                for j, cutoff in enumerate(CUTOFFS):
                    c = acc[bin_of(ac, an)][j]
                    c["n"] += 1
                    if gp >= cutoff:
                        c["kept"] += 1
                        c["right"] += truth == guess
                        c["inf"] += informative
                        c["inf_right"] += informative and truth == guess

    match = Counter()
    for path in a.match:
        with open(path) as fh:
            match.update({k: v for k, v in json.load(fh).items() if k != "chrom"})

    usable = [Counter() for _ in BINS]
    for path in a.bcf:
        cmd = ["bcftools", "query", "-f",
               r"%INFO/PANEL_AC\t%INFO/PANEL_AN\t%INFO/IMP[\t%GT\t%GP]\n", path]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                ac, an, imp, gt, gp = line.rstrip("\n").split("\t")
                if ac == "." or "." in gt:
                    continue
                c = usable[bin_of(int(ac), int(an))]
                typed = imp != "1"
                c["typed"] += typed
                if not typed:
                    c["imputed"] += 1
                    c["pass"] += max(map(float, gp.split(","))) >= 0.95
        if proc.returncode:
            raise SystemExit(f"bcftools query failed on {path}")

    with open(a.clean_stats) as fh:
        clean = json.load(fh)
    wrong = match["other_strand"] + match["allele_mismatch"]
    mismatch = wrong / (match["used"] + match["x_het_dropped"] + wrong)
    call_rate, lift_rate = clean["autosomal_call_rate"], clean["lift_rate"]
    checks = [
        ("Autosomal call rate", pct(call_rate), "at least 97%", (call_rate or 0) >= 0.97),
        ("SNPs lifted to GRCh38", pct(lift_rate), "at least 95%", (lift_rate or 0) >= 0.95),
        ("SNPs that disagree with the panel's alleles", pct(mismatch), "below 1%", mismatch < 0.01),
    ]
    # Results started with the first version of this tool do not have the next two.
    per_mb = clean.get("snps_per_mb")
    if per_mb is not None:
        checks.append(("SNPs per million bases", f"{per_mb:.0f}", f"at least {MIN_SNPS_PER_MB}",
                       per_mb >= MIN_SNPS_PER_MB))
    known = clean.get("known_snps", {"found": 0})
    if known["found"] >= MIN_KNOWN:
        rate = known["in_place"] / known["found"]
        checks.insert(0, ("Well-known SNPs at their build 37 position", pct(rate), "at least 95%", rate >= 0.95))

    with open(a.out, "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# Imputation report\n")
        w("Imputed variants rarer than 1% are often wrong. Do not interpret them one by one, "
          "and do not use any of this for medical decisions.\n")
        w("## Your file\n")
        w(f"Read as a {clean['company']} file with {clean['rows']:,} rows. "
          f"Genetic sex: {clean['sex']}.\n")
        w("| Check | Value | Wanted | Result |\n| --- | --- | --- | --- |")
        for name, value, wanted, ok in checks:
            w(f"| {name} | {value} | {wanted} | {'PASS' if ok else 'CHECK'} |")
        w()
        w("## Typed SNPs matched to the 1000 Genomes 30x panel\n")
        w("| Item | SNPs |\n| --- | --- |")
        for key, name in (("typed", "Typed and lifted to GRCh38"),
                          ("used", "**Used for phasing and imputation**"),
                          ("not_in_panel", "Not in the panel, or seen fewer than 5 times there"),
                          ("other_strand", "Alleles match only on the other strand"),
                          ("allele_mismatch", "Alleles do not match"),
                          ("x_het_dropped", "Heterozygous on a single X, dropped")):
            w(f"| {name} | {match[key]:,} ({share(match[key], match['typed'])}) |")
        w("\n## Accuracy on your own hidden SNPs\n")
        w("GP is Beagle's probability for its best guess. \"Informative\" SNPs are those where your "
          "genotype or the guess has at least one copy of the rarer allele. Array SNPs sit in "
          "well-covered regions, so untyped variants will do somewhat worse than this.\n")
        w("| Allele frequency | GP cutoff | Hidden SNPs | Kept | Correct, all | Informative SNPs | Correct, informative |")
        w("| --- | --- | --- | --- | --- | --- | --- |")
        for i in range(len(BINS)):
            for j, cutoff in enumerate(CUTOFFS):
                c = acc[i][j]
                w(f"| {label(i)} | {cutoff or 'none'} | {c['n']:,} | {share(c['kept'], c['n'])} | "
                  f"{share(c['right'], c['kept'])} | {c['inf']:,} | {share(c['inf_right'], c['inf'])} |")
        w("\n## Variants\n")
        w("| Allele frequency | Typed | Imputed | Imputed with GP 0.95 or more |")
        w("| --- | --- | --- | --- |")
        for i, c in enumerate(usable):
            w(f"| {label(i)} | {c['typed']:,} | {c['imputed']:,} | {c['pass']:,} ({share(c['pass'], c['imputed'])}) |")


if __name__ == "__main__":
    main()
