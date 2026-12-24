#!/usr/bin/env python3
"""Find the maternal (mitochondrial) and paternal (Y) haplogroups from the typed SNPs."""
import argparse
import csv
import json
import shutil
import subprocess
from pathlib import Path

MT_TREE = "phylotree-fu-rcrs@1.2"
Y_TREES = {"yfull": "YFull", "isogg": "ISOGG"}
MIN_SITES = 100


def run(command, log):
    """Run a program and keep its messages in a file."""
    with open(log, "w") as fh:
        done = subprocess.run([str(c) for c in command], stdout=fh, stderr=subprocess.STDOUT)
    if done.returncode:
        raise SystemExit(f"{command[0]} failed. Its messages are in {log}")


def write_vcf(path, chrom, length, rows):
    """rows: (position, reference base, observed base)."""
    with open(path, "w") as fh:
        fh.write(f"##fileformat=VCFv4.2\n##contig=<ID={chrom},length={length}>\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tYOU\n")
        for pos, ref, base in rows:
            alt, gt = (".", "0") if base == ref else (base, "1")
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")


def maternal(calls, fasta, work):
    text = subprocess.run(["samtools", "faidx", fasta, "chrM"], check=True, capture_output=True, text=True)
    sequence = "".join(text.stdout.split("\n")[1:]).upper()
    rows = [(pos, sequence[pos - 1], base) for pos, base in calls if pos <= len(sequence)]
    same = sum(ref == base for _, ref, base in rows) / max(len(rows), 1)
    if len(rows) < MIN_SITES or same < 0.9:
        return None, len(rows)
    write_vcf(work / "mt.vcf", "chrM", len(sequence), rows)
    run(["haplogrep3", "classify", "--tree", MT_TREE, "--in", work / "mt.vcf", "--chip", "--hits", "3",
         "--extend-report", "--out", work / "mt.txt"], work / "haplogrep.log")
    with open(work / "mt.txt") as fh:
        return list(csv.DictReader(fh, delimiter="\t")), len(rows)


def paternal(calls, work):
    # Yleaf only needs the observed base, so it is written as the reference base.
    write_vcf(work / "y.vcf", "chrY", 59373566, [(pos, base, base) for pos, base in calls])
    subprocess.run(["bgzip", "-f", work / "y.vcf"], check=True)
    subprocess.run(["bcftools", "index", "-f", work / "y.vcf.gz"], check=True)
    found = {}
    for tree in Y_TREES:
        out = work / tree
        # Yleaf's other trees are left out: these two cover the usual names.
        run(["Yleaf", "-vcf", work / "y.vcf.gz", "-rg", "hg19", "-tree", tree, "-o", out, "-force",
             "--no-ref-inference", "--no-update-check", "-t", "1"], work / f"{tree}.log")
        with open(out / "hg_prediction.hg") as fh:
            found[tree] = next(csv.DictReader(fh, delimiter="\t"), None)
    return found


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("y-mt", "stats", "fasta", "work", "out"):
        p.add_argument(f"--{name}", required=True)
    a = p.parse_args()
    work = Path(a.work)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    calls = {"MT": [], "Y": []}
    with open(a.y_mt) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if len(set(r["genotype"])) == 1:  # both are single copies, so two alleles mean an error
                calls[r["chrom"]].append((int(r["pos_b37"]), r["genotype"][0]))
    with open(a.stats) as fh:
        male = json.load(fh)["sex"] == "XY"

    hits, mt_sites = maternal(sorted(calls["MT"]), a.fasta, work)
    y = paternal(sorted(calls["Y"]), work) if male and len(calls["Y"]) >= MIN_SITES else None

    with open(a.out, "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# Lineage report\n")
        w("The mitochondrial genome comes only from your mother, her mother and so on. The Y chromosome comes "
          "only from your father, his father and so on. Each one follows a single ancestor out of the "
          "thousands you have, so it can differ from your overall ancestry.\n")
        w("## Maternal line\n")
        if hits:
            w("| Rank | Haplogroup | Quality (0 to 1) |\n| --- | --- | --- |")
            for r in hits:
                w(f"| {r['Rank']} | {r['Haplogroup']} | {float(r['Quality']):.2f} |")
            w(f"\nFrom {mt_sites:,} typed positions with Haplogrep 3. The first letter and number are usually "
              "right. The smaller branches after them are often wrong, because the chip reads few positions.\n")
        elif not mt_sites:
            w("**Not available.** Your raw data file has no mitochondrial SNPs. They cannot be imputed from the "
              "rest of the genome, so finding this line needs another test.\n")
        else:
            w(f"**Not found.** Only {mt_sites:,} usable positions, or they do not follow the standard "
              "mitochondrial numbering.\n")
        w("## Paternal line\n")
        if y:
            w("| Tree | Haplogroup | Quality (0 to 1) |\n| --- | --- | --- |")
            for tree, r in y.items():
                # "R-X*(xR-Y,R-Z)" means R-X but none of its branches Y and Z. The list can be very long.
                name = r["Hg"].split("*(")[0] if r else "not found"
                w(f"| {Y_TREES[tree]} | {name} | {r['QC-score'] if r else ''} |")
            w(f"\nFrom {len(calls['Y']):,} typed positions with Yleaf. The two trees name the same branches "
              "differently. The chip reads only part of the tree, so your true branch can be further down.")
        elif male:
            w(f"**Not found.** Only {len(calls['Y']):,} Y positions were typed.")
        else:
            w("Not applicable: the file has no Y chromosome.")


if __name__ == "__main__":
    main()
