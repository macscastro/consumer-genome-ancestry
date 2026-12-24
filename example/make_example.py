#!/usr/bin/env python3
"""Write one public 1000 Genomes person's chromosome 22 as a MyHeritage-style file.

Usage: make_example.py PANEL.vcf.gz SNPS.tsv PERSON OUT.csv

SNPS.tsv holds positions only, no one's genotypes: a random draw of about 9,000 common SNPs, not the
layout of any company's chip.
"""
import csv
import subprocess
import sys
from pathlib import Path

COMPLEMENT = dict(zip("ACGT", "TGCA"))
NO_CALL_EVERY = 200  # real files have some SNPs that were not read


def main():
    panel, snps, person, out = sys.argv[1:]
    with open(snps) as fh:
        wanted = {int(r["pos_b38"]): (int(r["pos_b37"]), r["strand"]) for r in csv.DictReader(fh, delimiter="\t")}
    # The whole chromosome is read once: that is faster than looking up each place.
    view = ["bcftools", "view", "-v", "snps", "-m2", "-M2", "-q", "0.01:minor", "-Ou", panel]
    query = ["bcftools", "query", "-s", person, "-f", "%POS\t%REF\t%ALT[\t%GT]\n"]
    found = {}
    with subprocess.Popen(view, stdout=subprocess.PIPE) as reader:
        with subprocess.Popen(query, stdin=reader.stdout, stdout=subprocess.PIPE, text=True) as rows:
            reader.stdout.close()
            for line in rows.stdout:
                pos, ref, alt, genotype = line.split()
                # Some places have two records. A/T and C/G SNPs are left out, as chips mostly do.
                if int(pos) in wanted and COMPLEMENT[ref] != alt:
                    pos_b37, strand = wanted[int(pos)]
                    letters = "".join(sorted((ref, alt)[int(a)] for a in genotype.split("|")))
                    found[pos_b37] = letters if strand == "+" else "".join(COMPLEMENT[b] for b in letters)
    if reader.returncode or rows.returncode or len(found) != len(wanted):
        raise SystemExit(f"Read {len(found)} of {len(wanted)} SNPs from {panel}")
    lines = ["##fileformat=MyHeritage", "##format=MHv1.0", "##reference=build37", "#",
             f"# Example data: {person} from the public 1000 Genomes Project, chromosome 22 only.",
             "RSID,CHROMOSOME,POSITION,RESULT"]
    for n, pos in enumerate(sorted(found), 1):
        lines.append(f'"example{pos}","22","{pos}","{"--" if n % NO_CALL_EVERY == 0 else found[pos]}"')
    Path(out).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
