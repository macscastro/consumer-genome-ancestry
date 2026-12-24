#!/usr/bin/env python3
"""Reduce the GWAS Catalog (its zip file) to the associations that can be matched to a genotype."""
import csv
import io
import sys
import zipfile

COLUMNS = ["DISEASE/TRAIT", "MAPPED_TRAIT", "MAPPED_GENE", "P-VALUE", "OR or BETA", "95% CI (TEXT)",
           "RISK ALLELE FREQUENCY", "INITIAL SAMPLE SIZE", "PUBMEDID", "STUDY ACCESSION"]
SIGNIFICANT = 5e-8


def main():
    csv.field_size_limit(10**9)
    categories = {}
    with open(sys.argv[1]) as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            categories.setdefault(r["EFO term"], r["Parent term"])
    print("chrom", "pos", "allele", "rsid", "category", *COLUMNS, sep="\t")
    archive = zipfile.ZipFile(sys.argv[2])
    text = io.TextIOWrapper(archive.open(archive.namelist()[0]), encoding="utf-8")
    for r in csv.DictReader(text, delimiter="\t", quoting=csv.QUOTE_NONE):
        rsid, _, allele = r["STRONGEST SNP-RISK ALLELE"].strip().rpartition("-")
        # Entries for a pair of SNPs, or without a known risk allele, cannot be matched.
        if not (r["CHR_POS"].isdigit() and rsid.startswith("rs") and allele and set(allele) <= set("ACGT")):
            continue
        try:
            if float(r["P-VALUE"]) > SIGNIFICANT:
                continue
        except ValueError:
            continue
        category = categories.get(r["MAPPED_TRAIT"].split(", ")[0], "Not classified")
        print(f"chr{r['CHR_ID']}", r["CHR_POS"], allele, rsid, category, *(r[c] for c in COLUMNS), sep="\t")


if __name__ == "__main__":
    main()
