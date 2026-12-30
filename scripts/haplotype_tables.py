"""Make the tables the tool ships from a painting of the reference people. No genotypes are written.

The painting itself is done once, elsewhere, and gives the length each reference person copies from
each other reference person. This turns that into the mean length copied between groups, and between
the clusters fineSTRUCTURE found, which is all the report needs. With --sites it also writes the SNP
list of a table painted with one chip's SNPs.
"""
import argparse
import csv
import gzip
from pathlib import Path

import numpy as np


def read_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def between(matrix, labels, groups):
    """Mean length copied between groups: [chromosome, group painted, group copied].

    A person is never copied from themselves, so a group's copying from itself is measured on one
    person fewer and is scaled up to match. A group of one person has nothing to scale.
    """
    sizes = {g: int((labels == g).sum()) for g in groups}
    columns = np.stack([matrix[:, :, labels == g].sum(2) for g in groups], 2)
    for i, g in enumerate(groups):
        if sizes[g] > 1:
            columns[:, labels == g, i] *= sizes[g] / (sizes[g] - 1)
    return np.stack([columns[:, labels == g].mean(1) for g in groups], 1)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--painting", required=True, help="profiles.npz: lengths between reference people")
    p.add_argument("--tables", required=True, help="a table folder to take the people, groups and SNPs from")
    p.add_argument("--out", required=True, help="the table folder to write")
    p.add_argument("--sites", help="chrom and position of the chip's markers, if this table is for one chip")
    a = p.parse_args()

    z = np.load(a.painting)
    people = [str(s) for s in z["reference_people"]]
    matrix = z["reference"].astype(float)
    out, tables = Path(a.out), Path(a.tables)
    (out / "clusters").mkdir(parents=True, exist_ok=True)
    for kind in ("", "clusters/"):
        group_of = {r["person"]: r["group"] for r in read_table(tables / f"{kind}people.tsv")}
        groups = [r["group"] for r in read_table(tables / f"{kind}groups.tsv")]
        labels = np.array([group_of[s] for s in people])
        if set(labels) - set(groups):
            raise SystemExit(f"Groups missing from {kind}groups.tsv: {sorted(set(labels) - set(groups))}")
        np.savez_compressed(out / f"{kind}profiles.npz", chroms=z["chroms"], groups=groups,
                            lengths=between(matrix, labels, groups).astype("f4"))
        for name in ("people.tsv", "groups.tsv"):
            (out / kind / name).write_bytes((tables / kind / name).read_bytes())
    if "parameters" in z.files:
        (out / "parameters.txt").write_text(str(z["parameters"]).strip() + "\n")
    if a.sites:
        keep = {tuple(line.split()[:2]) for line in open(a.sites)}
        with gzip.open(tables / "snps.b38.tsv.gz", "rt") as fh, gzip.open(out / "snps.b38.tsv.gz", "wt") as g:
            kept = [line for line in fh if tuple(line.split("\t")[:2]) in keep]
            g.writelines(kept)
        print(f"{len(kept)} SNPs")
    print(f"Written: {out}")


if __name__ == "__main__":
    main()
