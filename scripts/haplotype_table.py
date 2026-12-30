"""Which painted reference fits your file best? Prints its name, or nothing for the default one.

A file can only be painted against a reference painted with the SNPs the file itself carries. The
default tables in `haplotypes/` were painted with the SNPs of an Illumina GSA chip; `haplotypes/chips/`
holds one table per older chip. This picks the table your file covers best.
"""
import argparse
import gzip
from pathlib import Path


def covered(snps, yours, chroms):
    """How many of a table's SNPs your file has, and how many it has in all."""
    have, k, n = set(), 0, 0
    with gzip.open(snps, "rt") as fh:
        for line in fh:
            if line.split("\t", 1)[0] in chroms:
                n += 1
                if line.strip() in yours:
                    k += 1
    return k, n


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--typed", required=True, help="the SNPs your file types, as chrom, position, ref, alt")
    p.add_argument("--tables", default="haplotypes", help="the folder holding the default table and chips/")
    p.add_argument("--chroms", nargs="+", help="which chromosomes to count; by default those your file has")
    p.add_argument("--least", type=float, default=0.9)
    p.add_argument("--report", help="where to write what each table covers")
    a = p.parse_args()

    yours = {line.strip() for line in open(a.typed)}
    chroms = {f"chr{c}" for c in a.chroms} if a.chroms else {line.split("\t", 1)[0] for line in yours}
    tables = [("", Path(a.tables))] + sorted(
        (d.name, d) for d in (Path(a.tables) / "chips").glob("*") if (d / "snps.b38.tsv.gz").exists())
    found = []
    for name, folder in tables:
        k, n = covered(folder / "snps.b38.tsv.gz", yours, chroms)
        found.append((k / n, k, n, name))
    found.sort(reverse=True)
    if a.report:
        Path(a.report).write_text("".join(
            f"{name or 'default'}\t{k}\t{n}\t{100 * share:.1f}%\n" for share, k, n, name in found))
    # The default table is preferred when it is good enough: it holds the most SNPs.
    enough = [f for f in found if f[0] >= a.least]
    print(next((name for _, _, _, name in enough if name == ""), enough[0][3] if enough else found[0][3]))


if __name__ == "__main__":
    main()
