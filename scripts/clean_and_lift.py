#!/usr/bin/env python3
"""Clean a consumer DNA file (build 37) and lift its SNPs to GRCh38.

Uses only the standard library. Every input row ends up in exactly one place:
the lifted file, the Y/MT file, or the excluded file with a reason.
"""
import argparse
import csv
import gzip
import json
import re
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
AUTOSOMES = [str(c) for c in range(1, 23)]
LIFTED = AUTOSOMES + ["X"]
ORDER = {c: i for i, c in enumerate(LIFTED)}
CHROM_ALIASES = {"23": "X", "24": "Y", "25": "X", "XY": "X", "M": "MT", "26": "MT"}
# Pseudoautosomal regions of X on build 37, where males have two copies.
X_PAR_B37 = [(60001, 2699520), (154931044, 155260560)]


# Column names, in order, for each company's file. Genera uses MyHeritage's, but has no comments.
FORMATS = {
    "MyHeritage": ["rsid", "chromosome", "position", "result"],
    "23andMe": ["rsid", "chromosome", "position", "genotype"],
    "AncestryDNA": ["rsid", "chromosome", "position", "allele1", "allele2"],
}
BUILD_37 = re.compile(r"build\s*=?\s*37|grch37|hg19", re.IGNORECASE)
OTHER_BUILD = re.compile(r"build\s*=?\s*3[5689]|grch3[68]|hg1[78]|hg38", re.IGNORECASE)

# 10,000 autosomal SNPs that are on both the Illumina GSA and OmniExpress chips, from Illumina's
# manifests, with their build 37 positions and forward-strand alleles. No A/T or C/G SNPs.
KNOWN_SNPS = Path(__file__).with_name("known_snps.b37.tsv")
MIN_KNOWN = 50
# The usual chips have about 200 SNPs per million bases. Old ones with some 65,000 SNPs have about 20.
MIN_SNPS_PER_MB = 100


def open_raw(path):
    """Open a text file, compressed with gzip or not."""
    with open(path, "rb") as fh:
        start = fh.read(4)
    if start == b"PK\x03\x04":
        raise SystemExit("This is a zip file. Unzip it first, and use the file inside.")
    opener = gzip.open if start[:2] == b"\x1f\x8b" else open
    return opener(path, "rt", newline="", encoding="utf-8-sig")


def split_row(line):
    """Split one line on tabs, or as quoted CSV when it has none."""
    line = line.rstrip("\r\n")
    cells = line.split("\t") if "\t" in line else next(csv.reader([line]), [])
    return [c.strip() for c in cells]


def read_raw(path):
    """Return (company, says_build_37, rows), with rows giving (rsid, chrom, pos, genotype).

    The company is recognised by its column names. A file whose comments name another build
    is refused. Some files, such as Genera's, name none: check_build() then has to decide.
    """
    comments, company, first_row = [], None, None
    fh = open_raw(path)
    for line in fh:
        if not line.strip():
            continue
        # 23andMe puts its column names in the last comment line.
        columns = [c.lower() for c in split_row(line.lstrip("# "))]
        company = next((k for k, v in FORMATS.items() if v == columns), None)
        if company:
            break
        if not line.startswith("#"):
            first_row = line.strip()[:80]
            break
        comments.append(line)
    if not company:
        fh.close()
        raise SystemExit("This does not look like a MyHeritage, Genera, 23andMe or AncestryDNA file. "
                         f"First line after the comments: {first_row}")
    says_37 = bool(BUILD_37.search("".join(comments)))
    if not says_37 and OTHER_BUILD.search("".join(comments)):
        fh.close()
        raise SystemExit("The comments at the top of the file name another build than build 37 "
                         "(GRCh37). Other builds are not supported.")
    n_columns = len(columns)
    if company == "MyHeritage" and "myheritage" not in "".join(comments).lower():
        company = "Genera"

    def rows():
        with fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                cells = split_row(line)
                if len(cells) != n_columns:
                    raise SystemExit(f"Malformed row: {line.strip()[:80]}")
                rsid, chrom, pos = cells[:3]
                chrom = chrom.upper().removeprefix("CHR")
                yield rsid, CHROM_ALIASES.get(chrom, chrom), int(pos), "".join(cells[3:]).upper()

    return company, says_37, rows()


def genotype_class(genotype):
    if genotype and set(genotype) <= set("ACGT") and len(genotype) <= 2:
        return "called"
    if genotype and set(genotype) <= set("ID"):
        return "indel"
    if set(genotype) <= set("-0N. "):
        return "no_call"
    return "unrecognised"


class Liftover:
    """Minimal reader for UCSC chain files (1-based positions in and out)."""

    def __init__(self, path):
        blocks = defaultdict(list)
        self.sizes = {}  # length of each build 37 chromosome
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.split()
                if not f or line.startswith("#"):
                    continue
                if f[0] == "chain":
                    src = f[2].removeprefix("chr")
                    self.sizes[src] = int(f[3])
                    src_pos, dst, dst_size = int(f[5]), f[7], int(f[8])
                    dst_strand, dst_pos = f[9], int(f[10])
                    continue
                size = int(f[0])
                blocks[src].append((src_pos, src_pos + size, dst, dst_strand, dst_pos, dst_size))
                if len(f) == 3:
                    src_pos += size + int(f[1])
                    dst_pos += size + int(f[2])
        self.blocks = {c: sorted(b) for c, b in blocks.items()}
        self.starts = {c: [b[0] for b in bl] for c, bl in self.blocks.items()}

    def __call__(self, chrom, pos):
        """Return (chrom, pos, strand) or None."""
        zero = pos - 1
        i = bisect_right(self.starts.get(chrom, []), zero) - 1
        if i < 0:
            return None
        start, end, dst, strand, dst_start, dst_size = self.blocks[chrom][i]
        if zero >= end:
            return None
        out = dst_start + zero - start
        if strand == "-":
            out = dst_size - 1 - out
        return dst, out + 1, strand


def check_build(rows, says_37, lift):
    """Compare well-known SNPs in the file with their build 37 positions and alleles.

    Stops if the build or the strand is wrong. Returns the counts for the report.
    """
    with open(KNOWN_SNPS) as fh:
        known = {r["rsid"]: (r["chrom"], int(r["pos"]), set(r["alleles"]))
                 for r in csv.DictReader(fh, delimiter="\t")}
    n = Counter(found=0, in_place=0, build_38=0, forward=0, reverse=0)
    for rsid, chrom, pos, gt in rows:
        if rsid not in known:
            continue
        n["found"] += 1
        chrom_37, pos_37, alleles = known[rsid]
        if (chrom, pos) != (chrom_37, pos_37):
            hit = lift(chrom_37, pos_37)
            n["build_38"] += hit is not None and hit[:2] == (f"chr{chrom}", pos)
            continue
        n["in_place"] += 1
        if genotype_class(gt) == "called":
            n["forward"] += set(gt) <= alleles
            n["reverse"] += {COMPLEMENT[b] for b in gt} <= alleles
    if n["found"] < MIN_KNOWN:
        if says_37:
            return dict(n)
        raise SystemExit(f"The file does not say which genome build it uses, and only {n['found']} well-known "
                         "SNPs were found in it, too few to check. If you are sure that it is build 37 "
                         "(GRCh37), add this line at the top of the file: ##reference=build37")
    if n["in_place"] < 0.95 * n["found"]:
        guess = " They fit build 38 (GRCh38)." if n["build_38"] > 0.5 * n["found"] else ""
        raise SystemExit(f"Only {n['in_place']:,} of {n['found']:,} well-known SNPs are at their build 37 (GRCh37) "
                         f"positions.{guess} Other builds are not supported.")
    if n["reverse"] > 0.05 * (n["forward"] + n["reverse"]):
        raise SystemExit(f"{n['reverse']:,} of {n['forward'] + n['reverse']:,} well-known SNPs have the letters of "
                         "the reverse strand. Only files on the forward strand are supported.")
    return dict(n)


def in_x_par(pos):
    return any(a <= pos <= b for a, b in X_PAR_B37)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("raw", "chain", "lifted", "excluded", "y-mt", "stats"):
        p.add_argument(f"--{name}", required=True)
    a = p.parse_args()

    counts = Counter()
    per_chrom = defaultdict(Counter)
    excluded = []
    by_position = defaultdict(list)

    company, says_37, rows = read_raw(a.raw)
    rows = list(rows)
    lift = Liftover(a.chain)
    known = check_build(rows, says_37, lift)
    for rsid, chrom, pos, gt in rows:
        counts["rows"] += 1
        kind = genotype_class(gt)
        # Men have one letter on X, Y and MT in some files. Elsewhere one letter is half a call.
        if kind == "called" and len(gt) == 1 and chrom in AUTOSOMES:
            kind = "half_call"
        per_chrom[chrom][kind] += 1
        if kind == "called":
            by_position[(chrom, pos)].append((rsid, gt))
        else:
            excluded.append((rsid, chrom, pos, gt, kind))

    # One call per position. Probes that disagree with each other are all dropped.
    calls = []
    for (chrom, pos), probes in by_position.items():
        if len({"".join(sorted(gt)) for _, gt in probes}) > 1:
            excluded += [(r, chrom, pos, g, "duplicate_discordant") for r, g in probes]
            continue
        calls.append((chrom, pos, *probes[0]))
        excluded += [(r, chrom, pos, g, "duplicate_same_call") for r, g in probes[1:]]

    # Sex and heterozygosity.
    auto = [gt for c, _, _, gt in calls if c in ORDER and c != "X" and len(gt) == 2]
    x_nonpar = [gt for c, pos, _, gt in calls if c == "X" and not in_x_par(pos)]
    het = lambda gts: sum(len(set(g)) == 2 for g in gts) / len(gts) if gts else None
    y = per_chrom["Y"]
    y_total = y["called"] + y["no_call"]
    x_het, y_rate = het(x_nonpar), (y["called"] / y_total if y_total else None)
    if x_het is None:
        sex = "not determined (no X calls)"
    elif x_het < 0.02 and (y_rate or 0) > 0.5:
        sex = "XY"
    elif x_het > 0.05 and (y_rate or 0) < 0.3:
        sex = "XX"
    else:
        sex = "unclear, check the X and Y numbers"

    with open(a.y_mt, "w") as fh:
        fh.write("rsid\tchrom\tpos_b37\tgenotype\n")
        for chrom, pos, rsid, gt in sorted(c for c in calls if c[0] in ("Y", "MT")):
            fh.write(f"{rsid}\t{chrom}\t{pos}\t{gt}\n")
            counts["y_mt"] += 1

    # Liftover.
    lifted = defaultdict(list)
    for chrom, pos, rsid, gt in calls:
        if chrom in ("Y", "MT"):
            continue
        if chrom not in ORDER:
            excluded.append((rsid, chrom, pos, gt, "other_chromosome"))
            continue
        counts["to_lift"] += 1
        hit = lift(chrom, pos)
        if hit is None:
            excluded.append((rsid, chrom, pos, gt, "not_lifted"))
            continue
        new_chrom, new_pos, strand = hit
        if new_chrom != f"chr{chrom}":
            excluded.append((rsid, chrom, pos, gt, "lifted_to_other_contig"))
            continue
        new_gt = gt
        if strand == "-":
            counts["strand_flipped_by_liftover"] += 1
            new_gt = "".join(COMPLEMENT[b] for b in gt)
        lifted[(chrom, new_pos)].append((rsid, pos, gt, new_gt))

    n = 0
    with gzip.open(a.lifted, "wt") as out:
        out.write("chrom\tpos_b38\trsid\tpos_b37\tgenotype\n")
        for chrom, pos in sorted(lifted, key=lambda k: (ORDER[k[0]], k[1])):
            hits = lifted[(chrom, pos)]
            if len(hits) > 1:
                excluded += [(r, chrom, p37, g, "two_positions_lift_to_one") for r, p37, g, _ in hits]
                continue
            rsid, pos37, _, gt = hits[0]
            out.write(f"chr{chrom}\t{pos}\t{rsid}\t{pos37}\t{gt}\n")
            n += 1
    counts["lifted"] = n

    with gzip.open(a.excluded, "wt") as fh:
        fh.write("rsid\tchrom\tpos_b37\tgenotype\treason\n")
        for row in excluded:
            fh.write("\t".join(map(str, row)) + "\n")

    if counts["rows"] != counts["lifted"] + counts["y_mt"] + len(excluded):
        raise SystemExit("Row accounting failed: some rows were lost or counted twice.")

    # Counted over the chromosomes that have SNPs, so that a file with one chromosome is not "sparse".
    length = sum(lift.sizes[c] for c in {c for c, _ in lifted})
    per_mb = 1e6 * n / length if length else 0
    if per_mb < MIN_SNPS_PER_MB:
        print(f"WARNING: this file has few SNPs: {n:,} usable, or {per_mb:.0f} per million bases, where most "
              "chips have about 200. Many imputed variants will be wrong or uncertain. Check the accuracy table "
              "in imputation_report.md before you trust the results.", file=sys.stderr)

    called = sum(c["called"] for c in per_chrom.values())
    missing = sum(c["no_call"] for c in per_chrom.values())
    auto_n = sum(per_chrom[c]["called"] + per_chrom[c]["no_call"] for c in AUTOSOMES)
    stats = {
        "company": company,
        **counts,
        "call_rate": called / (called + missing),
        "autosomal_call_rate":
            sum(per_chrom[c]["called"] for c in AUTOSOMES) / auto_n if auto_n else None,
        "autosomal_het_rate": het(auto),
        "x_het_rate": x_het,
        "y_call_rate": y_rate,
        "sex": sex,
        "lift_rate": n / counts["to_lift"] if counts["to_lift"] else None,
        "snps_per_mb": per_mb,
        "known_snps": known,
        "excluded": dict(Counter(r[-1] for r in excluded)),
        "per_chrom": {c: dict(v) for c, v in per_chrom.items()},
    }
    with open(a.stats, "w") as fh:
        json.dump(stats, fh, indent=2)


if __name__ == "__main__":
    main()
