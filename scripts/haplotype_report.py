"""Which present-day groups do your haplotypes resemble? SOURCEFIND shares, and the closest group in each region."""
import argparse
import csv
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

COMPARE = ("Europe", "Sub-Saharan Africa", "Indigenous Americas")


def read_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_profiles(path):
    """Mean length copied, as [chromosome, group painted, group copied], with each group's name and region."""
    z = np.load(path)
    return [str(c) for c in z["chroms"]], [str(g) for g in z["groups"]], z["lengths"].astype(float)


def your_lengths(path, group_of, groups):
    """Length that you copy from each group on one chromosome, in cM."""
    head, values = [line.split() for line in Path(path).read_text().splitlines()]
    total = np.zeros(len(groups))
    for person, value in zip(head[1:], values[1:]):
        total[groups.index(group_of[person])] += float(value)
    return total


def shares(rows):
    return rows / rows.sum(-1, keepdims=True)


def fit(target, sources, weight):
    """Shares of zero or more that bring the sources closest to the target, and the misfit that is left."""
    x, y = sources * weight, target * weight
    a, b, s = x @ x.T, x @ y, np.full(len(x), 1 / len(x))
    for _ in range(3000):
        before = s.copy()
        for i in range(len(s)):
            s[i] = max(0, s[i] + (b[i] - a[i] @ s) / a[i, i])
        if np.abs(s - before).max() < 1e-7:
            break
    return s, ((s @ x - y) ** 2).sum()


def closest(profiles, you, groups, region_of, region):
    """Misfit of each group when it is the only one of its region. The other regions keep all their groups."""
    weight = 1 / np.sqrt(profiles.mean(0) + 1e-5)
    others = [i for i, g in enumerate(groups) if region_of[g] != region]
    members = [i for i, g in enumerate(groups) if region_of[g] == region]
    return members, np.array([fit(you, profiles[others + [i]], weight)[1] for i in members])


def sourcefind(work, groups, sources, profiles, you, length, rscript, script):
    """Shares estimated by SOURCEFIND, the mean of its samples.

    Copying is counted over every group, but only the sources may be used in the mixture. They are
    all the groups unless some are too small to stand for anyone, as happens with the clusters.
    """
    work.mkdir(parents=True, exist_ok=True)
    with open(work / "vectors", "w") as fh:
        fh.write("Recipient " + " ".join(groups) + "\n")
        for name, v in [*zip(sources, profiles), ("YOU", you)]:
            fh.write(name + " " + " ".join(f"{x * length:.5f}" for x in v) + "\n")
    (work / "ids").write_text("".join(f"{g} {g} 1\n" for g in [*sources, "YOU"]))
    (work / "settings").write_text(f"""self.copy.ind: 0
num.surrogates: 8
exp.num.surrogates: 3
input.file.ids: {work}/ids
input.file.copyvectors: {work}/vectors
save.file: {work}/unused
copyvector.popnames: {" ".join(groups)}
surrogate.popnames: {" ".join(sources)}
target.popnames: YOU
num.slots: 100
num.iterations: 50000
num.burnin: 10000
num.thin: 500
""")
    result = work / "result"
    result.unlink(missing_ok=True)
    r = subprocess.run([rscript, script, "-c", work / "vectors", "-p", work / "settings", "-t", "YOU", "-o", result,
                        "-i", work / "ids"], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    if not result.exists():
        raise SystemExit("SOURCEFIND failed: " + r.stderr[-500:])
    lines = [line.split() for line in open(result)]
    mean = dict(zip(lines[1][2:], np.array([line[2:] for line in lines[2:]], float).mean(0)))
    return shares(np.array([mean[g] for g in sources]))


def spread(left):
    """Standard error from leaving out one chromosome at a time (jackknife)."""
    n = len(left)
    return np.sqrt((n - 1) / n * ((left - left.mean(0)) ** 2).sum(0))


# Below this share of the painted SNPs, the imputed genotypes carry the painting, and the test on
# masked public people showed shares moving by several points. See README.md.
ENOUGH = 0.9


def sparse_warning(path):
    """The warning to put in the report when the chip covers too few of the painted SNPs."""
    if not path:
        return []
    found = re.search(r"([\d,]+) of the ([\d,]+) SNPs", Path(path).read_text())
    if not found:
        return []
    k, n = (int(x.replace(",", "")) for x in found.groups())
    if k >= ENOUGH * n:
        return []
    return [f"**Your file carries only {100 * k / n:.0f}% of the {n:,} SNPs the reference was painted with, so almost "
            "all of the painting rests on imputed genotypes. In a test where public genomes were cut down to an "
            "older chip and imputed back, regional shares moved by up to 11 points, European genomes picked up a "
            "few per cent of invented African and Asian ancestry, and the closest European group changed for most "
            "people. Read everything below as a rough guide only.**", ""]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("profiles", "people", "groups", "sourcefind", "scratch", "out"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--painted", nargs="+", required=True)
    p.add_argument("--chroms", nargs="+", required=True)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--rscript", default="Rscript", help="the R interpreter to run SOURCEFIND with")
    p.add_argument("--kind", choices=("group", "cluster"), default="group",
                   help="what the rows stand for: named populations, or clusters found by fineSTRUCTURE")
    p.add_argument("--snps", help="the file written by the SNP check, to warn when the chip covers too few of them")
    a = p.parse_args()

    chroms, groups, lengths = load_profiles(a.profiles)
    info = {r["group"]: r for r in read_table(a.groups)}
    region_of = {g: info[g]["region"] for g in groups}
    group_of = {r["person"]: r["group"] for r in read_table(a.people)}
    # A group of one person has no profile of its own, so it can be copied from but cannot be a source.
    sources = [g for g in groups if info[g].get("source", "yes") == "yes"]
    rows = [groups.index(g) for g in sources]
    lengths = lengths[[chroms.index(c) for c in a.chroms]]
    you = np.array([your_lengths(path, group_of, groups) for path in a.painted])
    n = len(you)
    if n < 2:
        raise SystemExit("At least two chromosomes are needed")

    # All chromosomes first, then without each one.
    sets = [np.arange(n)] + [np.delete(np.arange(n), i) for i in range(n)]
    pairs = [(shares(lengths[s].sum(0))[rows], shares(you[s].sum(0))) for s in sets]
    work = Path(a.scratch) / "sourcefind"
    with ThreadPoolExecutor(a.threads) as pool:
        found = np.array(list(pool.map(lambda k: sourcefind(
            work / str(k), groups, sources, *pairs[k], you.sum(), a.rscript, a.sourcefind), range(len(pairs)))))
    best, left = found[0], found[1:]
    fitted = shares(best @ pairs[0][0])
    misfit = 0.5 * np.abs(fitted - pairs[0][1]).sum()

    def line(s, e):
        return f"{100 * s:.1f}% | {100 * max(0, s - 1.96 * e):.0f}-{100 * min(1, s + 1.96 * e):.0f}%"

    regions = list(dict.fromkeys(info[g]["region"] for g in info))
    word, Word = ("cluster", "Cluster") if a.kind == "cluster" else ("group", "Group")
    if a.kind == "cluster":
        text = ["# Haplotype sharing with clusters of the public people", "",
                "Your chromosomes were compared with 1,598 public people (ChromoPainter), and the result was explained as "
                "a mixture of the clusters that fineSTRUCTURE found among those people (SOURCEFIND). The clusters come "
                "from the copying patterns alone, with no population labels, and each one is named here after the "
                f"populations of its people, with how many people it holds in brackets. {len(sources)} of the "
                f"{len(groups)} clusters hold two or more people and can be sources; the rest can only be copied from.",
                "", "Read the shares by region. A single cluster is built from fewer people than a named group, so its "
                "share moves a great deal between chromosomes, and the mixture can swap one cluster for a similar one.",
                ""]
    else:
        text = ["# Haplotype sharing with present-day groups", "",
                "Your chromosomes were compared with 1,598 public people (ChromoPainter), and the result was explained "
                "as a mixture of present-day groups (SOURCEFIND). These groups stand in for your real ancestors. A "
                "population that is not in the public data, such as the Portuguese, Angolans or most Indigenous peoples "
                "of Brazil, cannot appear here: its share goes to similar groups.", ""]
    if n < 22:
        text += [f"**Only {n} chromosomes were used, so expect large errors.**", ""]
    text += sparse_warning(a.snps)
    text += ["## By region", "", "| Region | Share | Range |", "|---|---|---|"]
    for region in regions:
        i = [k for k, g in enumerate(sources) if region_of[g] == region]
        if i:
            text.append(f"| {region} | {line(best[i].sum(), spread(left[:, i].sum(1)))} |")
    text += ["", "North African or Middle Eastern shares below 2% mean little: Spaniards in the test had 0 to 1.6%.", "",
             f"## Closest {word} in each region", "",
             f"Here each region may use only one {word} at a time. The best {word} has a misfit of 1. A {word} close to 1 "
             "fits almost as well. \"Wins\" counts how often it stays the best when one chromosome is left out.", ""]
    for region in COMPARE:
        i = [k for k, g in enumerate(sources) if region_of[g] == region]
        if not i or best[i].sum() < 0.02:
            text += [f"**{region}:** less than 2%, too little to compare {word}s.", ""]
            continue
        members, m = closest(*pairs[0], sources, region_of, region)
        wins = np.bincount([closest(*q, sources, region_of, region)[1].argmin() for q in pairs[1:]], minlength=len(members))
        text += [f"**{region}**", "", f"| {Word} | Misfit | Wins |", "|---|---|---|"]
        text += [f"| {info[sources[members[k]]]['name']} | {m[k] / m.min():.2f} | {wins[k]} of {n} |" for k in np.argsort(m)[:4]]
        text.append("")
    text += ["A close result does not name a country. For example, 11 of 95 Spaniards were closer to the French than to other "
             f"Spaniards.", "", f"## All {word}s (unstable between similar {word}s)", "",
             f"| {Word} | Region | Share | Range |", "|---|---|---|---|"]
    error = spread(left)
    for k in np.argsort(-best):
        if best[k] >= 0.005:
            text.append(f"| {info[sources[k]]['name']} | {region_of[sources[k]]} | {line(best[k], error[k])} |")
    text += ["", f"{Word}s below 0.5% are not shown. SOURCEFIND can split one ancestry among similar {word}s, so use the "
             "first two sections, and not single rows of this table. The ranges come from leaving out one chromosome at a "
             "time. They do not include errors from populations that are missing in the public data.", "",
             f"Distance between your profile and the fitted mixture: {misfit:.3f}. Puerto Ricans and Colombians had "
             "0.020 to 0.040. A normal value does not show that your real sources are in the data."]
    out = Path(a.out)
    out.write_text("\n".join(text) + "\n")
    with open(out.with_name("shares.tsv"), "w") as fh:
        fh.write("region\tgroup\tshare\tstandard_error\n")
        fh.writelines(f"{region_of[g]}\t{g}\t{best[k]:.5f}\t{error[k]:.5f}\n" for k, g in enumerate(sources))
    print(f"Written: {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
