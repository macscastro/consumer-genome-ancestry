#!/usr/bin/env python3
"""PCA of 1000 Genomes + HGDP, with your genotypes projected onto it."""
import argparse
import csv
import math
import random
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

YOU = "SAMPLE"
N_PCS = 10
MIN_MAF = 0.01
MAX_MISSING = 0.02
KING_CUTOFF = 0.0884  # second-degree relatives or closer
PRUNE = ("200", "kb", "0.2")
# Populations sampled by both projects. A SNP whose frequency differs between the two
# versions of a population is a technical artefact, not ancestry.
SAME_POPULATION = [("YRI", "Yoruba"), ("JPT", "Japanese"), ("CHB", "Han")]
MAX_SOURCE_CHI2 = 19.5  # 1 degree of freedom, p = 1e-5

KG_REGION = {
    **dict.fromkeys(["YRI", "ESN", "GWD", "MSL", "LWK"], "Africa"),
    **dict.fromkeys(["CEU", "GBR", "FIN", "IBS", "TSI"], "Europe"),
    **dict.fromkeys(["CHB", "CHS", "CDX", "JPT", "KHV"], "East Asia"),
    **dict.fromkeys(["GIH", "PJL", "BEB", "STU", "ITU"], "Central & South Asia"),
    **dict.fromkeys(["MXL", "PUR", "CLM", "PEL", "ACB", "ASW"], "Admixed Americas"),
}
HGDP_REGION = {
    "AFRICA": "Africa", "EUROPE": "Europe", "EAST_ASIA": "East Asia",
    "CENTRAL_SOUTH_ASIA": "Central & South Asia", "MIDDLE_EAST": "Middle East",
    "AMERICA": "Indigenous Americas", "OCEANIA": "Oceania",
}
# Okabe-Ito colours, each with its own marker so that colour is never the only cue.
STYLE = {
    "Africa": ("#E69F00", "o"), "Middle East": ("#8C6D1F", "D"), "Europe": ("#0072B2", "s"),
    "Central & South Asia": ("#CC79A7", "^"), "East Asia": ("#009E73", "v"),
    "Oceania": ("#56B4E9", "P"), "Indigenous Americas": ("#D55E00", "X"),
    "Admixed Americas": ("#8A8A8A", "."),
}


def read_people(kg_path, hgdp_path):
    """Return {id: (source, population, region)} and the 1000 Genomes children."""
    people, children = {}, set()
    with open(kg_path) as fh:
        for r in csv.DictReader(fh, delimiter=" "):
            people[r["SampleID"]] = ("1000 Genomes", r["Population"], KG_REGION[r["Population"]])
            if r["FatherID"] != "0" or r["MotherID"] != "0":
                children.add(r["SampleID"])
    with open(hgdp_path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            people[r["sample"]] = ("HGDP", r["population"], HGDP_REGION[r["region"]])
    return people, children


def read_table(path):
    with open(path) as fh:
        header = fh.readline().lstrip("#").split()
        return header, [line.split() for line in fh]


class Plink:
    def __init__(self, work, memory, threads):
        self.work = work
        self.base = ["plink2", "--memory", str(memory), "--threads", str(threads)]

    def __call__(self, out, *args):
        cmd = [*self.base, "--out", str(self.work / out), *map(str, args)]
        done = subprocess.run(cmd, capture_output=True, text=True)
        if done.returncode:
            raise SystemExit(f"{' '.join(cmd)}\n{done.stdout[-3000:]}{done.stderr[-3000:]}")

    def ids(self, name, ids):
        path = self.work / name
        path.write_text("".join(f"{i}\n" for i in ids))
        return path


def source_artifacts(plink, people, unrelated):
    """SNPs whose frequency differs between the two projects' samples of one population."""
    bad = set()
    for kg_pop, hgdp_pop in SAME_POPULATION:
        counts = []
        for source, pop in (("1000 Genomes", kg_pop), ("HGDP", hgdp_pop)):
            keep = [i for i in unrelated if people[i][:2] == (source, pop)]
            plink(f"freq_{pop}", "--pfile", plink.work / "all", "--keep",
                  plink.ids(f"{pop}.txt", keep), "--freq", "counts")
            header, rows = read_table(plink.work / f"freq_{pop}.acount")
            ac, an = header.index("ALT_CTS"), header.index("OBS_CT")
            ids = [r[header.index("ID")] for r in rows]
            counts.append(np.array([[float(r[ac]), float(r[an])] for r in rows]))
        (a, m), (b, n) = counts[0].T, counts[1].T
        p = (a + b) / np.maximum(m + n, 1)
        var = p * (1 - p) * (1 / np.maximum(m, 1) + 1 / np.maximum(n, 1))
        chi2 = np.where(var > 0, (a / np.maximum(m, 1) - b / np.maximum(n, 1)) ** 2 /
                        np.where(var > 0, var, 1), 0)
        bad.update(np.array(ids)[chi2 > MAX_SOURCE_CHI2])
    return bad


def draw(ids, xyz, share, people, path):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "xtick.labelsize": 7, "ytick.labelsize": 7})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.9))
    regions = np.array([people[i][2] if i in people else YOU for i in ids])
    for ax, (x, y) in zip(axes, ((0, 1), (2, 3))):
        for region in ["Admixed Americas", *[r for r in STYLE if r != "Admixed Americas"]]:
            colour, marker = STYLE[region]
            k = regions == region
            ax.scatter(xyz[k, x], xyz[k, y], s=9, c=colour, marker=marker, linewidths=0,
                       alpha=0.75, label=region)
        k = regions == YOU
        ax.scatter(xyz[k, x], xyz[k, y], s=170, c="black", marker="*", edgecolors="white",
                   linewidths=0.9, zorder=5, label="You")
        ax.set_xlabel(f"PC{x + 1} ({100 * share[x]:.1f}% of PC1-{N_PCS})")
        ax.set_ylabel(f"PC{y + 1} ({100 * share[y]:.1f}%)")
        ax.margins(0.05)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=8, markerscale=1.3,
               handletextpad=0.3, columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.13, 1, 1))
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "scratch", "kg-people", "hgdp-people", "high-ld"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--memory", type=int, default=1500)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--bcf", nargs="+", required=True)
    a = p.parse_args()

    out, work = Path(a.out), Path(a.scratch) / "pca"
    out.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    plink = Plink(work, a.memory, a.threads)
    counts = []

    # 1. One plink2 file with everyone.
    subprocess.run(["bcftools", "concat", "--naive", "-o", work / "all.bcf", *a.bcf],
                   check=True, stderr=subprocess.DEVNULL)
    plink("all", "--bcf", work / "all.bcf", "--set-all-var-ids", "@:#:$r:$a", "--make-pgen")
    (work / "all.bcf").unlink()
    ids = [r[0] for r in read_table(work / "all.psam")[1]]
    people, children = read_people(a.kg_people, a.hgdp_people)
    unknown = [i for i in ids if i not in people and i != YOU]
    if unknown or YOU not in ids:
        raise SystemExit(f"Unexpected sample names: {unknown[:5]}")
    counts.append(("SNPs shared by 1000 Genomes, HGDP and you",
                   len(read_table(work / "all.pvar")[1])))
    reference = [i for i in ids if i in people and i not in children]

    # 2. SNP filters, using reference people only.
    bad = source_artifacts(plink, people, reference)
    counts.append(("Dropped: frequency differs between the two projects", len(bad)))
    with open(a.high_ld) as fh, open(work / "high_ld.bed", "w") as bed:
        for line in fh:
            chrom, start, end = line.split()[:3]
            bed.write(f"{chrom.removeprefix('chr')}\t{start}\t{end}\n")
    plink("filtered", "--pfile", work / "all", "--keep", plink.ids("reference.txt", reference),
          "--exclude", plink.ids("bad_snps.txt", sorted(bad)), "--maf", MIN_MAF,
          "--geno", MAX_MISSING, "--write-snplist")
    plink("no_ld_regions", "--pfile", work / "all", "--extract", work / "filtered.snplist",
          "--exclude", "bed1", work / "high_ld.bed", "--write-snplist")
    plink("prune", "--pfile", work / "all", "--keep", work / "reference.txt",
          "--extract", work / "no_ld_regions.snplist", "--indep-pairwise", *PRUNE)
    for label, name in (("After frequency (1% or more) and missingness filters", "filtered.snplist"),
                        ("After removing long-range LD regions", "no_ld_regions.snplist"),
                        ("**After LD pruning, used for the PCA**", "prune.prune.in")):
        counts.append((label, sum(1 for _ in open(work / name))))

    # 3. Unrelated people make the axes. One person per population is held out as a control.
    plink("king", "--pfile", work / "all", "--keep", work / "reference.txt",
          "--extract", work / "prune.prune.in", "--king-cutoff", KING_CUTOFF)
    unrelated = [r[0] for r in read_table(work / "king.king.cutoff.in.id")[1]]
    by_pop = defaultdict(list)
    for i in unrelated:
        by_pop[people[i][:2]].append(i)
    rng = random.Random(20261222)
    held_out = {rng.choice(sorted(v)) for v in by_pop.values() if len(v) >= 5}
    axes_people = [i for i in unrelated if i not in held_out]

    # 4. Axes from the unrelated people, then everyone projected the same way.
    plink("pca", "--pfile", work / "all", "--keep", plink.ids("axes.txt", axes_people),
          "--extract", work / "prune.prune.in", "--freq", "counts", "--pca", N_PCS, "allele-wts")
    header, _ = read_table(work / "pca.eigenvec.allele")
    first = header.index("PC1") + 1
    plink("scores", "--pfile", work / "all", "--extract", work / "prune.prune.in",
          "--read-freq", work / "pca.acount", "--score", work / "pca.eigenvec.allele",
          header.index("ID") + 1, header.index("A1") + 1, "header-read", "no-mean-imputation",
          "variance-standardize", "--score-col-nums", f"{first}-{first + N_PCS - 1}")
    header, rows = read_table(work / "scores.sscore")
    cols = [header.index(f"PC{k + 1}_AVG") for k in range(N_PCS)]
    ids = [r[0] for r in rows]
    xyz = np.array([[float(r[c]) for c in cols] for r in rows])
    eigenvalues = np.loadtxt(work / "pca.eigenval")
    index = {i: k for k, i in enumerate(ids)}
    in_axes = [index[i] for i in axes_people]
    # Scale each axis by its eigenvalue, so that distances weigh the axes correctly.
    xyz = (xyz - xyz[in_axes].mean(0)) / xyz[in_axes].std(0) * np.sqrt(eigenvalues)

    # 5. Controls and nearest populations.
    centres = {pop: xyz[[index[i] for i in v if i not in held_out]].mean(0)
               for pop, v in by_pop.items() if len(v) >= 5}
    pops = list(centres)
    matrix = np.array([centres[k] for k in pops])
    region_of = {people[i][:2]: people[i][2] for i in unrelated}

    def nearest(row, exclude_source=None):
        d = np.linalg.norm(matrix - row, axis=1)
        order = [k for k in np.argsort(d) if pops[k][0] != exclude_source]
        return [(pops[k], d[k]) for k in order]

    held = sorted(held_out)
    right = sum(region_of[nearest(xyz[index[i]])[0][0]] == people[i][2] for i in held)
    truth = np.array([centres[people[i][:2]] for i in held])
    seen = np.array([xyz[index[i]] for i in held])
    slopes = [(seen[:, k] @ truth[:, k]) / (truth[:, k] @ truth[:, k]) for k in range(N_PCS)]
    pairs = [(kg, hg, nearest(centres["HGDP", hg], exclude_source="HGDP")[0][0][1])
             for kg, hg in SAME_POPULATION if ("HGDP", hg) in centres]
    # ESN and CHS are neighbouring samples that a PCA can barely tell from YRI and CHB.
    accepted = {"YRI": {"YRI", "ESN"}, "JPT": {"JPT"}, "CHB": {"CHB", "CHS"}}
    same = sum(near in accepted[kg] for kg, _, near in pairs)
    missing = 1 - float(rows[index[YOU]][header.index("ALLELE_CT")]) / (2 * counts[-1][1])

    share = eigenvalues / eigenvalues.sum()
    with open(out / "pca_scores.tsv", "w") as fh:
        fh.write("\t".join(["id", "source", "population", "region", "role",
                            *[f"PC{k + 1}" for k in range(N_PCS)]]) + "\n")
        axes_set = set(axes_people)
        for i, row in zip(ids, xyz):
            role = "axes" if i in axes_set else "held_out" if i in held_out else "projected"
            fh.write("\t".join([i, *people.get(i, ("you", "you", "you")), role,
                                *[f"{v:.5f}" for v in row]]) + "\n")
    np.savetxt(out / "eigenvalues.txt", eigenvalues, fmt="%.4f")
    shutil.copy(work / "prune.prune.in", out / "pca_snps.txt")
    draw(ids, xyz, share, people, out / "pca.png")

    gates = [
        ("SNPs used", f"{counts[-1][1]:,}", "50,000 or more", counts[-1][1] >= 50000),
        ("Your genotypes missing at those SNPs", f"{100 * missing:.2f}%", "below 2%", missing < 0.02),
        ("Held-out people whose nearest population is in their own region",
         f"{right} of {len(held)}", "at least 95%", right >= 0.95 * len(held)),
        ("Projection shrinkage, PC1-4 (1 means none)",
         ", ".join(f"{s:.2f}" for s in slopes[:4]), "0.95 to 1.05",
         all(0.95 <= s <= 1.05 for s in slopes[:4])),
        ("Same population in both projects lands together",
         "; ".join(f"{hg}: {near}" for _, hg, near in pairs), "YRI or ESN; JPT; CHB or CHS",
         same == len(pairs)),
    ]
    with open(out / "pca_report.md", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# PCA report\n\n![PCA](pca.png)\n")
        w("| Check | Value | Wanted | Result |\n| --- | --- | --- | --- |")
        for name, value, wanted, ok in gates:
            w(f"| {name} | {value} | {wanted} | {'PASS' if ok else 'CHECK'} |")
        w("\n## Populations closest to you\n")
        w(f"Distance over PC1-{N_PCS}. For an admixed person this shows which populations have a "
          "similar mixture. It does not give ancestry shares, and an admixed person can land next to "
          "a population they have no recent link to.\n")
        w("| Population | Project | Region | Distance |\n| --- | --- | --- | --- |")
        for (source, pop), d in nearest(xyz[index[YOU]])[:10]:
            w(f"| {pop} | {source} | {region_of[source, pop]} | {d:.3f} |")
        w("\n## Counts\n\n| Item | Count |\n| --- | --- |")
        for name, n in counts:
            w(f"| {name} | {n:,} |")
        w(f"| Unrelated people who define the axes | {len(axes_people):,} |")
        w(f"| Relatives, projected only | {len(people.keys() & set(ids)) - len(unrelated):,} |")
        w("\n## People who define the axes, by region\n\n| Region | People |\n| --- | --- |")
        for region in STYLE:
            w(f"| {region} | {sum(people[i][2] == region for i in axes_people):,} |")
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
