#!/usr/bin/env python3
"""Find runs of homozygosity (ROH) in you and in the reference people, the same way."""
import argparse
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pca import STYLE, YOU, read_people

CLASSES = [(1.5, 4), (4, 8), (8, float("inf"))]  # Mb
MIN_MAF = 0.01
MAX_MISSING = 0.02
MAX_GAP_MB = 1
# At least 50 SNPs and 1.5 Mb, with one heterozygous call allowed per 50-SNP window.
SETTINGS = ["--homozyg", "--homozyg-snp", "50", "--homozyg-kb", "1500", "--homozyg-density", "50",
            "--homozyg-gap", str(1000 * MAX_GAP_MB), "--homozyg-window-snp", "50",
            "--homozyg-window-het", "1", "--homozyg-window-missing", "5",
            "--homozyg-window-threshold", "0.05"]


def class_of(mb):
    return next(k for k, (low, high) in enumerate(CLASSES) if low <= mb < high)


def class_name(k):
    low, high = CLASSES[k]
    return f"{low:g} Mb or more" if high == float("inf") else f"{low:g} to {high:g} Mb"


def covered_mb(bim):
    """Length of the genome where a run could be seen: SNP to SNP, without the gaps."""
    total, last = 0, (None, 0)
    with open(bim) as fh:
        for line in fh:
            chrom, _, _, pos = line.split()[:4]
            pos = int(pos)
            if chrom == last[0] and pos - last[1] <= MAX_GAP_MB * 1e6:
                total += pos - last[1]
            last = chrom, pos
    return total / 1e6


def draw(points, you, path):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False})
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for region, (colour, marker) in STYLE.items():
        xy = np.array(points[region]) if points[region] else np.empty((0, 2))
        ax.scatter(xy[:, 0], xy[:, 1], s=12, c=colour, marker=marker, linewidths=0, alpha=0.6,
                   label=region)
    ax.scatter(*you, s=190, c="black", marker="*", edgecolors="white", linewidths=0.9, zorder=5,
               label="You")
    ax.yaxis.get_major_locator().set_params(integer=True)
    ax.set_xlabel("Total length of runs (Mb)")
    ax.set_ylabel("Number of runs")
    ax.set_xlim(left=-0.02 * ax.get_xlim()[1])
    ax.set_ylim(bottom=-0.02 * ax.get_ylim()[1])
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), fontsize=8, markerscale=1.3)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "scratch", "kg-people", "hgdp-people"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--memory", type=int, default=1500)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--bcf", nargs="+", required=True)
    a = p.parse_args()

    out, work = Path(a.out), Path(a.scratch) / "roh"
    out.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    def run(tool, name, *args):
        cmd = [tool, "--memory", str(a.memory), "--threads", str(a.threads),
               "--out", str(work / name), *map(str, args)]
        done = subprocess.run(cmd, capture_output=True, text=True)
        if done.returncode:
            raise SystemExit(f"{' '.join(cmd)}\n{(done.stdout + done.stderr)[-3000:]}")

    subprocess.run(["bcftools", "concat", "--naive", "-o", work / "all.bcf", *a.bcf],
                   check=True, stderr=subprocess.DEVNULL)
    run("plink2", "all", "--bcf", work / "all.bcf", "--double-id", "--set-all-var-ids",
        "@:#:$r:$a", "--maf", MIN_MAF, "--geno", MAX_MISSING, "--make-bed")
    (work / "all.bcf").unlink()
    run("plink", "roh", "--bfile", work / "all", *SETTINGS)

    runs = defaultdict(list)
    with open(work / "roh.hom") as fh:
        header = fh.readline().split()
        col = {k: header.index(k) for k in ("IID", "CHR", "POS1", "POS2", "KB", "NSNP")}
        for line in fh:
            f = line.split()
            runs[f[col["IID"]]].append((int(f[col["CHR"]]), int(f[col["POS1"]]),
                                        int(f[col["POS2"]]), float(f[col["KB"]]) / 1000,
                                        int(f[col["NSNP"]])))
    people, children = read_people(a.kg_people, a.hgdp_people)
    with open(work / "all.fam") as fh:
        ids = [line.split()[1] for line in fh]
    genome = covered_mb(work / "all.bim")
    n_snps = sum(1 for _ in open(work / "all.bim"))

    def summary(person):
        lengths = [0.0] * len(CLASSES)
        for r in runs[person]:
            lengths[class_of(r[3])] += r[3]
        return [sum(lengths), len(runs[person]), *lengths]

    points, by_population = defaultdict(list), defaultdict(list)
    for i in ids:
        if i in people and i not in children:
            s = summary(i)
            points[people[i][2]].append(s[:2])
            by_population[people[i][2], people[i][1]].append(s)
    you = summary(YOU)
    draw(points, you[:2], out / "roh.png")

    with open(out / "roh.tsv", "w") as fh:
        fh.write("chrom\tstart_b38\tend_b38\tlength_mb\tsnps\n")
        for chrom, start, end, mb, n in sorted(runs[YOU]):
            fh.write(f"chr{chrom}\t{start}\t{end}\t{mb:.3f}\t{n}\n")

    everyone = np.array([s[0] for v in by_population.values() for s in v])
    with open(out / "roh_report.md", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# Runs of homozygosity (ROH) report\n\n![ROH](roh.png)\n")
        w("A run is a long stretch where your two copies are the same, because both came from one "
          "ancestor. Reference people were analysed in the same way at the same SNPs.\n")
        w("## Your runs\n\n| Length of run | Runs | Total |\n| --- | --- | --- |")
        for k in range(len(CLASSES)):
            n = sum(class_of(r[3]) == k for r in runs[YOU])
            w(f"| {class_name(k)} | {n} | {you[2 + k]:.1f} Mb |")
        w(f"| **All** | **{you[1]}** | **{you[0]:.1f} Mb** |")
        w(f"\nRuns cover {100 * you[0] / genome:.1f}% of the {genome:,.0f} Mb that could be checked. "
          f"{100 * (everyone < you[0]).mean():.0f}% of the reference people have less than you.\n")
        w("## How to read this\n")
        w("- Long runs (8 Mb or more) usually mean that the parents share a recent ancestor.")
        w("- Many short runs point to a small ancestral population many generations ago.")
        w("- One or two runs are common in everyone. A lack of long runs does not prove that the "
          "parents are unrelated.")
        w("- Runs can say something about your parents. Think of them before sharing this.\n")
        w("## Reference populations, median per person\n")
        w("| Region | Population | People | Runs | Total | 8 Mb or more |\n"
          "| --- | --- | --- | --- | --- | --- |")
        for region in STYLE:
            rows = sorted((np.median([s[0] for s in v]), pop, v)
                          for (r, pop), v in by_population.items() if r == region)
            for total, pop, v in rows:
                w(f"| {region} | {pop} | {len(v)} | {np.median([s[1] for s in v]):.0f} | "
                  f"{total:.1f} Mb | {np.median([s[-1] for s in v]):.1f} Mb |")
        w(f"\nSNPs used: {n_snps:,}.")
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
