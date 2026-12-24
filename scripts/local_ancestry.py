#!/usr/bin/env python3
"""Paint your chromosomes with FLARE, using groups of reference people."""
import argparse
import gzip
import json
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from match_typed import CHROM_LENGTHS
from pca import STYLE, read_people

UNCERTAIN = "Uncertain"
SPARE_COLOURS = ["#332288", "#117733", "#882255", "#999933"]
# A gap between SNPs longer than this, such as a centromere, is left blank.
MAX_GAP = 1_000_000
MIN_GROUP = 20
# Two changes of group this close together (in base pairs) are treated as one place.
SHORT_PIECE = 500_000


def choose_references(groups, exclude, people, children, available):
    """Return {person: group}. Children are left out, because their parents are there."""
    known = {population for _, population, _ in people.values()}
    chosen = {}
    for group, populations in groups.items():
        unknown = set(populations) - known
        if unknown:
            raise SystemExit(f"Unknown populations in ancestry_groups: {', '.join(sorted(unknown))}")
        for person in available:
            if (person in people and people[person][1] in populations
                    and person not in children and person not in exclude):
                if person in chosen:
                    raise SystemExit(f"{people[person][1]} is in two ancestry groups.")
                chosen[person] = group
    return chosen


def intervals(positions):
    """The stretch each SNP stands for: halfway to its neighbours, but not across a gap."""
    pos = np.asarray(positions, dtype=float)
    middle = (pos[1:] + pos[:-1]) / 2
    wide = np.diff(pos) > MAX_GAP
    start = np.concatenate([[pos[0]], np.where(wide, pos[1:], middle)])
    end = np.concatenate([np.where(wide, pos[:-1], middle), [pos[-1]]])
    return start, end


def segments(start, end, labels):
    """Join neighbouring SNPs with the same label into (start, end, label, SNPs)."""
    out = []
    for s, e, label in zip(start, end, labels):
        if out and out[-1][2] == label and out[-1][1] == s:
            out[-1][1] = e
            out[-1][3] += 1
        else:
            out.append([s, e, label, 1])
    return out


def read_flare(path, n_groups):
    """Return {chrom: (positions, probabilities[SNP, copy, group])}."""
    data = defaultdict(lambda: ([], []))
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            values = dict(zip(f[8].split(":"), f[9].split(":")))
            pos, probs = data[f[0]]
            pos.append(int(f[1]))
            probs.append([[float(x) for x in values[k].split(",")] for k in ("ANP1", "ANP2")])
    out = {}
    for chrom, (pos, probs) in data.items():
        p = np.array(probs)
        assert p.shape[1:] == (2, n_groups)
        out[chrom] = np.array(pos), p / p.sum(2, keepdims=True)  # FLARE rounds to two decimals
    return out


def trade_places(pos, probs, cutoff, shortest=0):
    """Find where the two copies were mixed up, from their ancestry.

    Phasing sometimes joins the start of one copy to the rest of the other. Where they differ in
    ancestry, both then change group at the same place and trade groups, which real inheritance
    hardly ever does. Returns, for each SNP, whether to exchange the copies so that they change
    group as few times as possible. An exchange must save at least one change. Pieces shorter than
    `shortest` base pairs do not count, which finds trades whose two changes are a little apart.
    """
    best = probs.argmax(2)
    sure = np.flatnonzero((probs.max(2) >= cutoff).all(1))
    swap = np.zeros(len(probs), dtype=bool)
    if not len(sure):
        return swap
    pairs = best[sure]
    def new_pairs():
        return np.concatenate([[0], np.flatnonzero((pairs[1:] != pairs[:-1]).any(1)) + 1])

    starts = new_pairs()
    ends = np.append(starts[1:], len(sure))
    long = pos[sure[ends - 1]] - pos[sure[starts]] >= shortest
    if not long.any():
        return swap
    kept = np.repeat(long, ends - starts)
    sure, pairs = sure[kept], pairs[kept]
    starts = new_pairs()
    cost, back = np.array([0.0, 0.5]), []
    for before, now in zip(pairs[starts[:-1]], pairs[starts[1:]]):
        keep, cross = (before != now).sum(), (before != now[::-1]).sum()
        step = np.array([[keep, cross + 0.5], [cross + 0.5, keep]])
        total = cost[:, None] + step
        back.append(total.argmin(0))
        cost = total.min(0)
    state = [int(cost.argmin())]
    for came_from in reversed(back):
        state.append(int(came_from[state[-1]]))
    state.reverse()
    # Between two sure SNPs, the change is put where the probabilities fit both sides best.
    edges = [0]
    for k in starts[1:]:
        low, high = sure[k - 1] + 1, sure[k]
        gap = probs[low:high]
        left, right = (gap[:, 0, p[0]] + gap[:, 1, p[1]] for p in (pairs[k - 1], pairs[k]))
        fit = np.concatenate([[0], np.cumsum(left)]) + right.sum() - np.concatenate([[0], np.cumsum(right)])
        edges.append(low + int(fit.argmax()))
    edges.append(len(probs))
    for flipped, low, high in zip(state, edges, edges[1:]):
        swap[low:high] = flipped
    return swap


def draw(painted, chroms, colours, path):
    plt.rcParams.update({"font.size": 9, "legend.frameon": False})
    fig, ax = plt.subplots(figsize=(7.2, 1.3 + 0.27 * len(chroms)))
    for y, chrom in enumerate(chroms):
        for copy in (0, 1):
            low = y - 0.36 + 0.37 * copy
            ax.broken_barh([(0, CHROM_LENGTHS[chrom] / 1e6)], (low, 0.33), facecolor="#F2F2F2")
            for start, end, label, _ in painted[chrom, copy]:
                ax.broken_barh([(start / 1e6, (end - start) / 1e6)], (low, 0.33),
                               facecolor=colours[label], linewidth=0)
    ax.set_yticks(range(len(chroms)), [c.removeprefix("chr") for c in chroms])
    ax.set_ylim(len(chroms) - 0.4, -0.6)
    ax.set_xlim(0, max(CHROM_LENGTHS[c] for c in chroms) / 1e6)
    ax.set_xlabel("Position (Mb)")
    ax.set_ylabel("Chromosome" if len(chroms) > 3 else "Chr.")
    ax.tick_params(axis="y", length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, label=n) for n, c in colours.items()]
    handles.append(plt.Rectangle((0, 0), 1, 1, facecolor="#F2F2F2", label="No data"))
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / fig.get_figheight()))
    fig.legend(handles=handles, loc="upper center", ncol=min(6, len(handles)), fontsize=8)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def draw_shares(shares, names, colours, path):
    """One bar for the whole genome, then one per chromosome. shares: [(label, percentages)]."""
    plt.rcParams.update({"font.size": 9, "legend.frameon": False})
    fig, ax = plt.subplots(figsize=(7.2, 1.5 + 0.2 * len(shares)))
    y = [0] + [k + 0.6 for k in range(1, len(shares))]
    left = np.zeros(len(shares))
    for k in np.argsort(-shares[0][1]):
        width = np.array([v[k] for _, v in shares])
        ax.barh(y, width, left=left, height=0.8, color=colours[names[k]], edgecolor="white",
                linewidth=0.5, label=names[k])
        left += width
    ax.set_yticks(y, [label for label, _ in shares])
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of your two copies (%)")
    ax.tick_params(axis="y", length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / fig.get_figheight()))
    fig.legend(loc="upper center", ncol=min(6, len(names)), fontsize=8)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "scratch", "jar", "memory", "groups", "kg-people", "hgdp-people"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--cutoff", type=float, default=0.9)
    p.add_argument("--exclude", nargs="*", default=[])
    for name in ("merged", "imputed", "maps"):
        p.add_argument(f"--{name}", nargs="+", required=True)
    a = p.parse_args()

    out, work = Path(a.out), Path(a.scratch) / "local_ancestry"
    out.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    # 1. Reference people. FLARE wants names without spaces.
    groups = json.loads(a.groups)
    if len(groups) < 2:
        raise SystemExit("ancestry_groups needs at least two groups.")
    people, children = read_people(a.kg_people, a.hgdp_people)
    available = subprocess.run(["bcftools", "query", "-l", a.merged[0]], check=True,
                               capture_output=True, text=True).stdout.split()
    chosen = choose_references(groups, set(a.exclude), people, children, available)
    sizes = Counter(chosen.values())
    for group in groups:
        if sizes[group] < MIN_GROUP:
            raise SystemExit(f"Only {sizes[group]} reference people for {group}. "
                             f"Use at least {MIN_GROUP}.")
    names = list(groups)
    order = sorted(chosen, key=lambda i: names.index(chosen[i]))
    (work / "panel.txt").write_text(
        "".join(f"{i}\tgroup{names.index(chosen[i])}\n" for i in order))
    (work / "people.txt").write_text("".join(f"{i}\n" for i in order))

    # 2. FLARE needs complete, phased genotypes. Your phase comes from Beagle. You are renamed,
    #    because FLARE 0.6.1 fails on a person called SAMPLE, the first word of its own header.
    (work / "name.txt").write_text("YOU\n")
    def concat(paths, name, view):
        parts = []
        for k, path in enumerate(paths):
            parts.append(work / f"{name}{k}.bcf")
            subprocess.run(f"{view.format(path=path)} -Ob -o {parts[-1]}", shell=True, check=True)
        subprocess.run(["bcftools", "concat", "-Oz", "-o", work / f"{name}.vcf.gz", *parts],
                       check=True, stderr=subprocess.DEVNULL)
        for part in parts:
            part.unlink()

    concat(a.merged, "ref", f"bcftools view -S '{work}/people.txt' -Ou '{{path}}' | "
                            "bcftools view -e 'GT=\"mis\"'")
    concat(a.imputed, "you", "bcftools view -e 'IMP=1' -Ou '{path}' | "
                               f"bcftools reheader -s '{work}/name.txt' | bcftools view")
    with open(work / "map", "w") as fh:
        for path in a.maps:
            with gzip.open(path, "rt") as gmap:
                next(gmap)
                for line in gmap:
                    pos, chrom, cm = line.split()
                    fh.write(f"chr{chrom.removeprefix('chr')} . {cm} {pos}\n")

    # 3. The first run learns the model. The second uses your genome-wide shares as its
    #    starting point, instead of those from the first chromosome alone.
    def flare(name, *extra):
        cmd = ["java", f"-Xmx{a.memory}", "-jar", a.jar, f"ref={work}/ref.vcf.gz",
               f"ref-panel={work}/panel.txt", f"gt={work}/you.vcf.gz", f"map={work}/map",
               f"out={work}/{name}", "array=true", "probs=true", f"nthreads={a.threads}",
               "seed=1", *extra]
        done = subprocess.run(cmd, capture_output=True, text=True)
        if done.returncode or not (work / f"{name}.anc.vcf.gz").exists():
            raise SystemExit(f"FLARE failed.\n{(done.stdout + done.stderr)[-3000:]}")

    def repair(probs):
        """Exchange the copies where they were mixed up. Returns the number of places."""
        places = 0
        for chrom, (pos, q) in probs.items():
            swap = np.zeros(len(pos), dtype=bool)
            for shortest in (0, SHORT_PIECE, 0):
                again = trade_places(pos, q, a.cutoff, shortest)
                q[again] = q[again][:, ::-1]
                swap ^= again
            places += int((swap[1:] != swap[:-1]).sum())
            swapped.update((chrom, x) for x, s in zip(pos, swap) if s)
        return places

    flare("first")
    # The copies are repaired before the second run, which then has cleaner copies to read.
    swapped = set()
    repairs = repair(read_flare(work / "first.anc.vcf.gz", len(groups)))
    (work / "you.vcf.gz").rename(work / "mixed.vcf.gz")
    with gzip.open(work / "mixed.vcf.gz", "rt") as old, gzip.open(work / "you.vcf.gz", "wt", 1) as new:
        for line in old:
            if not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                if (f[0], int(f[1])) in swapped:
                    gt, *rest = f[9].split(":")
                    f[9] = ":".join(["|".join(gt.split("|")[::-1]), *rest])
                    line = "\t".join(f) + "\n"
            new.write(line)
    flare("final", "em=false", f"model={work}/first.model",
          f"gt-ancestries={work}/first.global.anc.gz")
    model = [x.split() for x in (work / "final.model").read_text().splitlines()
             if x.strip() and not x.startswith("#")]
    # FLARE lists the groups in its own order.
    names = [names[int(g.removeprefix("group"))] for g in model[0]]
    data = read_flare(work / "final.anc.vcf.gz", len(names))
    repairs += repair(data)
    print(f"Places where the two copies were exchanged: {repairs}")
    shutil.copy(work / "final.model", out / "flare.model")

    # 4. Label each stretch, and add up lengths.
    chroms = sorted(data, key=lambda c: int(c.removeprefix("chr")))
    painted, total, n_snps = {}, 0.0, 0
    share, sure, possible = (np.zeros(len(names)) for _ in range(3))
    by_chrom = []
    for chrom in chroms:
        before = share.copy()
        pos, probs = data[chrom]
        n_snps += len(pos)
        start, end = intervals(pos)
        length = end - start
        for copy in (0, 1):
            q = probs[:, copy]
            best, top = q.argmax(1), q.max(1)
            labels = [names[b] if t >= a.cutoff else UNCERTAIN for b, t in zip(best, top)]
            painted[chrom, copy] = segments(start, end, labels)
            total += length.sum()
            share += length @ q
            sure += [length[(best == k) & (top >= a.cutoff)].sum() for k in range(len(names))]
            possible += [length[q[:, k] > 1 - a.cutoff].sum() for k in range(len(names))]
        covered = 2 * length.sum()
        by_chrom.append((chrom.removeprefix("chr"), covered, 100 * (share - before) / covered))
    share, sure, possible = 100 * share / total, 100 * sure / total, 100 * possible / total
    # Where every group is doubtful, "possible" can miss a little of the average.
    possible = np.maximum(possible, share)
    sure = np.minimum(sure, share)

    with open(out / "segments.tsv", "w") as fh:
        fh.write("chrom\tstart_b38\tend_b38\tcopy\tgroup\tsnps\n")
        for (chrom, copy), rows in painted.items():
            for start, end, label, n in rows:
                fh.write(f"{chrom}\t{start:.0f}\t{end:.0f}\t{copy + 1}\t{label}\t{n}\n")
    with open(out / "global_ancestry.tsv", "w") as fh:
        fh.write("scope\tgroup\tshare_percent\tlow_percent\thigh_percent\tcovered_mb\n")
        for k in np.argsort(-share):
            fh.write(f"genome\t{names[k]}\t{share[k]:.2f}\t{sure[k]:.2f}\t{possible[k]:.2f}\t"
                     f"{total / 1e6:.1f}\n")
        for chrom, covered, values in by_chrom:
            for k in np.argsort(-share):
                fh.write(f"chr{chrom}\t{names[k]}\t{values[k]:.2f}\t\t\t{covered / 1e6:.1f}\n")
    spare = iter(SPARE_COLOURS)
    colours = {n: STYLE[n][0] if n in STYLE else next(spare, "#000000") for n in names}
    colours[UNCERTAIN] = "#9A9A9A"
    draw(painted, chroms, colours, out / "painting.png")
    draw_shares([("All", share)] + [(c, v) for c, _, v in by_chrom], names, colours,
                out / "global_ancestry.png")

    whole = lambda x: "below 1%" if 0 < x < 1 else f"{x:.0f}%"
    with open(out / "local_ancestry_report.md", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# Local and global ancestry report\n")
        w("## Painting\n")
        w("![Chromosome painting](painting.png)\n")
        w("Each chromosome has two rows, one per copy. The rows are not \"mother\" and \"father\": the two "
          "copies are told apart statistically, and are sometimes mixed up. Where they traded groups at "
          f"almost the same place, they were exchanged back (places found: {repairs}). Mix-ups inside stretches where both copies "
          "have the same group cannot be seen, so the rows can still swap places there. This hardly "
          "changes the genome-wide shares below, which add up both copies.\n")
        w("## Global ancestry: your genome-wide proportions\n")
        w("These add up the painting: every stretch counts by its length and by the probability of "
          "each group, over both copies.\n")
        w("![Shares over the genome and per chromosome](global_ancestry.png)\n")
        w("| Most similar to | Best estimate | Range |\n| --- | --- | --- |")
        for k in np.argsort(-share):
            w(f"| {names[k]} | {whole(share[k])} | {whole(sure[k])} to {whole(possible[k])} |")
        w(f"\nThe low end counts only stretches assigned with a probability of {a.cutoff:g} or more. "
          "The high end counts every stretch where the group cannot be ruled out. "
          f"Uncertain stretches make up {whole(100 - sure.sum())} of the painting. "
          "The range covers doubt within this set of reference people, not a poor choice of them.\n")
        w("Chromosomes differ a lot, because you inherited them in long pieces. The bar for all of "
          "them together is the one to quote. The numbers are in `global_ancestry.tsv`.\n")
        w("## Read this before quoting a number\n")
        w("- The groups are sets of people who were sampled, not your ancestors.")
        w("- Ancestry from outside these groups is still painted as one of them. Change "
          "`ancestry_groups` in `config.yaml` to test other sets.")
        w("- A group with a small share can be mostly noise. Short, isolated stretches are the "
          "least reliable.")
        w("- Indigenous American stretches are the hardest to call, because few Indigenous "
          "people are in the public data.\n")
        w("## Counts\n\n| Item | Count |\n| --- | --- |")
        for name in groups:
            w(f"| Reference people: {name} ({', '.join(groups[name])}) | {sizes[name]:,} |")
        w(f"| SNPs used | {n_snps:,} |")
        w(f"| Chromosomes | {len(chroms)} |")
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
