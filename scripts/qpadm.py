#!/usr/bin/env python3
"""Find the simplest mixture of reference populations that explains your genome, with qpAdm."""
import argparse
import csv
import json
import re
import shutil
import subprocess
from collections import Counter
from itertools import product
from pathlib import Path

from f4fit import F4
from pca import YOU, read_people

# More people than this per population cost time and add almost no precision.
MAX_PEOPLE = 30
MIN_PEOPLE = 5
# Below this, most wrong models cannot be rejected.
WANTED_SNPS = 100_000
# Chi-square with 1 degree of freedom, p = 0.05.
CHARGE = 3.84
# The jackknife needs many blocks of 5 Mb. The whole genome has about 560.
MIN_BLOCKS = 100
MAX_ROWS = 10
# ADMIXTOOLS adds diagplus times the trace to the diagonal of its covariance matrix. Its default,
# 0.0001, is large enough to move the fit when there are several sources.
SMALL_DIAGPLUS = "1.0e-8"
TARGET = "YOU"
NORTH_AFRICA = "Mozabite"  # the only North African population in 1000 Genomes and HGDP


def check_populations(sources, right, known):
    names = [p for group in sources.values() for p in group] + list(right)
    unknown = sorted(set(names) - known)
    if unknown:
        raise SystemExit(f"Unknown populations in the qpadm settings: {', '.join(unknown)}")
    twice = sorted(p for p, n in Counter(names).items() if n > 1)
    if twice:
        raise SystemExit(f"Used twice in the qpadm settings: {', '.join(twice)}")
    if len(right) <= len(sources):
        raise SystemExit("qpadm_right needs more populations than qpadm_sources has groups.")


def choose_people(wanted, exclude, people, children, available):
    """Return {person: population}, with at most MAX_PEOPLE for each population."""
    chosen, count = {}, Counter()
    for person in available:
        if person not in people or person in children or person in exclude:
            continue
        population = people[person][1]
        if population in wanted and count[population] < MAX_PEOPLE:
            chosen[person] = population
            count[population] += 1
    small = [f"{p} ({count[p]})" for p in wanted if count[p] < MIN_PEOPLE]
    if small:
        raise SystemExit(f"Fewer than {MIN_PEOPLE} people for: {', '.join(small)}")
    return chosen


def north_africa_note(sources):
    """A caveat for the report, or None if a North African population is one of the sources."""
    populations = {p for group in sources.values() for p in group}
    if NORTH_AFRICA in populations:
        return None
    hidden = " Part of it can be hidden in the share of IBS, because many people in Spain and Portugal have " \
             "some North African ancestry themselves." if "IBS" in populations else ""
    return ("North Africa (the Maghreb) is not among the sources, so this report cannot show it." + hidden +
            f" {NORTH_AFRICA} is the only North African population in the reference data. It is a mixture "
            "itself, so adding it as a source can give a share too uncertain to settle a few percent.")


def candidates(sources):
    """Every model with at most one population from each group."""
    for picks in product(*([None, *populations] for populations in sources.values())):
        if any(picks):
            yield [p for p in picks if p]


def possible(model):
    return all(0 <= w <= 1 for w in model["weights"])


def score(model):
    """Misfit plus a charge for each source, so that a source is kept only if it earns its place."""
    return model["chisq"] + CHARGE * len(model["sources"])


def choose(models, min_p):
    """Return (models that fit, best first; those too close to the best one to tell apart)."""
    good = sorted((m for m in models if possible(m) and m["p"] >= min_p), key=score)
    return good, [m for m in good if score(m) < score(good[0]) + CHARGE]


def group_ranges(models, group_of):
    """Lowest and highest share of each group over several models."""
    shares = [{group_of[s]: w for s, w in zip(m["sources"], m["weights"])} for m in models]
    return {g: (min(s.get(g, 0) for s in shares), max(s.get(g, 0) for s in shares))
            for g in {g for s in shares for g in s}}


def admixtools(work, sources, right, extra=""):
    """Fit one model with the original program. Return (p-value, weights, standard errors)."""
    (work / "left").write_text("\n".join([TARGET, *sources]) + "\n")
    (work / "right").write_text("\n".join(right) + "\n")
    (work / "par").write_text(
        f"genotypename: {work}/data.bed\nsnpname: {work}/data.bim\nindivname: {work}/data.pedind\n"
        f"popleft: {work}/left\npopright: {work}/right\n"
        # The person analysed is alone in their population, so "inbreed" has to be off.
        "allsnps: NO\ninbreed: NO\ndetails: YES\n" + extra)
    done = subprocess.run(["qpAdm", "-p", work / "par"], capture_output=True, text=True)
    if done.returncode or "end of qpAdm" not in done.stdout:
        return None
    return parse(done.stdout, len(sources))


def parse(text, n):
    number = r"((?:\s+-?(?:[\d.]+(?:e-?\d+)?|nan)){%d})" % n
    p = re.search(r"f4rank: %d .*? tail:\s+(\S+)" % (n - 1), text)
    weights = re.search(r"best coefficients:" + number, text)
    errors = re.search(r"std\. errors:" + number, text)
    return (float(p[1]), [float(x) for x in weights[1].split()],
            [float(x) for x in errors[1].split()])


def p_text(p):
    return f"{p:.1e}" if p < 0.001 else f"{p:.3f}"


def share_text(weight, se):
    return f"{100 * weight:.1f}% ± {100 * se:.1f}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "scratch", "sources", "kg-people", "hgdp-people", "global-ancestry"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--right", nargs="+", required=True)
    p.add_argument("--exclude", nargs="*", default=[])
    p.add_argument("--min-p", type=float, default=0.05)
    p.add_argument("--memory", type=int, default=1500)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--bcf", nargs="+", required=True)
    a = p.parse_args()

    out, work = Path(a.out), Path(a.scratch) / "qpadm"
    out.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    # 1. Keep the people needed, as PLINK files that qpAdm can read.
    sources = json.loads(a.sources)
    people, children = read_people(a.kg_people, a.hgdp_people)
    check_populations(sources, a.right, {population for _, population, _ in people.values()})
    group_of = {population: g for g, populations in sources.items() for population in populations}
    available = subprocess.run(["bcftools", "query", "-l", a.bcf[0]], check=True,
                               capture_output=True, text=True).stdout.split()
    chosen = choose_people([*group_of, *a.right], set(a.exclude), people, children, available)
    (work / "keep").write_text("".join(f"{i} {i}\n" for i in [*chosen, YOU]))
    subprocess.run(["bcftools", "concat", "--naive", "-o", work / "all.bcf", *a.bcf],
                   check=True, stderr=subprocess.DEVNULL)
    subprocess.run(["plink2", "--bcf", work / "all.bcf", "--double-id", "--allow-extra-chr",
                    "--keep", work / "keep", "--autosome", "--snps-only", "--geno", "0.05",
                    "--set-all-var-ids", "@:#", "--make-bed", "--out", work / "data",
                    "--memory", str(a.memory), "--threads", str(a.threads)],
                   check=True, stdout=subprocess.DEVNULL)
    (work / "all.bcf").unlink()
    with open(work / "data.fam") as fam, open(work / "data.pedind", "w") as fh:
        for line in fam:
            person = line.split()[1]
            fh.write(f"{person} {person} 0 0 0 {TARGET if person == YOU else chosen[person]}\n")

    # 2. Fit every model. A SNP is used only if every population has data for it.
    with open(work / "data.fam") as fh:
        order = [line.split()[1] for line in fh]
    f4 = F4(work / "data", [TARGET if i == YOU else chosen[i] for i in order])
    n_snps, n_blocks = f4.n_snps, f4.n_blocks
    if n_blocks < MIN_BLOCKS:
        (out / "qpadm_report.md").write_text(
            "# qpAdm report\n\n**Not run.** qpAdm needs data from most of the genome: at least "
            f"{MIN_BLOCKS} blocks of 5 Mb, and there are only {n_blocks} here. This is expected "
            "with `--example`, which uses a single chromosome.\n")
        shutil.rmtree(work)
        return
    models = [f4.fit(TARGET, m, a.right) for m in candidates(sources)]
    good, close = choose(models, a.min_p)
    best = good[0] if good else min(filter(possible, models), key=score)
    checks = [("This report", (best["p"], best["weights"], best["se"])),
              (f"ADMIXTOOLS, `diagplus` {SMALL_DIAGPLUS}",
               admixtools(work, best["sources"], a.right, f"diagplus: {SMALL_DIAGPLUS}\n")),
              ("ADMIXTOOLS, default settings", admixtools(work, best["sources"], a.right))]

    with open(out / "models.tsv", "w") as fh:
        fh.write("sources\tp_value\tchisq\tdof\tscore\tfits\tshares_percent\tse_percent\n")
        for m in sorted(models, key=score):
            join = lambda values: "+".join(f"{100 * v:.1f}" for v in values)
            fh.write(f"{'+'.join(m['sources'])}\t{m['p']:.3g}\t{m['chisq']:.2f}\t{m['dof']}\t"
                     f"{score(m):.2f}\t{'yes' if m in good else 'no'}\t{join(m['weights'])}\t"
                     f"{join(m['se'])}\n")

    # 3. Write the report, next to the shares from local ancestry.
    flare = {}
    with open(a.global_ancestry) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["scope"] == "genome":
                flare[r["group"]] = r

    label = lambda s: f"{group_of[s]} ({s})"
    with open(out / "qpadm_report.md", "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# qpAdm report\n")
        w("qpAdm asks whether you can be described as a mixture of a few reference populations, "
          "judged by how they relate to a set of outgroups. A model is **rejected** when "
          f"its p-value is below {a.min_p:g}. A model that is not rejected is possible, not proven.\n")
        if n_snps < WANTED_SNPS:
            w(f"> **CHECK:** only {n_snps:,} SNPs were used, and {WANTED_SNPS:,} or more are "
              "wanted. With so few, qpAdm cannot reject models that are too simple.\n")
        w("## Most likely model\n")
        if good:
            w(f"Of {len(models)} models, {len(good)} fit. This one has the best balance between a good "
              "fit and few sources:\n")
        else:
            w(f"**None of the {len(models)} models fits.** The closest one is below. Its shares are only "
              "a rough guide. Part of your ancestry is probably missing from the sources.\n")
        w("| Source | Share ± standard error | Local ancestry share (range) |\n| --- | --- | --- |")
        for s, weight, se in zip(best["sources"], best["weights"], best["se"]):
            f = flare.get(group_of[s])
            other = (f"{float(f['share_percent']):.0f}% ({float(f['low_percent']):.0f} to "
                     f"{float(f['high_percent']):.0f}%)") if f else "not one of its groups"
            w(f"| {label(s)} | {share_text(weight, se)} | {other} |")
        w(f"\np-value: {p_text(best['p'])}. The last column comes from your painting, by a different "
          "method, so similar shares support each other.\n")
        if len(close) > 1:
            w("## Models that explain you about as well\n")
            w(f"{len(close) - 1} other models are too close to call. Over all of them, each group's "
              "share goes from:\n\n| Group | Lowest | Highest |\n| --- | --- | --- |")
            for g, (low, high) in sorted(group_ranges(close, group_of).items(), key=lambda x: -x[1][1]):
                w(f"| {g} | {100 * low:.0f}% | {100 * high:.0f}% |")
            w("\nA group that goes down to 0% may not be part of your ancestry at all.\n")
            w("| Sources | Shares ± standard error | p-value |\n| --- | --- | --- |")
            for m in close[:MAX_ROWS]:
                shares = ", ".join(share_text(x, se) for x, se in zip(m["weights"], m["se"]))
                w(f"| {' + '.join(m['sources'])} | {shares} | {p_text(m['p'])} |")
            if len(close) > MAX_ROWS:
                w(f"\nThe other {len(close) - MAX_ROWS} are in `models.tsv`.")
            w()
        simpler = [m for m in models if len(m["sources"]) == len(best["sources"]) - 1]
        if simpler:
            w("## Why not something simpler?\n")
            w("The best models with one source fewer:\n\n| Sources | p-value | |\n| --- | --- | --- |")
            for m in sorted(simpler, key=score)[:3]:
                why = ("rejected" if m["p"] < a.min_p else "a share is below 0%" if not possible(m)
                       else "fits, but clearly worse" if m not in close else "fits about as well")
                w(f"| {' + '.join(m['sources'])} | {p_text(m['p'])} | {why} |")
            w()
        w("## Check with ADMIXTOOLS\n")
        w(f"The same model, {' + '.join(best['sources'])}, in the original qpAdm program:\n")
        w("| Fit | Shares ± standard error | p-value |\n| --- | --- | --- |")
        for name, result in checks:
            if result:
                shares = ", ".join(share_text(x, se) for x, se in zip(result[1], result[2]))
                w(f"| {name} | {shares} | {p_text(result[0])} |")
            else:
                w(f"| {name} | could not fit this model | |")
        w("\nThe first two rows should agree closely. With several sources, the default settings can "
          "give a much lower p-value, because ADMIXTOOLS adds a small amount to the diagonal of its "
          "covariance matrix (`diagplus`, 0.0001 by default), which moves the fit away from the "
          "best one.\n")
        w("## Read this before quoting a model\n")
        w("- The sources are people sampled today who stand in for your ancestors. A good fit "
          "with IBS (Spain) does not mean that your ancestors came from Spain.")
        w("- A source that contributes only 1 or 2% can be missed.")
        w("- The answer depends on `qpadm_sources` and `qpadm_right` in `config.yaml`. An "
          "ancestry that is in neither cannot be found.")
        if note := north_africa_note(sources):
            w(f"- {note}")
        w("- Chip SNPs were chosen because they vary in certain populations, which can shift "
          "the results.\n")
        w("## Settings\n\n| Item | Value |\n| --- | --- |")
        w(f"| Sources tried | {'; '.join(f'{g}: ' + ', '.join(v) for g, v in sources.items())} |")
        w(f"| Outgroups | {', '.join(a.right)} |")
        w(f"| People per population | up to {MAX_PEOPLE} |")
        w(f"| SNPs used | {n_snps:,} |")
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
