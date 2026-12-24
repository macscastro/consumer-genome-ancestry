#!/usr/bin/env python3
"""Write the annotation reports. Everything about health goes to the health/ folder."""
import argparse
import csv
import gzip
import json
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

LOSS = {"stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost", "stop_lost"}
CHANGE = {"missense", "inframe_insertion", "inframe_deletion", "inframe_altering", "protein_altering"}
STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3,
         "criteria_provided,_multiple_submitters,_no_conflicts": 2,
         "criteria_provided,_single_submitter": 1, "criteria_provided,_conflicting_classifications": 1}
RISK = ("risk", "association", "affects", "protective")
# Around APOE many SNPs reveal the APOE type.
APOE_REGION = ("chr19", 44_800_000, 45_010_000)
APOE = {"rs429358": ("chr19", 44908684, "C"), "rs7412": ("chr19", 44908822, "T")}
CARRIED = ["chrom", "pos", "id", "ref", "alt", "gt", "gp", "imputed", "ac", "an", "effect", "clinvar_id",
           "clnsig", "review", "disease", "conflict", "genes", "rs"]
# SNP: (chromosome, position, trait, allele counted, meaning of 0, 1 and 2 copies)
TRAITS = {
    "rs12913832": ("chr15", 28120472, "Eye colour", "G", (
        "Brown eyes are most likely", "Brown or in-between eyes are most likely", "Blue or grey eyes are most likely")),
    "rs4988235": ("chr2", 135851076, "Digesting milk as an adult", "A", (
        "Without the European variant for it. Other variants, found in Africa and the Middle East, were not checked",
        "Usually can digest milk", "Usually can digest milk")),
    "rs17822931": ("chr16", 48224287, "Earwax", "T", ("Wet", "Wet", "Dry")),
    "rs10246939": ("chr7", 141972804, "Tasting PTC-like bitterness (as in broccoli)", "C", (
        "Weak or none", "Medium", "Strong")),
    "rs3827760": ("chr2", 108897145, "Hair thickness (EDAR)", "G", (
        "Without the variant for thick, straight hair common in East Asia and the Americas",
        "One copy of the variant for thick, straight hair", "Two copies of the variant for thick, straight hair")),
    "rs1426654": ("chr15", 48134287, "Skin colour (SLC24A5)", "A", (
        "No copy of the lighter-skin variant", "One copy of the lighter-skin variant",
        "Two copies of the lighter-skin variant")),
    "rs16891982": ("chr5", 33951588, "Skin and hair colour (SLC45A2)", "G", (
        "No copy of the lighter-skin variant", "One copy of the lighter-skin variant",
        "Two copies of the lighter-skin variant")),
    "rs12203592": ("chr6", 396321, "Freckles and sun sensitivity (IRF4)", "T", (
        "No copy of the variant for freckles", "One copy: freckles are more likely",
        "Two copies: freckles are more likely")),
    "rs1815739": ("chr11", 66560624, "Muscle fibres (ACTN3)", "T", (
        "Makes alpha-actinin-3, common in sprinters", "Makes alpha-actinin-3",
        "Makes no alpha-actinin-3, as about 1 in 5 Europeans. No effect on health")),
}


def query(bcf, fmt, *extra):
    """Rows of `bcftools query`, split at tabs."""
    proc = subprocess.Popen(["bcftools", "query", "-f", fmt, *extra, str(bcf)], stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        yield line.rstrip("\n").split("\t")
    if proc.wait():
        raise SystemExit(f"bcftools could not read {bcf}")


def alleles(gt, ref, alt):
    """The bases of a genotype such as 0|1. Empty if it is missing."""
    names = [ref, *alt.split(",")]
    parts = gt.replace("|", "/").split("/")
    return [] if "." in parts else [names[int(k)] for k in parts]


class Regions:
    """Local ancestry of a position: one group for each of the two copies."""

    def __init__(self, path):
        self.pieces = defaultdict(list)
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                self.pieces[r["chrom"]].append((int(r["start_b38"]), int(r["end_b38"]), r["group"]))

    def __call__(self, chrom, pos):
        found = sorted(g for start, end, g in self.pieces[chrom] if start <= pos < end)
        return " / ".join(dict.fromkeys(found)) or "not known"


def effects(text):
    """(gene, consequence, protein change) for each effect in a BCSQ tag."""
    for item in text.split(","):
        if item in (".", "") or item.startswith("@"):  # @ points to the variant that holds the joint effect
            continue
        f = item.split("|") + [""] * 6
        yield f[1], f[0].lstrip("*"), f[5]


def clinvar_class(sig):
    main = sig.split("|")[0]
    low = sig.lower()
    if main.startswith("Conflicting"):
        return "conflicting"
    if main.startswith(("Pathogenic", "Likely_pathogenic")):
        return "pathogenic"
    if any(word in low for word in RISK):
        return "risk"
    return "other"


def words(text, limit=3):
    names = [n for n in dict.fromkeys(text.replace("_", " ").split("|"))
             if n not in (".", "not provided", "not specified", "See cases")]
    more = f" and {len(names) - limit} more" if len(names) > limit else ""
    return "; ".join(names[:limit]) + more if names else "not named"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("calls", "clinvar", "clinvar-date", "gwas", "segments", "stats", "out"):
        p.add_argument(f"--{name}", required=True)
    p.add_argument("--sensitive", nargs="+", required=True)
    p.add_argument("--rare-below", type=float, required=True)
    p.add_argument("--min-frequency", type=float, required=True)
    p.add_argument("--min-probability", type=float, required=True)
    p.add_argument("--chroms", nargs="+", required=True)
    a = p.parse_args()

    calls, out = Path(a.calls), Path(a.out)
    health = out / "health"
    health.mkdir(parents=True, exist_ok=True)
    sensitive = set(a.sensitive)
    region = Regions(a.segments)
    with open(a.stats) as fh:
        male = json.load(fh)["sex"] == "XY"
    csv.field_size_limit(10**9)

    def is_sensitive(chrom, pos, genes):
        c, start, end = APOE_REGION
        return bool(sensitive & set(genes)) or (chrom == c and start <= pos <= end)

    # 1. The variants you carry.
    kinds, sizes = defaultdict(set), Counter()
    clinical, effect_rows = [], []
    for chrom in a.chroms:
        with gzip.open(calls / f"{chrom}.carried.tsv.gz", "rt") as fh:
            for line in fh:
                r = dict(zip(CARRIED, line.rstrip("\n").split("\t")))
                pos, imputed = int(r["pos"]), r["imputed"] == "1"
                key = (chrom, pos, r["ref"], r["alt"])
                sizes["imputed" if imputed else "typed"] += 1
                known = r["an"] not in (".", "0")
                freq = int(r["ac"].split(",")[0]) / int(r["an"]) if known else None
                rare = freq is None or min(freq, 1 - freq) < a.rare_below
                got = alleles(r["gt"], r["ref"], r["alt"])
                n = sum(x != r["ref"] for x in got)
                single = len(got) == 1 or (chrom == "chrX" and male) or chrom == "chrM"
                copies = "the only copy" if single else ("two copies" if n == 2 else "one copy")
                genes = [g.split(":")[0] for g in r["genes"].split("|") if g != "."]
                row = {"chrom": chrom, "pos": pos, "ref": r["ref"], "alt": r["alt"],
                       "rsid": f"rs{r['rs'].split(',')[0]}" if r["rs"] != "." else
                       (r["id"] if r["id"].startswith("rs") else ""),
                       "copies": copies, "panel_frequency": "" if freq is None else f"{freq:.4f}",
                       "read": "imputed" if imputed else "typed",
                       "probability": max(map(float, r["gp"].split(","))) if imputed else "",
                       "confidence": "unconfirmed (rare)" if rare else "usable",
                       "local_ancestry": region(chrom, pos) if not chrom == "chrM" else "maternal line"}
                for gene, what, change in effects(r["effect"]):
                    parts = set(what.split("&"))
                    kind = "loss" if parts & LOSS else "change" if parts & CHANGE else None
                    if kind:
                        kinds[kind, row["read"], rare].add(key)
                        effect_rows.append((is_sensitive(chrom, pos, [gene]),
                                            {"gene": gene, "effect": what, "protein_change": change, **row}))
                if r["clnsig"] != ".":
                    clinical.append((is_sensitive(chrom, pos, genes), {
                        "gene": "/".join(n for n in genes if not n.startswith("LOC")) or "none",
                        "class": clinvar_class(r["clnsig"]), "clinvar": r["clnsig"].replace("_", " "),
                        "stars": STARS.get(r["review"], 0), "conditions": words(r["disease"], 99),
                        "votes": r["conflict"].replace("_", " "),
                        "clinvar_id": r["clinvar_id"], **row}))

    # 2. Which disease positions the chip read at all.
    disease = defaultdict(set)
    for chrom, pos, sig in query(a.clinvar, "%CHROM\t%POS\t%CLNSIG\n"):
        if clinvar_class(sig) == "pathogenic":
            disease[chrom].add(int(pos))
    spots = {(c, pos): name for name, (c, pos, *_) in {**TRAITS, **APOE}.items()}
    seen, tested, typed = {}, 0, 0
    # The lines are split only when they are needed, which saves a lot of memory.
    gwas = defaultdict(list)
    with gzip.open(a.gwas, "rt") as fh:
        names = next(fh).rstrip("\n").split("\t")
        for line in fh:
            chrom, pos, _ = line.split("\t", 2)
            gwas[chrom, int(pos)].append(line)
    counts = Counter()
    extra = ["risk_allele", "your_copies", "strand", "read", "panel_frequency"]
    with gzip.open(health / "gwas_associations.tsv.gz", "wt") as open_fh, \
            gzip.open(health / "sensitive_gwas.tsv.gz", "wt") as closed_fh:
        columns = None
        for chrom in a.chroms:
            tag = lambda name: f"%{name}" if chrom != "chrM" else "."
            fmt = f"%POS\t%REF\t%ALT[\t%GT]\t{tag('IMP')}\t{tag('PANEL_AC')}\t{tag('PANEL_AN')}\n"
            for pos, ref, alt, gt, imp, ac, an in query(calls / f"{chrom}.bcf", fmt):
                pos, got = int(pos), alleles(gt, ref, alt)
                if imp != "1":
                    typed += 1
                    tested += pos in disease[chrom]
                if not got:
                    continue
                if (chrom, pos) in spots and len(ref) == 1:
                    seen[spots[chrom, pos]] = (got, "imputed" if imp == "1" else "typed")
                for line in gwas.get((chrom, pos), ()):
                    g = dict(zip(names, line.rstrip("\n").split("\t")))
                    # A typed SNP where you have only the usual allele has no second allele to compare with.
                    options = {ref, *alt.split(",")} - {"."}
                    if g["allele"] not in options and len(options) > 1:
                        counts["allele"] += 1
                        continue
                    if len(ref) != 1 or any(len(x) != 1 for x in options):
                        continue
                    fields = {k: v for k, v in g.items() if k not in ("chrom", "pos", "allele")}
                    row = {"chrom": chrom, "pos": pos, "risk_allele": g["allele"],
                           "your_copies": got.count(g["allele"]),
                           "strand": "uncertain (A/T or C/G)" if options in ({"A", "T"}, {"C", "G"}) else "ok",
                           "read": "imputed" if imp == "1" else "typed",
                           "panel_frequency": "" if an in (".", "0") else
                           f"{int(ac.split(',')[0]) / int(an):.4f}", **fields}
                    if columns is None:
                        columns = ["chrom", "pos", "rsid", *extra, *(k for k in fields if k != "rsid")]
                        for fh in (open_fh, closed_fh):
                            fh.write("\t".join(columns) + "\n")
                    near = [x.strip() for x in g["MAPPED_GENE"].replace(" - ", ",").split(",")]
                    hidden = is_sensitive(chrom, pos, near)
                    counts["sensitive" if hidden else "gwas"] += 1
                    (closed_fh if hidden else open_fh).write("\t".join(str(row[c]) for c in columns) + "\n")

    write_table(health / "gene_effects.tsv", [r for s, r in effect_rows if not s])
    write_table(health / "sensitive_gene_effects.tsv", [r for s, r in effect_rows if s])
    write_table(health / "clinvar_matches.tsv", [r for s, r in clinical if not s])
    write_table(health / "sensitive_clinvar_matches.tsv", [r for s, r in clinical if s])
    write_clinical(health / "clinvar_report.md", [r for s, r in clinical if not s], a, tested)
    write_sensitive(health / "sensitive_genes.md", [r for s, r in clinical if s], seen, a)
    write_main(out / "annotation_report.md", sizes, kinds, seen, typed, tested, counts, a)


def write_table(path, rows):
    with open(path, "w") as fh:
        if rows:
            fh.write("\t".join(rows[0]) + "\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r.values()) + "\n")


CONFIRM = ("**None of this is a diagnosis.** Chips and imputation make mistakes, above all for rare variants: in one "
           "study, only 16% of the very rare variants (below 0.001%) that a common chip reported were real. Before "
           "you act on anything here, or tell relatives, have it confirmed by a clinical laboratory, ideally "
           "with a genetic counsellor. Do not start or stop a treatment because of this file.\n")


def table(w, rows):
    if not rows:
        w("None.\n")
        return
    w("| Gene | Variant | You have | Conditions | ClinVar says | Stars (0 to 4) | Frequency | Read | Local ancestry |")
    w("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for r in sorted(rows, key=lambda r: (-r["stars"], r["gene"])):
        name = r["rsid"] or f"{r['chrom']}:{r['pos']} {r['ref']}>{r['alt']}"
        link = f"[{name}](https://www.ncbi.nlm.nih.gov/clinvar/variation/{r['clinvar_id']}/)"
        freq = f"{100 * float(r['panel_frequency']):.2g}%" if r["panel_frequency"] else "not in the panel"
        read = f"imputed ({r['probability']:.2f})" if r["read"] == "imputed" else "typed"
        votes = f" ({r['votes'].replace('|', '; ')})" if r["votes"] != "." else ""
        conditions = "; ".join(r["conditions"].split("; ")[:3])
        more = len(r["conditions"].split("; ")) - 3
        conditions += f" and {more} more" if more > 0 else ""
        w(f"| {r['gene']} | {link} | {r['copies']} | {conditions} | {r['clinvar'].replace('|', ', ')}{votes} | "
          f"{r['stars']} | {freq} | {read} | {r['local_ancestry']} |")
    w()


def findings(w, rows, rare):
    """The three groups of ClinVar findings, first the usable calls and then the rare ones."""
    harmful = [r for r in rows if r["class"] == "conflicting" and "athogenic(" in r["votes"].replace(" ", "")]
    groups = [("Pathogenic or likely pathogenic", [r for r in rows if r["class"] == "pathogenic"]),
              ("Laboratories disagree, and at least one says pathogenic", harmful),
              ("Risk factors, associations and protective variants", [r for r in rows if r["class"] == "risk"])]
    w("## Calls that are usually right\n")
    w(f"Variants that at least {100 * rare:g}% of the 1000 Genomes people's chromosomes carry. A common variant "
      "rarely causes a serious disease by itself, whatever its label says.\n")
    for name, items in groups:
        w(f"### {name}\n")
        table(w, [r for r in items if r["confidence"] == "usable"])
    w("## Unconfirmed: rare variants read by the chip\n")
    w("**Many of these are reading errors.** Rare variants are listed only when the chip read them. Rare "
      "imputed variants are left out completely.\n")
    for name, items in groups:
        w(f"### {name}\n")
        table(w, [r for r in items if r["confidence"] != "usable"])


HOW_TO_READ = ("- **One copy or two:** many conditions need two damaged copies of a gene (recessive). With one copy you "
               "are then a healthy carrier. Others need only one (dominant). The ClinVar link tells which.\n"
               "- **Stars** are ClinVar's review level: 0 has no stated criteria, 2 means that several "
               "laboratories agree, 3 and 4 mean an expert panel or guideline.\n"
               "- **Local ancestry** is the ancestry of that stretch of your genome, from the chromosome painting.\n")


def write_clinical(path, rows, a, tested):
    with open(path, "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# ClinVar report\n")
        w(CONFIRM)
        w(f"**An empty list does not mean low risk.** The chip read {tested:,} positions where ClinVar knows a disease "
          "variant, a small part of all of them. It cannot see most of the known harmful variants, nor "
          "insertions, deletions and copy-number changes.\n")
        w("Genes that can bring more serious news have their own file, `sensitive_genes.md`. This report "
          "does not say whether that file has findings.\n")
        w(HOW_TO_READ)
        findings(w, rows, a.rare_below)
        other = Counter(r["clinvar"].split("|")[0] for r in rows if r["class"] in ("other", "conflicting"))
        w("## Everything else in ClinVar\n")
        w("These are in `clinvar_matches.tsv`. Most are harmless.\n\n| ClinVar label | Variants you carry |\n| --- | --- |")
        for label, n in other.most_common(8):
            w(f"| {label} | {n:,} |")
        w(f"\nClinVar version: {a.clinvar_date}.")


def write_sensitive(path, rows, seen, a):
    with open(path, "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# Sensitive genes\n")
        w("This file covers genes linked to inherited cancer, heart disease, dementia, Parkinson's and "
          "similar conditions. **You do not have to read it.** Decide first whether you want to know, "
          "because you cannot forget it afterwards, and it can also concern your relatives.\n")
        w(CONFIRM)
        w("**An empty list does not mean low risk.** The chip misses most of the harmful variants in these genes.\n")
        w(HOW_TO_READ)
        w("<br>\n" * 25)
        w("## APOE (Alzheimer's risk)\n")
        both = [seen.get(s) for s in APOE]
        if all(both) and all(len(g) == 2 for g, _ in both):
            four, two = (g.count(APOE[s][2]) for s, (g, _) in zip(APOE, both))
            names = ["e2"] * two + ["e3"] * max(0, 2 - two - four) + ["e4"] * four
            read = "typed" if all(k == "typed" for _, k in both) else "at least one of the two SNPs was imputed"
            w(f"Your type is **{'/'.join(names[:2])}** ({read}).\n" if two + four <= 2 else "Unclear reading.\n")
            w("e3/e3 is the most common type. Each e4 copy raises the risk of late Alzheimer's disease, and e2 "
              "lowers it. Most estimates come from Europeans, and the effect of e4 seems weaker in people of "
              "African ancestry. Many people with e4 never get the disease.\n")
        else:
            w("Not known: at least one of its two SNPs could not be read.\n")
        findings(w, rows, a.rare_below)
        w("More detail: `sensitive_clinvar_matches.tsv`, `sensitive_gene_effects.tsv` and "
          "`sensitive_gwas.tsv.gz`.\n")
        w(f"Genes in this file: {', '.join(sorted(a.sensitive))}.")


def write_main(path, sizes, kinds, seen, typed, tested, counts, a):
    with open(path, "w") as fh:
        w = lambda s="": fh.write(s + "\n")
        w("# Annotation report\n")
        w("This report has no health findings. Those are in the `health` folder, so that you choose what to open.\n")
        w("| File | Contents |\n| --- | --- |")
        w("| `lineage_report.md` | Maternal and paternal haplogroups |")
        w("| `health/clinvar_report.md` | Variants that ClinVar links to a disease, without the sensitive genes |")
        w("| `health/drug_response.report.html` | How you may respond to some drugs, from PharmCAT. It also covers RYR1 and CACNA1S, which matter for anaesthesia |")
        w("| `health/gwas_associations.tsv.gz` | GWAS Catalog associations, including diseases |")
        w("| `health/gene_effects.tsv` | Every variant you carry that changes a protein |")
        w("| `health/sensitive_genes.md` | **Think before you open it.** Cancer, heart and dementia genes, APOE included |")
        w("| other `health/sensitive_*` files | The tables behind it |\n")
        w("## What was annotated\n")
        w("| Variants you carry | Number |\n| --- | --- |")
        w(f"| Read by the chip | {sizes['typed']:,} |\n| Imputed, common and confident | {sizes['imputed']:,} |\n")
        w("| Effect on a protein | Typed | Typed, rare (unconfirmed) | Imputed |\n| --- | --- | --- | --- |")
        for kind, name in (("loss", "Probably breaks it"), ("change", "Changes it")):
            n = [len(kinds[kind, *k]) for k in (("typed", False), ("typed", True), ("imputed", False))]
            w(f"| {name} | {n[0]:,} | {n[1]:,} | {n[2]:,} |")
        w("\nEvery healthy person carries many of these.\n")
        w("## Some everyday traits\n")
        w("| Trait | SNP | You have | Read | Usually means |\n| --- | --- | --- | --- | --- |")
        for snp, (_, _, trait, allele, meaning) in TRAITS.items():
            if snp in seen:
                got, how = seen[snp]
                w(f"| {trait} | {snp} | {'/'.join(sorted(got))} | {how} | {meaning[got.count(allele)]} |")
            else:
                w(f"| {trait} | {snp} | not read | | |")
        w("\nThese are tendencies. Many genes and your life also count, and most studies were made in Europeans.\n")
        w("## How far to trust it\n")
        w(f"- Imputed genotypes are used only with a probability of {a.min_probability:g} or more, and only when both "
          f"alleles have a frequency of at least {100 * a.min_frequency:g}%. Rarer ones were often wrong in the test "
          "on your own hidden SNPs.")
        w(f"- Typed variants below {100 * a.rare_below:g}% are marked as unconfirmed, because chips often misread them.")
        w(f"- The chip read {typed:,} positions, and {tested:,} of them have a known disease variant.")
        w(f"- {counts['gwas'] + counts['sensitive']:,} GWAS associations match your genotypes. In "
          f"{counts['allele']:,} more, the study's allele does not match, usually because it was reported on the "
          "other DNA strand. Single associations have tiny effects, so do not add them up yourself.")
        w("- For drugs, a gene often has several possible types, because the chip reads few of its positions. A rare "
          "type can be missed, and the gene then looks normal. Ask a doctor or pharmacist before you change any drug.")
        w("- Polygenic scores are left out. Most were built in Europeans and work poorly in people of mixed "
          "ancestry.")
        w("- Copy-number changes, repeat expansions such as Huntington's, HLA types and the drug gene CYP2D6 "
          "cannot be read from this file.\n")
        w(f"Databases: ClinVar {a.clinvar_date}, GENCODE 39, and the GWAS Catalog at p < 5e-8.")


if __name__ == "__main__":
    main()
