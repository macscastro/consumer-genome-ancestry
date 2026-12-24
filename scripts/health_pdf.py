#!/usr/bin/env python3
"""Put the annotation and health results in one PDF. It holds very sensitive information.

Usage: python scripts/health_pdf.py path/to/annotation_folder [--out FILE] [--name NAME]
Reads the files in that folder and changes none of them.
"""
import argparse
import csv
import datetime
import gzip
import html
import re
import sys
from pathlib import Path

import tinyhtml5  # comes with WeasyPrint

from pdf_tools import Report, breakable, drug_table, md, save, table

WARNING = """
**This PDF holds very sensitive information about your health and your family.** Read this page first.

- **What it can show:** signs of a higher risk of cancer, heart disease, Alzheimer's, Parkinson's and other serious
  diseases, diseases that you could pass on to children, and how you may respond to drugs.
- **You cannot forget it afterwards.** Decide first if you want to know. The genes with the most serious news are in the
  last chapter, on their own pages, so you can stop before it.
- **It is also about your relatives.** Your parents, brothers, sisters and children share many of these variants. They
  may not want to know.
- **Keep it private.** Do not put it in a public repository, a shared folder or a message. It cannot be made anonymous,
  and in some countries insurers may use such results.
- **It is not a medical test, and it can be wrong in both directions.** Chips often misread rare variants, and they miss
  most of the harmful ones. A finding needs a clinical laboratory to confirm it, and an empty list does not mean low risk.
  Do not start, stop or change a treatment because of it.
"""
DISEASES = ["Cancer", "Cardiovascular disease", "Metabolic disorder", "Digestive system disorder",
            "Immune system disorder", "Neurological disorder", "Other disease"]
TRAITS_SHOWN = 40
BREAKS = ("stop_gained", "frameshift", "splice_acceptor", "splice_donor", "start_lost", "stop_lost")
csv.field_size_limit(10**9)


def rows_of(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def cell(text):
    """Text for a Markdown table."""
    return re.sub(r"([*_|\\<`\[\]])", r"\\\1", " ".join(str(text).split())).replace("\\<", "&lt;")


def sections(report, skip=()):
    """Every section of a report. Long lists of genes may break after a slash."""
    out = ""
    for heading in list(report.parts)[1:]:
        if not heading.startswith(tuple(skip) or ("\0",)):
            out += f"<h3>{html.escape(heading)}</h3>" + md(breakable(report.get(heading)), demote=1)
    return out


# ---- Drugs ----

def text_of(node):
    for br in node.iter("br"):
        br.tail = " " + (br.tail or "")
    return " ".join("".join(node.itertext()).split())


def has_class(node, name):
    return name in (node.get("class") or "").split()


def your_type(items, limit=3):
    """'GENE: type 1 or type 2; OTHER: type', from entries such as 'GENE:type 1'."""
    genes = {}
    for item in items:
        for part in re.split(r"; ?(?=[A-Z0-9-]+:)", item):  # one entry can name several genes
            gene, _, kind = part.partition(":")
            genes.setdefault(gene.strip(), {})[kind.strip(" ;")] = None
    return "; ".join(f"{gene}: " + " or ".join(list(kinds)[:limit]) +
                     (f" or {len(kinds) - limit} more" if len(kinds) > limit else "") for gene, kinds in genes.items())


def drug_advice(path):
    """({drug: [advice rows]}, [drugs without a change]) from PharmCAT's own report."""
    tree = tinyhtml5.parse(path.read_text(encoding="utf-8"), namespace_html_elements=False)
    advice, plain = {}, []
    for part in tree.iter("section"):
        if not has_class(part, "guideline"):
            continue
        drug = text_of(part.find("h3"))
        for tr in part.iter("tr"):
            cells = tr.findall("td")
            tags = [text_of(d) for d in tr.iter("div") if has_class(d, "tag") and not has_class(d, "noAction")]
            if not tags or len(cells) < 5:
                continue
            source = re.sub(r" (Guideline|Label) Annotation| PGx Association.*", "", text_of(cells[0].find(".//b")))
            who = next((t for t in map(text_of, cells[0].iter("p")) if t.startswith(("Population", "Affected"))), "")
            who = re.sub(r"^(Population|Affected subgroup): ?", "", who).replace("Unspecified", "")
            types = [text_of(li) for li in cells[1].iter("li")] or [text_of(cells[1])]
            advice.setdefault(drug, []).append((source, who, types, ", ".join(tags), text_of(cells[3]).rstrip(" *∗"),
                                                text_of(cells[4])))
        if drug not in advice:
            plain.append(drug)
    return advice, plain


def drug_chapter(folder):
    body = md("**Do not start, stop or change a drug because of this chapter.** Ask a doctor or pharmacist, who can order a "
              "clinical test. The chip reads few positions in each gene, so a rare type can be missed and the gene then looks "
              "normal.") + "<h3>Your type in each gene</h3>" + drug_table(folder / "drug_response.tsv")
    page = folder / "drug_response.report.html"
    if not page.is_file():
        return body
    advice, plain = drug_advice(page)
    body += "<h3>Drugs with advice for your types</h3>" + md(
        "From published guidelines (CPIC and DPWG) and the US drug agency (FDA), collected by PharmCAT. When a gene is "
        "undecided, its possible types are joined by \"or\", and a drug can have several lines that do not agree. Only one type "
        "can be yours.")
    lines = []
    for drug in sorted(advice, key=str.lower):
        # The same advice for several possible types becomes one line.
        merged = {}
        for source, who, types, tags, what, strength in advice[drug]:
            merged.setdefault((source, who, tags, what, strength), []).extend(types)
        for i, ((source, who, tags, what, strength), types) in enumerate(merged.items()):
            strength = "" if strength == "Unspecified" else f" ({strength.lower()})"
            lines.append([f"**{cell(drug)}**" if not i else "", cell(source + (f": {who}" if who else "")),
                          breakable(cell(your_type(types))), cell(tags), cell(what + strength)])
    body += table(["Drug", "Source and patients", "Your type", "Kind of advice", "Advice"], lines) if lines else md("None.")
    body += "<h3>Drugs without a change for your types</h3>" + md(cell(", ".join(sorted(plain, key=str.lower))) or "None.")
    return body


# ---- Genes and associations ----

def gene_table(rows):
    lines = []
    for r in sorted(rows, key=lambda r: (r["gene"], int(r["pos"]))):
        frequency = f"{100 * float(r['panel_frequency']):.2g}%" if r["panel_frequency"] else "not in the panel"
        lines.append([cell(r["gene"]), cell(r["rsid"] or f"{r['chrom']}:{r['pos']} {r['ref'][:12]}>{r['alt'][:12]}"),
                      cell(r["effect"].replace("_", " ").replace("&", ", ")), cell(r["protein_change"][:40]), r["copies"],
                      frequency, r["read"]])
    return table(["Gene", "Variant", "Effect", "Change in the protein", "You have", "Frequency", "Read"], lines) if lines \
        else md("None.")


def gene_chapter(path):
    rows = list(rows_of(path))
    breaks = [r for r in rows if any(b in r["effect"] for b in BREAKS)]
    changes = [r for r in rows if not any(b in r["effect"] for b in BREAKS)]
    rare = lambda rs, yes: [r for r in rs if r["confidence"].startswith("unconfirmed") == yes]
    return (md("Everyone carries many variants like these. Most have no known effect on health, because we have two copies of most "
               "genes and can do without some of them. The genes of the last chapter are left out here.") +
            "<h3>Probably break a protein: usually right</h3>" + gene_table(rare(breaks, False)) +
            "<h3>Probably break a protein: rare, so unconfirmed</h3>" + md("**Many of these are reading errors.**") +
            gene_table(rare(breaks, True)) +
            "<h3>Change a protein: rare, so unconfirmed</h3>" + md("**Many of these are reading errors.**") +
            gene_table(rare(changes, True)) +
            "<h3>Change a protein: common</h3>" +
            md(f"{len(rare(changes, False)):,} more. They are common in the population, so a strong effect on health is "
               "unlikely. All of them are in `health/gene_effects.tsv`."))


def strongest(path):
    """({(category, trait): (p-value, number of associations, row)}, all associations) for diseases."""
    best, total = {}, 0
    for r in rows_of(path):
        total += 1
        if r["category"] not in DISEASES or r["strand"] != "ok":
            continue
        key, p = (r["category"], r["MAPPED_TRAIT"]), float(r["P-VALUE"])
        old = best.get(key)
        n = old[1] + 1 if old else 1
        best[key] = (p, n, r) if not old or p < old[0] else (old[0], n, old[2])
    return best, total


def association_table(items):
    lines = []
    for p, n, r in items:
        frequency = f"{100 * float(r['panel_frequency']):.0f}%" if r["panel_frequency"] else ""
        effect = " ".join(x for x in (r["OR or BETA"], r["95% CI (TEXT)"]) if x and x != "[NR]")
        lines.append([cell(r["MAPPED_TRAIT"][:90]), f"{n:,}", r["rsid"], cell(r["MAPPED_GENE"][:40]),
                      f"{r['your_copies']} of {r['risk_allele']}", frequency, cell(effect[:45]), r["P-VALUE"]])
    return table(["Disease", "Matches", "Strongest SNP", "Gene", "Your copies", "SNP frequency", "Effect (OR or beta)",
                  "p-value"], lines)


def association_chapter(path):
    best, total = strongest(path)
    body = md(
        f"Large studies (GWAS) compared people with and without a disease. {total:,} of their findings, for diseases and for "
        "measurements such as height, match a position that was read or imputed in your genome. **One finding says almost nothing "
        "about you:** each changes the risk by very little, most people with the variant never get the disease, and most studies "
        "were made in Europeans. Do not add them up yourself.\n\n"
        f"Below is the strongest finding for each disease, for the {TRAITS_SHOWN} strongest diseases of each kind. \"Your "
        "copies\" is how many copies you have of the allele that the study reported, 0, 1 or 2. That allele usually raises the "
        "risk, but it lowers it when the effect is an OR below 1 or a \"decrease\". \"SNP frequency\" is that of the alternative allele in the 1000 Genomes people. "
        "Every match is in `health/gwas_associations.tsv.gz`.")
    for kind in DISEASES:
        items = sorted((v for (k, _), v in best.items() if k == kind), key=lambda v: v[0])
        if items:
            more = f" ({TRAITS_SHOWN} of {len(items):,})" if len(items) > TRAITS_SHOWN else ""
            body += f"<h3>{html.escape(kind)}{more}</h3>" + association_table(items[:TRAITS_SHOWN])
    return body


# ---- The report ----

def build(folder, name):
    health, chapters, missing = folder / "health", [], []

    def chapter(title, body, wide=False):
        chapters.append((title, body, wide))

    def ready(path, what):
        if not path.is_file():
            missing.append(what)
        return path.is_file()

    if ready(folder / "annotation_report.md", "annotation"):
        r = Report(folder / "annotation_report.md")
        chapter("What was read, and some everyday traits", (
            md(r.get("What was annotated")) + "<h3>Some everyday traits</h3>" + md(r.get("Some everyday")) +
            "<h3>How far to trust it</h3>" + md(r.get("How far"))))
    if ready(folder / "lineage_report.md", "maternal and paternal lines"):
        r = Report(folder / "lineage_report.md")
        chapter("Your maternal and paternal lines", md(r.get("")) + sections(r))
    if ready(health / "clinvar_report.md", "ClinVar"):
        r = Report(health / "clinvar_report.md")
        intro = re.sub(r"Genes that can bring more serious news.*\n?", "Genes that can bring more serious news are only in the last "
                       "chapter. This one does not say if they have findings.\n", r.get(""))
        chapter("Variants that ClinVar links to a disease", md(intro) + sections(r), wide=True)
    if ready(health / "drug_response.tsv", "drug response"):
        chapter("How you may respond to some drugs", drug_chapter(health), wide=True)
    if ready(health / "gene_effects.tsv", "effects on proteins"):
        chapter("Variants that change a protein", gene_chapter(health / "gene_effects.tsv"), wide=True)
    if ready(health / "gwas_associations.tsv.gz", "GWAS associations"):
        chapter("Diseases in large genetic studies", association_chapter(health / "gwas_associations.tsv.gz"), wide=True)
    if ready(health / "sensitive_genes.md", "sensitive genes"):
        r = Report(health / "sensitive_genes.md")
        stop = md("**Stop here if you are not sure that you want to know.** This chapter covers genes linked to inherited cancer, "
                  "heart disease, dementia, Parkinson's and similar conditions, including the APOE type and its link with "
                  "Alzheimer's. It starts on the next page. You do not have to read it. It can also concern your relatives.")
        body = md(re.sub(r"^This file covers.*?\n\n", "", r.get(""), flags=re.S)) + sections(r)
        body = body.replace("Genes in this file:", "Genes in this chapter:")
        if (health / "sensitive_gene_effects.tsv").is_file():
            body += "<h3>All variants that change a protein in these genes</h3>" + md(
                "Most are harmless and common.") + gene_table(list(rows_of(health / "sensitive_gene_effects.tsv")))
        if (health / "sensitive_gwas.tsv.gz").is_file():
            best, _ = strongest(health / "sensitive_gwas.tsv.gz")
            items = sorted(best.values(), key=lambda v: v[0])[:TRAITS_SHOWN]
            body += "<h3>Diseases in large genetic studies, near these genes</h3>" + (
                md(f"The strongest finding for each disease, at most {TRAITS_SHOWN}. The previous chapter explains the columns.") +
                association_table(items) if items else md("None."))
        chapter("Sensitive genes", f'<div class="box">{stop}</div><div class="next">{body}</div>', wide=True)

    first = f"<h1>{html.escape(name + ': ' if name else '')}{'annotation' if name else 'Annotation'} and health report</h1>"
    first += (f'<p class="lead">From a consumer DNA file, compared with public databases. Made on '
              f'{datetime.date.today():%-d %B %Y}.</p><div class="box">{md(WARNING)}</div>')
    if missing:
        first += '<div class="box">' + md("**Not in this report**, because no results were found: " + "; ".join(missing) + ".") + "</div>"
    first += '<div class="toc"><h3>Contents</h3><ul class="contents">' + "".join(
        f'<li><a href="#c{i}">{i}. {html.escape(t)} </a></li>' for i, (t, _, _) in enumerate(chapters, 1)) + "</ul></div>"
    first += "<h3>How it was made</h3>" + md("Everything was computed on your own computer, with bcftools, ClinVar, PharmCAT, the GWAS Catalog, Haplogrep 3 and "
                "Yleaf. Tables that are too long for a PDF are named in each chapter.")
    return first + "".join(
        f'<section{" class=wide" if wide else ""}><h2 id="c{i}">{i}. {html.escape(t)}</h2>{body}</section>'
        for i, (t, body, wide) in enumerate(chapters, 1)), chapters, missing


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("folder", type=Path)
    p.add_argument("--out", type=Path, help="the PDF to write (default: PRIVATE_health_report.pdf in the folder)")
    p.add_argument("--name", default="", help="a name for the title (none by default)")
    a = p.parse_args()
    body, chapters, missing = build(a.folder, a.name)
    if not chapters:
        raise SystemExit(f"No annotation results in {a.folder}")
    out = a.out or a.folder / "PRIVATE_health_report.pdf"
    save(body, out, "Annotation and health report", "PRIVATE: very sensitive health information", True)
    print("It holds very sensitive information about you and your relatives. Think before you open or share it.")
    if missing:
        print("Without results, so left out: " + "; ".join(missing), file=sys.stderr)


if __name__ == "__main__":
    main()
