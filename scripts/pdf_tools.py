"""Shared parts of the PDF reports: the page style, and how Markdown reports are read and laid out."""
import csv
import html
import re
import sys
from pathlib import Path

import markdown
from weasyprint import HTML

CSS = """
@font-face { font-family: Report; src: url(FONTS/Ubuntu-R.ttf); }
@font-face { font-family: Report; font-weight: bold; src: url(FONTS/Ubuntu-B.ttf); }
@font-face { font-family: Report; font-style: italic; src: url(FONTS/Ubuntu-RI.ttf); }
@page { size: A4; margin: 17mm 18mm 17mm;
        @bottom-left { content: "FOOTER"; font: 8pt Report, sans-serif; color: FOOTCOLOR; }
        @bottom-right { content: counter(page) " / " counter(pages); font: 8pt Report, sans-serif; color: #666; } }
@page wide { size: A4 landscape; }
body { font: 10pt/1.4 Report, "DejaVu Sans", sans-serif; color: #222; }
h1 { font-size: 24pt; line-height: 1.2; margin: 0 0 2mm; }
h2 { font-size: 16pt; line-height: 1.25; margin: 0 0 3mm; padding-bottom: 1.5mm; border-bottom: 1.5pt solid #0072B2;
     break-before: page; bookmark-level: 1; }
h2.first { break-before: auto; margin-top: 8mm; }
h3 { font-size: 11.5pt; margin: 5mm 0 1.5mm; break-after: avoid; bookmark-level: 2; }
h4 { font-size: 10pt; margin: 4mm 0 1mm; break-after: avoid; bookmark-level: none; }
p, ul { margin: 0 0 2.5mm; } ul { padding-left: 5mm; } li { margin-bottom: 1mm; }
p { orphans: 2; widows: 2; }
.lead { color: #555; }
table { border-collapse: collapse; width: 100%; margin: 1.5mm 0 4mm; font-size: 8.5pt; line-height: 1.35; }
th { text-align: left; border-bottom: 1pt solid #222; padding: 1mm 2mm 1mm 0; vertical-align: bottom; }
td { border-bottom: .4pt solid #ccc; padding: .75mm 2mm .75mm 0; vertical-align: top; overflow-wrap: break-word; }
table.short { break-inside: avoid; }
.nb { white-space: nowrap; }
tr { break-inside: avoid; } thead { display: table-header-group; }
code { font-family: inherit; font-style: italic; overflow-wrap: anywhere; }
a { color: #0072B2; text-decoration: none; }
.wide img { max-height: 150mm; width: auto !important; }
figure { margin: 2mm 0 4mm; text-align: center; break-inside: avoid; } figure img { max-width: 100%; }
figcaption { font-size: 8.5pt; color: #555; text-align: left; margin-top: 1.5mm; }
.box { border-left: 3pt solid #D55E00; background: #fbf3ee; padding: 2.5mm 4mm; margin: 3mm 0 5mm; break-inside: avoid; }
.box p { margin: 0 0 1mm; }
.wide { page: wide; } .summary td:first-child { width: 34%; font-weight: bold; }
.contents { columns: 2; list-style: none; padding: 0; font-size: 9pt; margin: 0; } .contents li { margin: 0; }
.next { break-before: page; }
.toc { break-inside: avoid; } .contents a { color: inherit; }
.contents a::after { content: leader(".") target-counter(attr(href), page); }
"""


class Report:
    """One Markdown report, split at its '## ' headings."""

    def __init__(self, path):
        self.path = Path(path)
        self.found = self.path.is_file()
        self.parts = {}
        if self.found:
            text = re.sub(r"(<br>\n?)+", "", self.path.read_text(encoding="utf-8"))
            pieces = re.split(r"^## +(.+)$", text, flags=re.M)
            self.parts[""] = re.sub(r"^# .+$", "", pieces[0], count=1, flags=re.M)
            self.parts.update(zip(pieces[1::2], pieces[2::2]))

    def get(self, start):
        """The text of the section whose heading begins with `start`."""
        for name, text in self.parts.items():
            if name.startswith(start) and (start or not name):
                return text.strip()
        print(f"warning: {self.path} has no section '{start}'", file=sys.stderr)
        return ""

    def rows(self, start, first=""):
        """Rows of the first table in a section, or of the one whose header begins with `first`."""
        for block in re.findall(r"(?:^\|.*\n?)+", self.get(start), flags=re.M):
            lines = [[c.strip() for c in line.strip().strip("|").split("|")] for line in block.strip().split("\n")]
            if lines[0][0].startswith(first):
                return lines[2:]
        return []

    def prose(self, start):
        """A section without its tables and pictures."""
        return re.sub(r"(?m)^(\||!\[).*\n?", "", self.get(start)).strip()


def md(text, demote=0):
    text = re.sub(r"(?m)^(#+) ", lambda m: "#" * (len(m[1]) + demote) + " ", text)
    # A list needs an empty line before it.
    text = re.sub(r"(?m)^(?!- |\s)(.+)\n(?=- )", r"\1\n\n", text)
    page = markdown.markdown(text, extensions=["tables", "sane_lists"])
    page = page.replace("p-value", '<span class="nb">p-value</span>')
    # Short tables stay on one page.
    return re.sub(r"(?s)<table>(.*?)</table>",
                  lambda m: f'<table{" class=short" if m[1].count("<tr>") < 18 else ""}>{m[1]}</table>', page)


def table(header, rows):
    lines = [header, ["---"] * len(header), *rows]
    return md("\n".join("| " + " | ".join(str(c) for c in line) + " |" for line in lines))


def breakable(text):
    return re.sub(r"(?<=[A-Z0-9])/(?=[A-Z])", "/\u200b", text)


def drug_table(path):
    with open(path, encoding="utf-8") as fh:
        next(fh)
        rows = []
        for r in csv.DictReader(fh, delimiter="\t"):
            types = (r["Source Diplotype"] or "").split(" OR ")
            if len(types) > 1:
                rows.append([r["Gene"], f"Undecided: {len(types)} types are possible", "Undecided"])
            else:
                rows.append([r["Gene"], types[0].replace("|", "/"), (r["Phenotype"] or "").strip() or "See the full report"])
    # Star names such as *1/*2 must not be read as Markdown.
    rows = [[re.sub(r"([*_])", r"\\\1", c) for c in row] for row in sorted(rows)]
    return table(["Gene", "Your type", "What it means"], rows)


def save(body, out, title, footer, private):
    """Write the pages. `footer` stands on every page, in red when the PDF is private."""
    css = (CSS.replace("FONTS", (Path(sys.prefix) / "fonts").as_uri()).replace("FOOTER", footer)
           .replace("FOOTCOLOR", "#B03A00" if private else "#666"))
    HTML(string=f'<html lang="en"><head><meta charset="utf-8"><title>{html.escape(title)}</title>'
                f"<style>{css}</style></head><body>{body}</body></html>").write_pdf(out)
    print(f"Wrote {Path(out).resolve()}")
