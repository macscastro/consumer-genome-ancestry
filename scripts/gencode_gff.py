#!/usr/bin/env python3
"""Turn a GENCODE GTF (stdin) into the GFF3 that bcftools csq reads (stdout).

Only one transcript per protein-coding gene is kept, the one that Ensembl calls canonical, so that each
variant gets one effect per gene.
"""
import re
import sys

ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')
WANTED = {"exon", "CDS"}


def main():
    genes = set()
    keep = None
    print("##gff-version 3")
    for line in sys.stdin:
        if line.startswith("#"):
            continue
        chrom, source, kind, start, end, score, strand, phase, text = line.rstrip("\n").split("\t")
        # Y is not annotated, and its shared ends repeat the names of genes on X.
        if kind == "gene" or chrom == "chrY":
            continue
        pairs = ATTRIBUTE.findall(text)
        a = dict(pairs)
        transcript = a["transcript_id"].split(".")[0]
        gene = a["gene_id"].split(".")[0]
        fields = (chrom, source, start, end, score, strand)
        if kind == "transcript":
            if a["transcript_type"] == "protein_coding" and ("tag", "Ensembl_canonical") in pairs:
                keep = transcript
                if gene not in genes:
                    genes.add(gene)
                    write(fields, "gene", ".", f"ID=gene:{gene};Name={a['gene_name']};biotype=protein_coding")
                write(fields, "mRNA", ".",
                      f"ID=transcript:{transcript};Parent=gene:{gene};biotype=protein_coding")
        elif transcript == keep and kind in WANTED:
            write(fields, kind, phase, f"Parent=transcript:{transcript}")


def write(fields, kind, phase, attributes):
    chrom, source, start, end, score, strand = fields
    print(chrom, source, kind, start, end, score, strand, phase, attributes, sep="\t")


if __name__ == "__main__":
    main()
