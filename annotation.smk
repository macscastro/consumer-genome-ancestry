"""Optional: gene effects, diseases, drug response and lineages. The results are very sensitive.

Run it with run_annotation.sh, after run.sh has finished.
"""
import os

configfile: "config.yaml"

RESULTS = config["out_dir"]
SCRATCH = os.path.expanduser(config["scratch_dir"])
OUT = f"{RESULTS}/annotation"
DATA = "reference/annotation"
CHROMS = [f"chr{c}" for c in config["chromosomes"]]
ALL = CHROMS + ["chrM"]


wildcard_constraints:
    chrom=r"chr(\d+|X|M)",


rule all:
    input:
        f"{OUT}/PRIVATE_health_report.pdf",


# The main chromosomes only, compressed so that programs can jump to any position.
rule genome:
    output:
        fasta=f"{DATA}/genome.fa.gz",
        fai=f"{DATA}/genome.fa.gz.fai",
    params:
        url=config["genome_url"],
    shell:
        """
        curl -fsSL --speed-limit 1000 --speed-time 60 --retry 5 --retry-all-errors -C - -o {output.fasta}.part {params.url:q}
        gzip -dc {output.fasta}.part |
            awk '/^>/ {{keep = ($1 ~ /^>chr([0-9]+|X|Y|M)$/)}} keep' | bgzip -l 4 > {output.fasta}
        samtools faidx {output.fasta}
        test "$(wc -l < {output.fai})" -eq 25
        rm {output.fasta}.part
        """


rule genes:
    output:
        f"{DATA}/genes.gff3.gz",
    params:
        url=config["genes_url"],
        md5=config["genes_md5"],
    shell:
        """
        curl -fsSL --speed-limit 1000 --speed-time 60 --retry 5 --retry-all-errors -o {output}.gtf {params.url:q}
        echo "{params.md5}  {output}.gtf" | md5sum -c --quiet -
        gzip -dc {output}.gtf | python scripts/gencode_gff.py | bgzip > {output}
        rm {output}.gtf
        """


# Always the newest weekly version. Delete clinvar.bcf to update it.
rule clinvar:
    output:
        bcf=f"{DATA}/clinvar.bcf",
        csi=f"{DATA}/clinvar.bcf.csi",
        date=f"{DATA}/clinvar.date",
    params:
        url=config["clinvar_url"],
    shell:
        """
        curl -fsSL --speed-limit 1000 --speed-time 60 --retry 5 --retry-all-errors -o {output.bcf}.vcf.gz {params.url}/clinvar.vcf.gz
        md5=$(curl -fsSL --speed-limit 1000 --speed-time 60 --retry 5 --retry-all-errors {params.url}/clinvar.vcf.gz.md5 | cut -d' ' -f1)
        echo "$md5  {output.bcf}.vcf.gz" | md5sum -c --quiet -
        for c in $(seq 1 22) X Y; do echo "$c chr$c"; done > {output.bcf}.names
        echo "MT chrM" >> {output.bcf}.names
        # ClinVar's header does not list the chromosomes. bcftools takes them from the index.
        bcftools index -t {output.bcf}.vcf.gz
        bcftools view -h {output.bcf}.vcf.gz | sed -n 's/^##fileDate=//p' > {output.date}
        bcftools annotate --rename-chrs {output.bcf}.names -Ob -o {output.bcf} \
            -x '^INFO/CLNSIG,INFO/CLNREVSTAT,INFO/CLNDN,INFO/CLNSIGCONF,INFO/GENEINFO,INFO/RS' \
            {output.bcf}.vcf.gz
        bcftools index -f {output.bcf}
        rm {output.bcf}.vcf.gz {output.bcf}.vcf.gz.tbi {output.bcf}.names
        """


rule gwas:
    output:
        f"{DATA}/gwas.tsv.gz",
    params:
        url=config["gwas_url"],
    shell:
        """
        get="curl -fsSL --speed-limit 1000 --speed-time 60 --retry 8 --retry-all-errors --retry-delay 5"
        $get -o {output}.zip {params.url}/gwas-catalog-associations_ontology-annotated-full.zip
        $get -o {output}.traits {params.url}/gwas-efo-trait-mappings.tsv
        python -m zipfile -t {output}.zip
        python scripts/slim_gwas.py {output}.traits {output}.zip | gzip > {output}
        rm {output}.zip {output}.traits
        """


rule annotate:
    input:
        lifted=f"{RESULTS}/clean/sample.b38.tsv.gz",
        y_mt=f"{RESULTS}/clean/sample.Y_MT.b37.tsv",
        stats=f"{RESULTS}/clean/clean_stats.json",
        imputed=lambda wc: [] if wc.chrom == "chrM" else f"{RESULTS}/imputed/{wc.chrom}.bcf",
        fasta=rules.genome.output,
        genes=rules.genes.output,
        clinvar=rules.clinvar.output,
    output:
        bcf=f"{OUT}/calls/{{chrom}}.bcf",
        csi=f"{OUT}/calls/{{chrom}}.bcf.csi",
        table=f"{OUT}/calls/{{chrom}}.carried.tsv.gz",
    params:
        imputed=f"{RESULTS}/imputed",
        data=DATA,
        out=OUT,
        min_p=config["annotation_min_probability"],
        min_af=config["annotation_min_frequency"],
    shell:
        """
        bash scripts/annotate_chrom.sh {wildcards.chrom} {input.lifted} {input.y_mt} {input.stats} \
            {params.imputed:q} {params.data:q} {params.out:q} {params.min_p} {params.min_af}
        """


rule report:
    input:
        calls=expand(f"{OUT}/calls/{{chrom}}.bcf", chrom=ALL),
        tables=expand(f"{OUT}/calls/{{chrom}}.carried.tsv.gz", chrom=ALL),
        clinvar=f"{DATA}/clinvar.bcf",
        date=f"{DATA}/clinvar.date",
        gwas=rules.gwas.output,
        segments=f"{RESULTS}/local_ancestry/segments.tsv",
        stats=f"{RESULTS}/clean/clean_stats.json",
    output:
        f"{OUT}/annotation_report.md",
    params:
        out=OUT,
        chroms=ALL,
        sensitive=config["sensitive_genes"],
        rare=config["annotation_rare_below"],
        min_p=config["annotation_min_probability"],
        min_af=config["annotation_min_frequency"],
    shell:
        """
        python scripts/annotation_report.py --calls {params.out:q}/calls --clinvar {input.clinvar:q} \
            --clinvar-date "$(cat {input.date:q})" --gwas {input.gwas:q} --segments {input.segments} \
            --stats {input.stats} --out {params.out:q} --chroms {params.chroms} \
            --rare-below {params.rare} --min-probability {params.min_p} --min-frequency {params.min_af} \
            --sensitive {params.sensitive}
        """


rule drugs:
    input:
        calls=expand(f"{OUT}/calls/{{chrom}}.bcf", chrom=CHROMS),
        fasta=f"{DATA}/genome.fa.gz",
    output:
        html=f"{OUT}/health/drug_response.report.html",
        table=f"{OUT}/health/drug_response.tsv",
    params:
        out=OUT,
        scratch=f"{SCRATCH}/drugs",
    shell:
        """
        bash scripts/drug_response.sh {params.scratch:q} {params.out:q}/health {input.fasta:q} {input.calls}
        """


rule lineages:
    input:
        y_mt=f"{RESULTS}/clean/sample.Y_MT.b37.tsv",
        stats=f"{RESULTS}/clean/clean_stats.json",
        fasta=rules.genome.output.fasta,
    output:
        f"{OUT}/lineage_report.md",
    params:
        scratch=f"{SCRATCH}/lineages",
    shell:
        """
        python scripts/lineages.py --y-mt {input.y_mt} --stats {input.stats} --fasta {input.fasta:q} \
            --work {params.scratch:q} --out {output}
        """


rule pdf:
    input:
        report=f"{OUT}/annotation_report.md",
        lineages=f"{OUT}/lineage_report.md",
        drugs=f"{OUT}/health/drug_response.report.html",
    output:
        f"{OUT}/PRIVATE_health_report.pdf",
    params:
        out=OUT,
    shell:
        """
        python scripts/health_pdf.py {params.out:q} --out {output:q}
        """
