"""From a consumer DNA file to imputed genotypes, PCA, ancestry and ROH, on one computer."""
import json
import os

configfile: "config.yaml"

OUT = config["out_dir"]
SCRATCH = os.path.expanduser(config["scratch_dir"])
CHROMS = [str(c) for c in config["chromosomes"]]
AUTOSOMES = [c for c in CHROMS if c != "X"]

if not config["raw_file"]:
    raise WorkflowError("No DNA file given. Run: bash run.sh path/to/your_file.csv")


def panel_url(wc):
    v2 = ".v2" if wc.chrom == "X" else ""
    return (f"{config['kg_url']}/1kGP_high_coverage_Illumina.chr{wc.chrom}"
            f".filtered.SNV_INDEL_SV_phased_panel{v2}.vcf.gz")


# With parallel_downloads above 1, the panel files are fetched ahead of the "impute" step.
AHEAD = config.get("parallel_downloads", 1) > 1 and not config.get("example_person")


wildcard_constraints:
    chrom=r"\d+|X",


rule all:
    input:
        f"{OUT}/imputation_report.md",
        f"{OUT}/pca/pca_report.md",
        f"{OUT}/local_ancestry/local_ancestry_report.md",
        f"{OUT}/qpadm/qpadm_report.md",
        f"{OUT}/roh/roh_report.md",


# ---- 1. Clean the file and lift it to GRCh38 ----

rule chain:
    output:
        "reference/grch37_to_grch38.over.chain.gz",
    params:
        url=config["chain_url"],
        md5=config["chain_md5"],
    shell:
        """
        curl -fsSL --retry 5 --retry-all-errors -o {output}.part {params.url:q}
        echo "{params.md5}  {output}.part" | md5sum -c --quiet -
        mv {output}.part {output}
        """


# Only for run.sh --example: write a public person's file from the 1000 Genomes panel.
# The panel stays in the scratch folder, and the "impute" step uses it and deletes it.
if config.get("example_person"):

    rule example_file:
        input:
            snps="example/chr22_snps.tsv",
        output:
            config["raw_file"],
        params:
            url=f"{config['kg_url']}/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
            md5=config["kg_md5"]["22"],
            scratch=SCRATCH,
            person=config["example_person"],
        shell:
            """
            panel={params.scratch:q}/$(basename {params.url:q})
            bash scripts/get_panel.sh {params.url:q} {params.md5} "$panel"
            python example/make_example.py "$panel" {input.snps} {params.person} {output:q}
            """


rule clean_and_lift:
    input:
        raw=config["raw_file"],
        chain="reference/grch37_to_grch38.over.chain.gz",
    output:
        lifted=f"{OUT}/clean/sample.b38.tsv.gz",
        excluded=f"{OUT}/clean/excluded.tsv.gz",
        y_mt=f"{OUT}/clean/sample.Y_MT.b37.tsv",
        stats=f"{OUT}/clean/clean_stats.json",
    shell:
        """
        python scripts/clean_and_lift.py --raw {input.raw:q} --chain {input.chain} \
            --lifted {output.lifted} --excluded {output.excluded} \
            --y-mt {output.y_mt} --stats {output.stats}
        """


# ---- 2. Phase and impute with Beagle ----

rule genetic_map:
    output:
        expand("reference/maps/chr{c}.b38.gmap.gz", c=[*range(1, 23), "X"]),
    params:
        url=config["maps_url"],
        md5=config["maps_md5"],
    shell:
        """
        curl -fsSL --retry 5 --retry-all-errors -o reference/maps.tar.gz {params.url:q}
        echo "{params.md5}  reference/maps.tar.gz" | md5sum -c --quiet -
        tar -xzf reference/maps.tar.gz -C reference/maps
        touch reference/maps/*.gz
        rm reference/maps.tar.gz
        """


# Only with parallel_downloads above 1. "threads: 0" lets downloads run beside the imputation.
if AHEAD:

    rule panel:
        output:
            temp(f"{SCRATCH}/ahead/chr{{chrom}}.vcf.gz"),
        params:
            url=panel_url,
            md5=lambda wc: config["kg_md5"][wc.chrom],
        threads: 0
        resources:
            # run.sh allows 100 in all.
            download=max(1, 100 // config["parallel_downloads"]),
        shell:
            # Snakemake deletes the output of a stopped step. The other name lets it resume.
            """
            bash scripts/get_panel.sh {params.url:q} {params.md5} {output:q}.part
            mv {output:q}.part {output:q}
            """


# One rule per chromosome, so the panel files never pile up on disk, unless they are fetched ahead.
# "big_job" is limited to 1 in run.sh, so that two never share the memory.
rule impute:
    input:
        lifted=f"{OUT}/clean/sample.b38.tsv.gz",
        stats=f"{OUT}/clean/clean_stats.json",
        gmap="reference/maps/chr{chrom}.b38.gmap.gz",
        panel=f"{SCRATCH}/ahead/chr{{chrom}}.vcf.gz" if AHEAD else [],
    output:
        bcf=f"{OUT}/imputed/chr{{chrom}}.bcf",
        csi=f"{OUT}/imputed/chr{{chrom}}.bcf.csi",
        kg=f"{OUT}/kg_sites/chr{{chrom}}.bcf",
        kg_csi=f"{OUT}/kg_sites/chr{{chrom}}.bcf.csi",
        typed=f"{OUT}/typed/chr{{chrom}}.vcf.gz",
        typed_csi=f"{OUT}/typed/chr{{chrom}}.vcf.gz.csi",
        match=f"{OUT}/match/chr{{chrom}}.json",
        holdout=f"{OUT}/holdout/chr{{chrom}}.tsv",
        log=f"{OUT}/logs/chr{{chrom}}.beagle.log",
    params:
        out=OUT,
        url=panel_url,
        md5=lambda wc: config["kg_md5"][wc.chrom],
        panel=lambda wc: f"{SCRATCH}/ahead/chr{wc.chrom}.vcf.gz" if AHEAD
            else f"{SCRATCH}/{os.path.basename(panel_url(wc))}",
        scratch=SCRATCH,
        memory=config["beagle_memory"],
        window=config["beagle_window_cm"],
        min_ac=config["min_minor_allele_count"],
        holdout=config["holdout_fraction"],
        exclude=",".join(config["exclude_people"]) or "none",
    threads: config["beagle_threads"]
    resources:
        big_job=1,
    shell:
        """
        bash scripts/impute_chrom.sh chr{wildcards.chrom} {input.lifted} {input.stats} {input.gmap} \
            {params.out:q} {params.scratch:q} {params.url:q} {params.md5} \
            {params.memory} {params.window} {threads} {params.min_ac} {params.holdout} {params.exclude} {params.panel:q}
        """


rule imputation_report:
    input:
        bcfs=expand(f"{OUT}/imputed/chr{{chrom}}.bcf", chrom=CHROMS),
        holdout=expand(f"{OUT}/holdout/chr{{chrom}}.tsv", chrom=CHROMS),
        match=expand(f"{OUT}/match/chr{{chrom}}.json", chrom=CHROMS),
        stats=f"{OUT}/clean/clean_stats.json",
    output:
        f"{OUT}/imputation_report.md",
    shell:
        """
        python scripts/imputation_report.py --out {output} --clean-stats {input.stats} \
            --holdout {input.holdout} --match {input.match} --bcf {input.bcfs}
        """


# ---- 3. Add HGDP and run the PCA ----

rule metadata:
    output:
        kg="reference/kg_people.txt",
        hgdp="reference/hgdp_people.tsv",
        ld="reference/high_ld_regions.b38.txt",
    params:
        kg=config["kg_people_url"],
        hgdp=config["hgdp_people_url"],
        ld=config["high_ld_url"],
    shell:
        """
        curl -fsSL --retry 5 --retry-all-errors -o {output.kg} {params.kg:q}
        curl -fsSL --retry 5 --retry-all-errors -o {output.hgdp} {params.hgdp:q}
        curl -fsSL --retry 5 --retry-all-errors -o {output.ld} {params.ld:q}
        """


# Reads one chromosome of the 6.3 GB HGDP file over the network and keeps only the typed SNPs.
rule hgdp_sites:
    input:
        kg=f"{OUT}/kg_sites/chr{{chrom}}.bcf",
    output:
        bcf=f"{OUT}/hgdp_sites/chr{{chrom}}.bcf",
        csi=f"{OUT}/hgdp_sites/chr{{chrom}}.bcf.csi",
    params:
        url=config["hgdp_url"],
    retries: 4
    resources:
        # Wait before each new try: 1, 2, 4, then 8 minutes. The connection may be down for a while.
        wait_s=lambda wildcards, attempt: 0 if attempt == 1 else 30 * 2 ** (attempt - 1),
    shell:
        """
        sleep {resources.wait_s}
        bcftools query -f '%CHROM\\t%POS\\n' {input.kg} | uniq > {output.bcf}.sites
        out=$(realpath -m {output.bcf})
        # bcftools saves the file's index in the current folder, so work in reference/.
        ( cd reference && bcftools view -r chr{wildcards.chrom} -T "$out.sites" \
            -M2 -v snps -Ob -o "$out" {params.url:q} )
        bcftools index -f {output.bcf}
        # About 98% of the SNPs should be there. Far fewer means the connection dropped.
        want=$(wc -l < {output.bcf}.sites)
        got=$(bcftools index -n {output.bcf})
        rm {output.bcf}.sites
        [ $((got * 10)) -ge $((want * 9)) ] || {{ echo "Only $got of $want SNPs read" >&2; exit 1; }}
        """


# Keep SNPs with the same position and alleles in all three: 1000 Genomes, HGDP and you.
rule merge:
    input:
        kg=f"{OUT}/kg_sites/chr{{chrom}}.bcf",
        hgdp=f"{OUT}/hgdp_sites/chr{{chrom}}.bcf",
        you=f"{OUT}/typed/chr{{chrom}}.vcf.gz",
    output:
        bcf=f"{OUT}/merged/chr{{chrom}}.bcf",
        csi=f"{OUT}/merged/chr{{chrom}}.bcf.csi",
        dir=temp(directory(f"{OUT}/merged/tmp{{chrom}}")),
    shell:
        """
        bcftools isec -c none -n=3 -Ob -p {output.dir} {input.kg} {input.hgdp} {input.you}
        bcftools merge -m none -Ou {output.dir}/0000.bcf {output.dir}/0001.bcf {output.dir}/0002.bcf |
            bcftools annotate -x INFO,ID,^FORMAT/GT -Ob -o {output.bcf}
        bcftools index -f {output.bcf}
        """


rule pca:
    input:
        bcfs=expand(f"{OUT}/merged/chr{{chrom}}.bcf", chrom=AUTOSOMES),
        kg="reference/kg_people.txt",
        hgdp="reference/hgdp_people.tsv",
        ld="reference/high_ld_regions.b38.txt",
    output:
        f"{OUT}/pca/pca_report.md",
    params:
        out=f"{OUT}/pca",
        scratch=SCRATCH,
        memory=config["plink_memory_mb"],
    threads: 4
    resources:
        big_job=1,
    shell:
        """
        python scripts/pca.py --out {params.out} --scratch {params.scratch:q} --memory {params.memory} \
            --threads {threads} --kg-people {input.kg} --hgdp-people {input.hgdp} \
            --high-ld {input.ld} --bcf {input.bcfs}
        """


# ---- 4. Local and global ancestry with FLARE ----

rule flare:
    output:
        "reference/flare.jar",
    params:
        commit=config["flare_commit"],
    shell:
        """
        rm -rf reference/flare_src && mkdir -p reference/flare_src
        curl -fsSL --retry 5 https://codeload.github.com/browning-lab/flare/tar.gz/{params.commit} |
            tar -xz --strip-components=1 -C reference/flare_src
        javac -nowarn -cp reference/flare_src/src reference/flare_src/src/admix/AdmixMain.java
        jar cfe {output} admix/AdmixMain -C reference/flare_src/src .
        rm -rf reference/flare_src
        """


rule local_ancestry:
    input:
        jar="reference/flare.jar",
        merged=expand(f"{OUT}/merged/chr{{chrom}}.bcf", chrom=AUTOSOMES),
        imputed=expand(f"{OUT}/imputed/chr{{chrom}}.bcf", chrom=AUTOSOMES),
        maps=expand("reference/maps/chr{chrom}.b38.gmap.gz", chrom=AUTOSOMES),
        kg="reference/kg_people.txt",
        hgdp="reference/hgdp_people.tsv",
    output:
        report=f"{OUT}/local_ancestry/local_ancestry_report.md",
        shares=f"{OUT}/local_ancestry/global_ancestry.tsv",
    params:
        out=f"{OUT}/local_ancestry",
        scratch=SCRATCH,
        memory=config["flare_memory"],
        groups=json.dumps(config["ancestry_groups"]),
        exclude=" ".join(config["ancestry_exclude"] + config["exclude_people"]),
        cutoff=config["ancestry_min_probability"],
    threads: 2
    resources:
        big_job=1,
    shell:
        """
        python scripts/local_ancestry.py --out {params.out:q} --scratch {params.scratch:q} \
            --jar {input.jar} --memory {params.memory} --threads {threads} \
            --groups {params.groups:q} --cutoff {params.cutoff} --exclude {params.exclude} \
            --kg-people {input.kg} --hgdp-people {input.hgdp} \
            --merged {input.merged} --imputed {input.imputed} --maps {input.maps}
        """


# ---- 5. Ancestry models with qpAdm ----

rule qpadm:
    input:
        merged=expand(f"{OUT}/merged/chr{{chrom}}.bcf", chrom=AUTOSOMES),
        shares=f"{OUT}/local_ancestry/global_ancestry.tsv",
        kg="reference/kg_people.txt",
        hgdp="reference/hgdp_people.tsv",
    output:
        report=f"{OUT}/qpadm/qpadm_report.md",
    params:
        out=f"{OUT}/qpadm",
        scratch=SCRATCH,
        memory=config["plink_memory_mb"],
        sources=json.dumps(config["qpadm_sources"]),
        right=" ".join(config["qpadm_right"]),
        exclude=" ".join(config["ancestry_exclude"] + config["exclude_people"]),
        min_p=config["qpadm_min_p"],
    threads: 2
    resources:
        big_job=1,
    shell:
        """
        python scripts/qpadm.py --out {params.out:q} --scratch {params.scratch:q} \
            --memory {params.memory} --threads {threads} \
            --sources {params.sources:q} --right {params.right} --exclude {params.exclude} \
            --min-p {params.min_p} --global-ancestry {input.shares} \
            --kg-people {input.kg} --hgdp-people {input.hgdp} --bcf {input.merged}
        """


# ---- 6. Runs of homozygosity ----

rule roh:
    input:
        merged=expand(f"{OUT}/merged/chr{{chrom}}.bcf", chrom=AUTOSOMES),
        kg="reference/kg_people.txt",
        hgdp="reference/hgdp_people.tsv",
    output:
        report=f"{OUT}/roh/roh_report.md",
    params:
        out=f"{OUT}/roh",
        scratch=SCRATCH,
        memory=config["plink_memory_mb"],
    threads: 2
    resources:
        big_job=1,
    shell:
        """
        python scripts/roh.py --out {params.out:q} --scratch {params.scratch:q} \
            --memory {params.memory} --threads {threads} \
            --kg-people {input.kg} --hgdp-people {input.hgdp} --bcf {input.merged}
        """
