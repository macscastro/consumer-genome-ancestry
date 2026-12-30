"""Optional: compare your haplotypes with present-day groups (ChromoPainter and SOURCEFIND).

Run it with run_haplotypes.sh, after run.sh has finished.
"""
import os

configfile: "config.yaml"

RESULTS = config["out_dir"]
SCRATCH = os.path.expanduser(config["scratch_dir"])
OUT = f"{RESULTS}/haplotypes"
TOOLS = "reference/haplotype_tools"
AUTOSOMES = [str(c) for c in config["chromosomes"] if str(c) != "X"]


wildcard_constraints:
    chrom=r"\d+",


# run_haplotypes.sh --clusters also compares you with the clusters fineSTRUCTURE found in the same people.
CLUSTERS = str(config.get("clusters", "")).lower() in ("1", "true", "yes")


rule all:
    input:
        [f"{OUT}/haplotype_report.md"] + ([f"{OUT}/haplotype_clusters_report.md"] if CLUSTERS else []),


# Both programs may be used but not changed or sold (CC BY-NC-ND), so they are downloaded and not included here.
rule programs:
    output:
        painter=f"{TOOLS}/ChromoPainterv2",
        sourcefind=f"{TOOLS}/sourcefindv2.R",
    params:
        painter=config["chromopainter_commit"],
        sourcefind=config["sourcefind_commit"],
        site="https://raw.githubusercontent.com/hellenthal-group-UCL",
    shell:
        """
        curl -fsSL --retry 5 -o {output.painter}.c {params.site}/ChromoPainterV2/{params.painter}/ChromoPainterv2.c
        curl -fsSL --retry 5 -o {output.sourcefind} {params.site}/sourcefindv2/{params.sourcefind}/sourcefindv2.R
        env="$(dirname "$(dirname "$(command -v python)")")"
        # The code is older than today's compilers, which refuse it without these options.
        "$env"/bin/x86_64-conda-linux-gnu-gcc -O3 -std=gnu11 -w -Wno-incompatible-pointer-types \
            -Wno-implicit-function-declaration -Wno-int-conversion -I"$env/include" -L"$env/lib" -Wl,-rpath,"$env/lib" \
            -o {output.painter} {output.painter}.c -lm -lz
        """


# The reference was painted once, with one set of SNPs. Your file must have nearly all of them.
rule check_snps:
    input:
        kg=expand(f"{RESULTS}/kg_sites/chr{{chrom}}.bcf", chrom=AUTOSOMES),
        snps="haplotypes/snps.b38.tsv.gz",
    output:
        f"{OUT}/snps.txt",
    params:
        chroms=" ".join(f"chr{c}" for c in AUTOSOMES),
        least=config["haplotype_min_snps"],
    shell:
        """
        for f in {input.kg}; do bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' "$f"; done > {output}.yours
        gzip -dc {input.snps} | awk -v chroms="{params.chroms}" -v least={params.least} '
            BEGIN {{split(chroms, c, " "); for (i in c) use[c[i]] = 1}}
            NR == FNR {{have[$0] = 1; next}}
            $1 in use {{n++; if ($0 in have) k++}}
            END {{
                printf "%d of the %d SNPs of the painted reference are in your file (%.1f%%)\\n", k, n, 100 * k / n
                if (k < least * n) exit 1
            }}' {output}.yours - > {output}.part || {{
                cat {output}.part >&2
                echo "That is too few. Your chip types a different set of SNPs from the one the reference was" >&2
                echo "painted with, so the painting would rest almost entirely on imputed genotypes, which moves" >&2
                echo "the shares by several points. Files from Illumina GSA chips (MyHeritage, Genera, 23andMe v5)" >&2
                echo "carry nearly all of them. To run anyway and get a report marked as rough, add --sparse." >&2
                echo "See README.md." >&2
                rm {output}.yours; exit 1; }}
        rm {output}.yours
        mv {output}.part {output}
        """


rule paint:
    input:
        f"{OUT}/snps.txt",
        painter=f"{TOOLS}/ChromoPainterv2",
        kg=f"{RESULTS}/kg_sites/chr{{chrom}}.bcf",
        hgdp=f"{RESULTS}/hgdp_sites/chr{{chrom}}.bcf",
        you=f"{RESULTS}/imputed/chr{{chrom}}.bcf",
        gmap="reference/maps/chr{chrom}.b38.gmap.gz",
    output:
        f"{OUT}/painted/chr{{chrom}}.txt",
    params:
        scratch=SCRATCH,
        memory=config["beagle_memory"],
        switch_rate=config["chromopainter_switch_rate"],
        mutation_rate=config["chromopainter_mutation_rate"],
    threads: config["beagle_threads"]
    resources:
        big_job=1,
    shell:
        """
        bash scripts/haplotype_chrom.sh chr{wildcards.chrom} {input.kg} {input.hgdp} {input.you} {input.gmap} \
            {input.painter} {output} {params.scratch:q} {params.memory} {threads} \
            {params.switch_rate} {params.mutation_rate}
        """


rule report:
    input:
        painted=expand(f"{OUT}/painted/chr{{chrom}}.txt", chrom=AUTOSOMES),
        sourcefind=f"{TOOLS}/sourcefindv2.R",
        snps=f"{OUT}/snps.txt",
        profiles="haplotypes/profiles.npz",
        people="haplotypes/people.tsv",
        groups="haplotypes/groups.tsv",
    output:
        f"{OUT}/haplotype_report.md",
    params:
        scratch=SCRATCH,
        chroms=" ".join(AUTOSOMES),
    threads: 2
    shell:
        """
        python scripts/haplotype_report.py --profiles {input.profiles} --people {input.people} --groups {input.groups} \
            --sourcefind {input.sourcefind} --scratch {params.scratch:q} --out {output} --threads {threads} \
            --painted {input.painted} --chroms {params.chroms} --snps {input.snps}
        """


# The same painting, read against the clusters fineSTRUCTURE found among the reference people instead of
# against their population labels. Nothing is painted again: the lengths are added up by cluster.
rule cluster_report:
    input:
        painted=expand(f"{OUT}/painted/chr{{chrom}}.txt", chrom=AUTOSOMES),
        sourcefind=f"{TOOLS}/sourcefindv2.R",
        snps=f"{OUT}/snps.txt",
        profiles="haplotypes/clusters/profiles.npz",
        people="haplotypes/clusters/people.tsv",
        groups="haplotypes/clusters/groups.tsv",
    output:
        f"{OUT}/haplotype_clusters_report.md",
    params:
        scratch=SCRATCH,
        chroms=" ".join(AUTOSOMES),
    threads: 2
    shell:
        """
        python scripts/haplotype_report.py --profiles {input.profiles} --people {input.people} --groups {input.groups} \
            --sourcefind {input.sourcefind} --scratch {params.scratch:q}/clusters --out {output} --threads {threads} \
            --painted {input.painted} --chroms {params.chroms} --snps {input.snps} --kind cluster
        """
