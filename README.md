# consumer-genome-ancestry

Compare your consumer DNA file with public genomes from around the world, on your own computer.

It reads a raw file from MyHeritage, Genera, 23andMe or AncestryDNA, fills in untyped variants (imputation), then compares you with 1000 Genomes and HGDP people in four ways:

- **PCA:** where you fall among people from around the world
- **Local and global ancestry:** a painting of your chromosomes, added up into genome-wide proportions
- **qpAdm:** the most likely mixture of reference populations that explains your genome
- **ROH:** long stretches where your two copies are the same

**Nothing is uploaded.** Only public files are downloaded.

Two optional commands run after it. [Haplotype sharing](#haplotype-sharing-with-present-day-groups) compares your ancestry in more detail, with 35 present-day groups. The health report compares your variants with disease and drug databases and writes a PDF.

> **⚠️ The optional health report contains very sensitive information.** It can show signs of a higher risk of cancer, heart disease, Alzheimer's and other serious diseases, for you and for your relatives. `run.sh` does not make it. Read [Health report](#health-report-very-sensitive-information) before you run `run_annotation.sh`.

> **Not a medical test.** Do not use the results for health decisions. Imputed variants rarer than 1% are often wrong.

## What you need

- Linux, 7 GB of RAM or more, about 15 GB of free disk, and [conda](https://conda-forge.org/download/)
- A raw file on build 37 (GRCh37), which is what these companies provide. The tool checks this with well-known SNPs, and stops if the build or the strand is wrong
- A file with about 600,000 SNPs. Older files with far fewer, such as Genera's early ones with about 65,000, will run with a warning, but do not rely on their imputed variants. In a test on two chromosomes of a public person, cutting the file to a tenth of its SNPs left few common variants with a confident imputed genotype
- Time: about 39 GB is downloaded in total, one chromosome at a time (see [Make it faster](#make-it-faster)). The full run of a MyHeritage file took 10 hours 37 minutes on a laptop with 7 GB of RAM.

## Try it on a public person first

```bash
conda env create -f environment.yml
conda activate consumer-genome-ancestry
bash run.sh --example
```

This downloads chromosome 22 of HG00742, a Puerto Rican person from the 1000 Genomes Project, from the project's public server. The repository itself holds nobody's genotypes. The download is about 0.6 GB in all. Results go to `results_example/`. One chromosome is not enough for good results: the PCA report shows `CHECK` for the number of SNPs, the ancestry shares describe chromosome 22 only, and qpAdm is skipped.

## Run it on your file

```bash
bash run.sh path/to/your_file.csv
```

A `.csv.gz` file, such as Genera's, can be used as it is. Unzip a `.zip` first. Close your browser and other large programs. If it stops, run the same command again: finished steps are skipped.

| In `results/` | Contents |
| --- | --- |
| `imputation_report.md` | Read this first: checks on your file, and accuracy measured on your own hidden SNPs |
| `pca/pca_report.md`, `pca/pca.png` | Your position among reference people, and the closest populations |
| `local_ancestry/local_ancestry_report.md`, `painting.png` | Which stretches of each chromosome are most similar to which group, with ranges |
| `local_ancestry/global_ancestry.tsv`, `.png` | Your genome-wide proportions, and those of each chromosome |
| `qpadm/qpadm_report.md`, `models.tsv` | The most likely ancestry model, the models it cannot be told apart from, and every model tried |
| `roh/roh_report.md`, `roh.png` | Long stretches where your two copies are the same, compared with other populations |
| `imputed/chr*.bcf` | Your phased and imputed genotypes on GRCh38, with probabilities (`GP`) |
| `merged/chr*.bcf` | Everyone and you at the shared SNPs, for further analysis |

If you use one folder for several people, move `results/` away between runs.

## Health report: very sensitive information

**⚠️ Stop and think before you run this.** The report may contain some of the most sensitive information there is about you:

- **Serious diseases.** It covers genes for inherited cancer (such as BRCA1 and BRCA2), heart disease, Alzheimer's (APOE), Parkinson's and other conditions, some without a cure. It also shows diseases that you could pass on to children, and how you may respond to some drugs.
- **You cannot forget what you read.** Decide first if you want to know, and talk to someone if you are not sure. The genes with the most serious news are in the last chapter of the PDF, after a page that tells you to stop.
- **It is about your family too.** Your parents, brothers, sisters and children share many of these variants, and they may not want to know. Never run it on another person's file without their consent.
- **It can be wrong.** Consumer chips often misread rare variants, and they miss most of the harmful ones. A bad finding may be an error, and an empty list does not mean low risk. This is not a diagnosis. Ask a doctor or a genetic counsellor for a clinical test before you act on anything, and never change a drug because of it.
- **Keep it private.** Do not publish it, commit it, send it by email or chat, or keep it in a folder that syncs to a cloud. It cannot be made anonymous, and in some countries insurers may use such results.

If you still want it, run this after `run.sh` has finished:

```bash
conda env create -f environment_annotation.yml
conda activate consumer-genome-annotation
bash run_annotation.sh                 # or: bash run_annotation.sh --example
```

It downloads about 1.5 GB of public databases. Nothing of yours is uploaded.
The example person has only chromosome 22, so most of that report is empty.

| In `results/annotation/` | Contents |
| --- | --- |
| `PRIVATE_health_report.pdf` | **Very sensitive.** Everything below in one PDF, with a warning on every page. The longest tables are shortened |
| `health/` | **Very sensitive.** The full tables: ClinVar, drugs, changed proteins and GWAS associations. The files that begin with `sensitive_` hold the genes of the last chapter |
| `calls/` | **Very sensitive.** All your annotated variants |
| `annotation_report.md` | Counts and some everyday traits, without health findings |
| `lineage_report.md` | Your maternal and paternal lines |

Checks on public genomes: five disease variants planted in one person were all found. For 12 men, the paternal line was always the true one or an ancestor of it, and the main maternal branch was right in all 12. For drugs, in 4 people every gene with a single answer was right except one, CYP3A4 in one person, which looked normal but was not. The chip does not read copy-number changes, repeat expansions such as Huntington's, HLA types or the drug gene CYP2D6.

The list of genes for the last chapter is `sensitive_genes` in `config.yaml`.

## Haplotype sharing with present-day groups

The other analyses use broad groups, such as Europe. This one asks which present-day populations inside each region your DNA resembles most. It compares haplotypes, which are combinations of neighboring variants inherited together, and they hold more detail than single variants. ChromoPainter describes each stretch of your chromosomes as a copy of the most similar stretch among 1,598 public people from 72 populations, joined into 35 groups. SOURCEFIND then looks for the mixture of groups that copies in the same way as you.

Run it after `run.sh` has finished:

```bash
conda env create -f environment_haplotypes.yml
conda activate consumer-genome-haplotypes
bash run_haplotypes.sh
```

It uses the public genomes that `run.sh` has already prepared, so it only downloads two small programs. It needs no more memory than `run.sh`: on a laptop with 7 GB the painting peaked at 1.7 GB on chromosome 1 and 2, and Beagle at 1.0 GB. A full run of the 22 chromosomes took about five hours there, nine tenths of it spent filling gaps in the public genomes, so let it run overnight. If it stops, run the same command again. There is no `--example`, because one chromosome is not enough.

| In `results/haplotypes/` | Contents |
| --- | --- |
| `haplotype_report.md` | Shares by region, the closest group in each region, and all groups |
| `shares.tsv` | The share of each group, with its standard error |
| `painted/chr*.txt` | How much you copy from each public person, in cM |
| `snps.txt` | How many SNPs of the painted reference your file has |

**Groups found in the data instead of population labels.** `bash run_haplotypes.sh --clusters` writes a second report, `haplotype_clusters_report.md`, beside the first. It uses the same painting, so it adds only a few minutes. The 1,598 public people were clustered by fineSTRUCTURE from their copying patterns alone, with no population labels; that gives 164 clusters, which are what the second report compares you with. Clusters follow the populations closely but split some of them, so the report is finer and noisier: read its regional shares, and treat a single cluster's share with care. The 35 clusters that hold one person can be copied from but cannot be sources of the mixture.

**Which files work.** Painting the public people against each other took days of computing, so it was done once, and `haplotypes/` holds the average result of each group. It has no genotypes. That work used the 554,760 SNPs of a MyHeritage file (Illumina GSA chip) that are also in 1000 Genomes and HGDP. Your file must have at least 90% of them, and the command stops if it does not. Files from Illumina GSA chips carry nearly all of them: MyHeritage, Genera and 23andMe v5. Older chips do not: a 23andMe v4 file carries 24% of them and an AncestryDNA v2 file 33%, because those are OmniExpress-era chips.

A sparse file is not simply noisier. The main pipeline fills in what your chip did not read, so everything missing is Beagle's reconstruction from the same public people who are also the painting donors. To see what that does, 40 public genomes were cut down to the 23andMe v4 and AncestryDNA v2 marker sets, imputed back and painted again. Their regional shares moved by 3 points on average and by up to 11 points in one person; European genomes gained up to 7.5% invented Asian and 3.7% African ancestry; and the closest European group changed for most of the Spaniards. Shares within a region moved much more than the regional totals. Rephasing the same genomes without cutting them moved the shares by 0.6 points, so this is the chip and not the method.

That is why the older chips have painted references of their own, in `haplotypes/chips/`. Painting a sparse genome against a reference painted at the same density keeps the answer: in a test where 664 of the reference people were painted again with only each chip's SNPs, the closest group in each region stayed the same for 270 of 275 Europeans, 179 of 179 Africans and 50 of 50 Indigenous Americans, and the regional shares moved by 0.3 points instead of 3.1. What breaks the result is not the thin chip but filling its gaps against a denser reference.

The tables for the older chips are `haplotypes/chips/23andme_v4/` (131,545 SNPs) and `haplotypes/chips/ancestrydna_v2/` (182,654 SNPs). Checked on the 504 reference people of that test, each table finds the right closest group as often as the full-density one does: in Europe 246 and 244 of 275 against 243, in Africa 170 of 179 for all three, and in the Indigenous Americas 49 of 50 for all three. `scripts/haplotype_tables.py` is what turns a painting of the reference people into such a table.

`run_haplotypes.sh` works out which table your file fits and says which one it uses; the default table, with the most SNPs, is used whenever your file carries 90% of it. `bash run_haplotypes.sh --sparse` runs anyway when no table fits, and marks the report as rough.

**How to read it.**

- The groups are present-day people who stand in for your real ancestors. A close group is not a place where your ancestors lived.
- Some populations are missing from the public data. There are no Portuguese, no Angolans or Congolese, and no Indigenous peoples of eastern Brazil. Their share goes to similar groups, and nothing in the report can warn you about it. In a test, we removed the Spanish group and made up people with Spanish ancestry. That ancestry was then given to French (48%), Tuscan (16%), Basque (10%) and other groups.
- Trust the regions most, then the closest group in each region. The table of all groups is unstable between neighbors such as Spain and France. In 11 of 95 Spaniards, the French were closer than the other Spaniards.
- We tested the method on 159 public people who were left out of the reference. The group with the largest share was the right one in 151 of them. In 40 simulated people with African, European and Indigenous American ancestry, the shares of the three regions were wrong by less than half a point on average, and the closest group was always right. Those people had perfect phasing, and their ancestors came from the reference populations. Real people will do worse.

ChromoPainter and SOURCEFIND are free for non-commercial use only (CC BY-NC-ND 4.0). They are not part of this repository. The command downloads them from their authors and does not change them.

## Choose the ancestry groups

By default your chromosomes are painted with three groups: Africa, Europe and Indigenous Americas. That suits many people from Latin America. If your family history is different, edit `ancestry_groups` in `config.yaml`, delete `results/local_ancestry/`, and run again. Ancestry from outside your groups is not reported as missing. It is forced into the nearest group.

Similar groups, such as Europe and the Middle East, are hard to tell apart, so expect wide ranges.

qpAdm has its own list, `qpadm_sources`, with more groups and several populations in each. It can test for ancestry that the painting cannot show, such as Middle Eastern. After a change, delete `results/qpadm/` and run again.

## Make it faster

**More cores.** It uses 2 by default. To use more, change two things: `beagle_threads` in `config.yaml`, and `CORES` when you start it. For example, with `beagle_threads: 8`:

```bash
CORES=8 bash run.sh path/to/your_file.csv
```

More threads need more memory, so raise `beagle_memory` too. With 16 GB of RAM or more, 4 threads, `6g` and a `beagle_window_cm` of 20 work well.

**A slow download.** The 1000 Genomes server can be slow on each connection. `parallel_downloads: 4` in `config.yaml` fetches four chromosomes at the same time, ahead of the imputation. It can then take about 35 GB more disk space, because the files wait there until they are used.

**Damaged downloads.** Every file is checked. If one arrives damaged, only its damaged blocks are downloaded again.

## If it runs out of memory

`Killed` or `OutOfMemoryError` means RAM, not disk. Lower `beagle_window_cm` in `config.yaml` (minimum 5), or add swap space. Only one chromosome is imputed at a time.

## Reading the results honestly

- The PCA shows genetic similarity to the people who were sampled. It is not an ancestry percentage or an identity.
- The reference has no admixed Brazilian population, and few Indigenous American people. Someone from an unsampled population will still get a "closest" one.
- A mixture can look like something else. In the example, the Puerto Rican person's closest population is Palestinian, just ahead of Puerto Rican. That comes from mixed ancestry and too few SNPs, not from a family link.
- In a test on 12 simulated people of African, European and Indigenous American ancestry (chromosome 22 only), 98 to 99% of confidently painted stretches were right. The tool left 24% of European, 12% of Indigenous American and 5% of African stretches as uncertain. The true share was inside the reported range, give or take one point, in 30 of 36 cases, so treat the range as a guide and not a guarantee. Real people whose ancestors come from unsampled populations will do worse.
- Simulated people have few phasing errors, so the repair of mixed-up copies was tested on 8 Puerto Rican and Colombian children whose parents are also in the data (chromosomes 17 and 19 to 22). Places where the copies traded groups within 0.5 Mb fell from 53 to 2 (1 with the true phase), and the shares stayed within 1.5 points of those from the true phase.
- qpAdm was tested on 60 other simulated people, over the whole genome. A model fitted in 56 of them. The top model had the right groups in 45 of those 56, and the right groups were among the models it could not be told apart from in 55. In 40 of the 56, every share was within 2 points of the truth. The large errors, up to 34 points, came from mixing up similar groups, so look at the lowest and highest share and not only at the top model.
- A qpAdm model that fits is possible, not proven. If none fits, some of your ancestry is probably not in the reference.
- In the chromosome 22 test, all 12 planted ROH of 2, 4 and 8 Mb were found.
- ROH can say something about how your parents are related. Think of them before you share it.
- The accuracy table hides 5% of your SNPs and checks how well they are recovered. Variants that are not on any chip do somewhat worse.

## Privacy

`results/` contains your genotypes, and so does your raw file. `results/annotation/` also contains health findings. Your DNA also says things about your relatives. Keep both out of public repositories and synced folders. `.gitignore` covers the usual places, but check `git status` before every commit.

## How it works

1. Check the build and the strand with up to 10,000 SNPs that are on common chips, clean the file, drop conflicting calls, and lift positions from GRCh37 to GRCh38.
2. For each chromosome, phase and impute with Beagle 5.4, using the 1000 Genomes 30x panel (3,202 people). A second run with hidden SNPs measures accuracy.
3. Add HGDP (929 people), filter and prune SNPs, build the PCA from unrelated reference people, and project you onto it.
4. Paint your phased chromosomes with FLARE 0.6.1, using the groups in `config.yaml`. FLARE runs twice, and copies that phasing mixed up are exchanged back after each run. FLARE is downloaded as source code and compiled once.
5. Fit every model with at most one population per group with the qpAdm method (block jackknife over 5 Mb, fixed outgroups). Among models with p ≥ 0.05 and shares between 0 and 100%, prefer the lowest chi-square plus 3.84 per source. The fit is in `scripts/f4fit.py`. The chosen model is run again with the original qpAdm from ADMIXTOOLS 7.0.2 as a check, with a very small `diagplus` and with the default one. With the small one, both programs agreed closely on six test models. The default often gives much lower p-values with three or more sources.
6. Find ROH of 1.5 Mb or more with PLINK 1.9, in you and in every reference person.
7. Only if you run `run_annotation.sh`: find gene effects with bcftools csq (GENCODE 39), and match your variants to ClinVar, the GWAS Catalog and PharmCAT. Imputed variants are used only above 5% frequency and with a probability of 0.95 or more. The lines come from Haplogrep 3 and Yleaf.

8. Only if you run `run_haplotypes.sh`: fill the missing HGDP genotypes with Beagle, paint your two copies with ChromoPainter, using parameters estimated from the reference people, and add up the copied length by group. SOURCEFIND estimates the shares, and leaving out one chromosome at a time gives their ranges. The closest group in each region comes from a separate least-squares fit in `scripts/haplotype_report.py`. With `--clusters`, the same painting is added up over the fineSTRUCTURE clusters in `haplotypes/clusters/` instead of the 35 groups, and the report is written again from those.

Settings are in `config.yaml`, steps in `Snakefile`, `annotation.smk` and `haplotypes.smk`, code in `scripts/`. Fast tests: `python -m unittest discover tests`.

## Limits of this version

- The 23andMe and AncestryDNA readers have only been tested on made-up files in those formats. The Genera reader has read one real Genera file correctly.
- The whole tool has been run on two real consumer files. One was from MyHeritage, and its results matched a separate run of the same methods. The other was Gustavo Medina Tavares's file from Genera, run with the first version of the tool after adding the build to the top of the file.
- qpAdm was tested with 1000 Genomes chip data and HGDP, without the GWD population, and has run on only two real consumer files.
- The haplotype command has been run from start to end on two chromosomes of a public person. The same method has been run on one real MyHeritage file, with separate scripts. No other company's file has been tried.
- The two rows in the painting are not your mother's and father's copies. Phasing sometimes mixes the copies up. The tool exchanges them back where they trade groups at almost the same place, but it can't see mix-ups where both copies have the same group. Don't use the length of the stretches to date when groups mixed.
- The shared ends of the X chromosome are not imputed.

## Data and credits

1000 Genomes 30x panel (Byrska-Bishop et al. 2022), HGDP (Bergström et al. 2020), the lists of SNPs on Illumina's GSA and OmniExpress chips, Beagle (Browning et al. 2018, 2021), FLARE (Browning et al. 2023), genetic maps from SHAPEIT4, qpAdm (Haak et al. 2015) and ADMIXTOOLS (Patterson et al. 2012), PLINK 1.9 and 2, bcftools and Snakemake. For the annotation: GENCODE, ClinVar, the GWAS Catalog, PharmCAT, Haplogrep 3 and Yleaf. For the haplotype sharing: ChromoPainter and fineSTRUCTURE (Lawson et al. 2012) and SOURCEFIND (Chacón-Duque et al. 2018). Please cite them if you use the results.

Thanks to Gustavo Medina Tavares, who described the Genera format, tested it, and suggested the build check, the repair of damaged downloads and the parallel downloads.

Claude, an AI model made by Anthropic, helped write this code.

Code licence: MIT.
