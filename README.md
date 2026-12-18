# Duplex Sequencing Pipeline

A [Nextflow](https://www.nextflow.io) pipeline for processing duplex
sequencing data (e.g.
[NanoSeq](https://www.nature.com/articles/s41586-021-03477-4)) to produce
duplex consensus reads, variant calls, and QC metrics. The workflow follows the
IDT recommended approach for [processing sequence data with unique molecular
identifiers](https://plone.bcgsc.ca/services/solseq/duplex-umi-documents/idt_analysisguideline_varcall-umis-dupseqadapters/).

This is the Nextflow rewrite of the pipeline (release 0.2.1). It runs the same analysis as the original
[Snakemake version](#legacy-snakemake-version) (release 0.1.0) with containers or conda. On the test data both give the
same alignments, and the remaining differences were traced to tool versions, mainly fgbio 3 against fgbio 1.4.0: see
[`tests/parity`](tests/parity/README.md) and the [changelog](CHANGELOG.md).

## What it does

1. **Reference:** a samtools index, a sequence dictionary and a bwa index are built unless you supply them. A gzipped FASTA is
   decompressed first.
2. **UMIs and alignment:** the FASTQ files become an unmapped BAM, the UMIs are extracted with fgbio (`--read_structure`) and
   optionally corrected against a list of known UMIs (`--umis`), and the reads are aligned with bwa mem and merged back.
3. **Duplex consensus:** reads are grouped by UMI, duplex consensus reads are called, realigned and filtered (fgbio).
4. **Variants:** overlapping read pairs of the filtered consensus reads are clipped (fgbio ClipBam) and variants are called
   with bcftools mpileup and `bin/filter_pileup.py`, which counts and reports the alleles as the naive variant caller (nvc)
   of release 0.1.0 does (`--variant_caller nvc` runs nvc itself). With `--target_bed` only the target regions are called.
5. **QC:** FastQC, FastQ Screen (when a database is given), Picard MarkDuplicates (per duplex molecule), samtools stats and
   flagstat, Qualimap (`--run_qualimap`), the coverage of the duplex reads (mosdepth, on the clipped consensus BAM) and the
   duplex metrics of
   [calc-duplex-metrics](https://github.com/WEHIGenomicsRnD/calculate-duplex-metrics), all in a single MultiQC report that
   includes the duplex metrics (via the [duplex-multiqc](https://github.com/WEHIGenomicsRnD/duplex-multiqc) plugin).
6. **Duplex error rate** (with `--negative_space_bed`): the per-base error rate of the duplex consensus reads over positions
   known to be reference, broken down by the read and base features that explain where errors occur, and how strongly the
   errors recur at the same positions within and across samples, with an excludelist of the recurrent positions (see below).

## Running

```bash
# check the installation on the small test data set
nextflow run . -profile test,docker --outdir results

# run on your data
nextflow run . -profile docker --input samplesheet.csv --fasta genome.fasta --outdir results
```

You need Nextflow 25.10 or later and a container engine: use the profile `docker`, `singularity` or `apptainer` (`wave`
builds containers on demand). The `conda` and `mamba` profiles cannot run the duplex metrics, because
calc-duplex-metrics is not on conda and only comes as a container
(`ghcr.io/wehigenomicsrnd/calculate-duplex-metrics`). Run `nextflow run . --help` for all parameters.

The samplesheet is a CSV with the columns below. Leave a cell empty to use the default; do not write `null` or `NA`, which
would be read as a file name. Relative paths are resolved against the folder of the samplesheet.

| Column               | Required | Description                                                                                                                                                         |
| -------------------- | -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`             | yes      | Sample name, without spaces.                                                                                                                                        |
| `fastq_1`            | yes      | FASTQ file of read 1 (`.fastq.gz` or `.fq.gz`).                                                                                                                     |
| `fastq_2`            | yes      | FASTQ file of read 2.                                                                                                                                               |
| `read_structure`     | no       | fgbio read structure of this sample, one per read (e.g. `3M2S146T 3M2S146T`). Default: `--read_structure`.                                                          |
| `umi_file`           | no       | File of known UMIs; the UMIs of this sample are corrected against it. Default: `--umis`, or no correction.                                                          |
| `excludelist_source` | no       | `true` or `false`: whether the sample helps define the duplex error excludelist (see [Recurrence of duplex errors](#recurrence-of-duplex-errors)). Default: `true`. |

```csv
sample,fastq_1,fastq_2
NanoMB1Rep1,NanoMB1Rep1_R1.fastq.gz,NanoMB1Rep1_R2.fastq.gz
```

Read structures and UMI correction are decided per sample, so one run can mix kits. In the example below the first sample is
corrected against `umis.txt` and the second is not corrected and has another read structure:

```csv
sample,fastq_1,fastq_2,read_structure,umi_file
A,A_R1.fastq.gz,A_R2.fastq.gz,3M2S146T 3M2S146T,umis.txt
B,B_R1.fastq.gz,B_R2.fastq.gz,3M2S+T 3M2S+T,
```

A sample is corrected when it has a `umi_file` or, if that cell is empty, when `--umis` is given. An empty cell cannot switch
off a global `--umis`, so for a run in which only some samples are corrected, do not set `--umis` and give the `umi_file` to
those samples.

If a sample was sequenced on several lanes, give every lane its own row with the same sample name and use `--merge_lanes`.
The files of the lanes are then concatenated, in lane order, into one pair of FASTQ files per sample before anything else
runs. The lane is read from the file names, which have to end like `_L001_R1.fastq.gz` and `_L001_R2.fastq.gz` (any lane
number; the bcl2fastq form `_L001_R1_001.fastq.gz` works too):

```csv
sample,fastq_1,fastq_2
NanoMB1Rep1,NanoMB1Rep1_L001_R1.fastq.gz,NanoMB1Rep1_L001_R2.fastq.gz
NanoMB1Rep1,NanoMB1Rep1_L002_R1.fastq.gz,NanoMB1Rep1_L002_R2.fastq.gz
```

Without `--merge_lanes` a sample name on more than one row is an error. With it, the run stops at the start if a lane
cannot be read from a file name, if R1 and R2 of a row are from different lanes, if a lane is listed twice for a sample, or
if the rows of a sample have different read structures or UMI files. A sample on a single row is left as it is. The merged
files are only kept in the work directory.

The main parameters (all in `nextflow_schema.json`):

| Parameter                                                                | Default             | Description                                                                                                                                                                                                                                                                                                                        |
| ------------------------------------------------------------------------ | ------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--merge_lanes`                                                          | `false`             | The rows of a sample in the samplesheet are its lanes: merge them (see above).                                                                                                                                                                                                                                                     |
| `--input`, `--outdir`                                                    |                     | The samplesheet and the output directory (`results`).                                                                                                                                                                                                                                                                              |
| `--fasta`                                                                |                     | Reference genome FASTA (may be gzipped). `--fasta_fai`, `--dict` and `--bwa` take indexes that already exist.                                                                                                                                                                                                                      |
| `--read_structure`                                                       | `3M2S146T 3M2S146T` | fgbio read structure of the two reads. It also sets the read length (`--rlen`) and the bases before the template (`--skips`) of calc-duplex-metrics, each the mean over the two reads, rounded.                                                                                                                                    |
| `--umis`                                                                 |                     | Text file of known UMIs (one per line); UMIs are corrected against it. Without it no correction is done.                                                                                                                                                                                                                           |
| `--target_bed`                                                           |                     | BED file of target regions; adds the on-target rates to the duplex metrics and restricts variant calling to the regions.                                                                                                                                                                                                           |
| `--fastq_screen_db`                                                      |                     | FastQ Screen database folder: the `FastQ_Screen_Genomes` layout of `fastq_screen --get_genomes`, with a `fastq_screen.conf`. FastQ Screen is skipped without it. `tests/scripts/build_fastq_screen_db.sh` builds a small one for tests.                                                                                            |
| `--run_qualimap`                                                         | `false`             | Run Qualimap (resource-intensive).                                                                                                                                                                                                                                                                                                 |
| `--output_read_info`                                                     | `false`             | Write the read info table (`QC/read_info`) and compute the duplex metrics from it instead of from the BAM.                                                                                                                                                                                                                         |
| `--markdup_duplex_umi`                                                   | `true`              | Mark duplicates per duplex molecule (the UMIs `A-B` and `B-A` of the two strands count as one). Turn it off for single-UMI read structures, or to mark per strand as release 0.1.0 does.                                                                                                                                           |
| `--variant_caller`                                                       | `pileup`            | `pileup` (bcftools mpileup and `bin/filter_pileup.py`) or `nvc`, the naive variant caller of release 0.1.0, which is much slower on samples with many off-target reads. Both write the same VCF fields; see [Variant calling](#variant-calling) for the differences.                                                               |
| `--variant_calling_padding`                                              | `10`                | Bases added to both sides of the `--target_bed` regions for variant calling only (the QC uses the regions as they are).                                                                                                                                                                                                            |
| `--negative_space_bed`                                                   |                     | BED file of positions asserted to be reference in every sample; turns on the duplex error rate (see [Duplex error rate](#duplex-error-rate)). `--error_strata_bed` (repeat classes, 4th column), `--error_excludelist_bed` and `--error_germline_vaf` (0.2) refine it.                                                             |
| `--recurrence_min_samples`, `--recurrence_alpha`, `--recurrence_max_vaf` | `2`, `0.01`, `0.05` | The duplex error excludelist: a site-allele needs errors in this many source samples, a recurrence p-value below `--recurrence_alpha` over the number of site-alleles tested, and an alt fraction of at most `--recurrence_max_vaf` in every sample carrying it (see [Recurrence of duplex errors](#recurrence-of-duplex-errors)). |
| `--multiqc_config`, `--multiqc_title`                                    |                     | A MultiQC config that is applied on top of the packaged one, and a report title.                                                                                                                                                                                                                                                   |

The consensus calling and filtering options (`--min_reads`, `--min_base_quality`, ...) and the variant calling options
(`--min_reads2`, `--ploidy`) keep the names and defaults of `config/config.yaml`; `ref` is now `--fasta`, and
`FastqScreen_config` is now `--fastq_screen_db`. varscan is not implemented.

### FastQ Screen database

`--fastq_screen_db` is a folder holding a `fastq_screen.conf` and the bowtie2 indexes it lists. The easiest way to get a
full set is `fastq_screen --get_genomes`, which downloads the genomes and writes the config. To screen against your own
genomes, write the config yourself: the
[example config](https://github.com/StevenWingett/FastQ-Screen/blob/master/fastq_screen.conf.example) from the FastQ Screen
repository shows the `DATABASE` lines. Give the index paths relative to the folder (for example
`DATABASE	Human	FastQ_Screen_Genomes/Human/Homo_sapiens.GRCh38`) or as absolute paths that are visible inside the container. The
config of the folder is the one used, so keep one folder per set of genomes.

### Variant calling

The default caller (`--variant_caller pileup`) runs bcftools mpileup with the counting rules of nvc: every read with a
mapping quality of at least `--min_mapq` and every base quality count, without BAQ, read-pair overlap detection (ClipBam
has clipped the overlaps) or a depth cap. `bin/filter_pileup.py` merges the nucleotide and indel records of each position
and writes the record nvc followed by `bin/filter_vcf.py` writes: the alleles with at least `--min_reads2` reads, REF
extended over the longest deletion, the ALT alleles ordered as nvc orders them, INFO `AC`, `AF` and `DP`, and FORMAT `GT`,
`AC`, `AF`, `NC` and `DP`. On the test reads it gives the positions, REF, GT, nucleotide counts and allele frequencies of
nvc, with these differences:

- N alleles are left out wherever they are. `filter_vcf.py` only removes an ALT allele that is exactly `N`, so after nvc an
  N call next to a deletion (`NT`, ...) stays in ALT, INFO `AC` and `AF`. It also leaves the N values in FORMAT `AC` and
  `AF`, which then no longer match ALT; here they match ALT. The `GT` index is over the ALT alleles that are written (`.`
  when the most supported allele is N).
- An indel is only looked at when at least `--min_reads2` reads have it (mpileup `--min-ireads`), so indels with fewer
  reads are not in `NC`, and an insertion with fewer reads is not in `DP` (nvc counts insertions in `DP`).
- mpileup finds indels by realigning the reads, where nvc takes them from the CIGAR, so in homopolymers reads can be
  counted under a neighbouring indel length. An insertion with N bases is a separate allele in nvc (`CN`, `CNT`, ...),
  while mpileup counts its reads under the matching insertion.
- The `NC` entries are sorted, and the header has `##contig` lines and an INFO `DP` line.

With `--target_bed`, the regions are padded by `--variant_calling_padding` bases (10) on each side for variant calling
only, as an indel is placed on the base before it and one at the start of a region would otherwise be missed. mpileup
only looks at the padded regions, and nvc is given only the reads that overlap them (its run
time grows with the number of separately covered stretches of the genome, so off-target reads such as chimeric read
pairs make it very slow); both then report only positions in the regions.

### Duplex error rate

With `--negative_space_bed`, `DUPLEX_ERRORS` measures the per-base duplex error rate: mismatching duplex consensus bases
over all duplex consensus bases at the positions of the BED file (the negative space), which are asserted to be reference
in every sample. It reads the clipped consensus BAM, so no base is counted twice, with the read filters of variant calling
(`--min_mapq`; duplicates, secondary and QC-failed records left out) and only A/C/G/T calls (FilterConsensusReads has
masked the bases below `--min_base_quality` to N). The counts are broken down by substitution class, read cycle, distance
from the fragment end, family size (`cD`), the depth of the weaker and the stronger strand at the base (`ad`, `bd`), the
agreement of the two strand consensuses (`ac`, `bc`) and, with `--error_strata_bed`, a repeat class.

- **The negative space** is yours to build: for example the high-confidence regions of the sample with its known variants
  removed, SNVs at their position and indels padded (local realignment moves errors around them), and any mosaic or
  low-frequency variants you know of. The BED must be sorted (`sort -k1,1 -k2,2n`) and not overlap (`bedtools merge`).
- A position where the sample's most frequent alt base has at least 2 duplex bases and more than `--error_germline_vaf`
  (0.2) of them is taken as a missed germline variant and left out (it is listed in the sites file). `--error_excludelist_bed`
  leaves out positions you know to be recurrent errors.
- The rate is given three ways: every mismatching base with a Poisson interval (assumes independent errors), each mismatching
  position and alt base once (a rate that a few hotspots do not dominate), and every mismatching base with a block-bootstrap
  interval from resampling 1 kb blocks of the negative space (the headline interval, as errors cluster at recurring
  positions). The headline interval is never narrower than the Poisson one, and with fewer than 30 blocks that have
  duplex bases (a small negative space) it is the Poisson interval; `error_rate_interval` in the summary says which.

The counting is done by [duplex-errors](https://github.com/WEHIGenomicsRnD/duplex-errors), a Rust tool (its own repository and container image) that reads the
BAM once and decodes the per-base tags of each read once, and `bin/duplex_errors_summary.py` computes the rates. The tool
stops on a BAM whose per-base tags are not in SEQ's orientation (made before the fgbio tag fix) or not clipped with SEQ.

### Recurrence of duplex errors

Per-base error rates are usually given with Poisson intervals and used to predict how often a false variant gets two or
more supporting molecules; both assume that errors fall independently across positions. They often do not: the same
wrong base turns up at the same position in several molecules of a sample, and in several samples. With
`--negative_space_bed`, `DUPLEX_RECURRENCE` measures this once every sample's error rate is done, from the scanner's
files only (it does not read the BAMs).

A **site-allele** is a counted position and one wrong base at it; its **support** in a sample is the number of duplex
molecules carrying that base, and its **recurrence** the number of samples in which it has any support.

- **Per sample** (`recurrence_by_sample.tsv` and the MultiQC line plot): the site-alleles with 1, 2, 3 and 4 or more
  supporting molecules against the number expected if errors were independent, given the sample's depth at every
  position and its rate per substitution class. The expectation is given with one rate per reference base and alt (12
  classes) and with one rate per trinucleotide context and alt (96 classes); the difference shows how much of the
  clustering context alone explains. Under independence the ratio is about 1; clustered errors give a ratio below 1 at
  k = 1 and above 1 from k = 2. The rates include the recurrent errors themselves, so the expectations are conservative.
- **Across samples** (two or more samples): every site-allele with support in any sample, how many samples carry it, and
  its recurrence p-value, the chance of that many carriers if errors were independent (a Poisson-binomial over the
  samples, with each sample's rate and depth at the position; the rate leaves out the site-allele's own molecules). The
  number of site-alleles expected by chance in m samples is reported beside the observed number.
- **The excludelist** (`excludelist.bed`): the positions of the site-alleles with support in at least
  `--recurrence_min_samples` source samples, a recurrence p-value over the source samples below `--recurrence_alpha`
  divided by the number of site-alleles tested (every counted position × 3, Bonferroni), an alt fraction of at most
  `--recurrence_max_vaf` in every sample carrying them, and no germline flag. Recurrent site-alleles that fail only the
  last two conditions are listed in `possible_real_variants.tsv` for review instead. The BED holds positions (all three
  alts), as the error rate excludes positions.
- **Choosing the sources.** Real low-frequency variants can recur across related samples (replicates of one donor, a
  dilution series, tumour and normal of one patient), and excluding them would hide true signal. Mark the samples that
  should define the excludelist (pure controls, normal samples) with `excludelist_source` `true` and the others `false` in
  the samplesheet. Without the column every sample is a source, and the log warns.
- **Reusing the excludelist.** Give `excludelist.bed` to `--error_excludelist_bed` on later runs with the same panel and
  chemistry. Within the run that made it, the rate without the excluded positions (`rates_after_exclusion.tsv`) is only a
  sensitivity estimate: the same data chose the positions, so it is biased low.

The recurrence across samples needs the depth of every position in every sample, so it is skipped for a very large
negative space (whole-genome scale), with a warning; the per-sample part is always reported. With one sample only the
per-sample part is reported.

## Outputs

| Directory               | Content                                                                                                                                                                                                                                                                                                                   |
| ----------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `reference/`            | The indexes that were built (`.fai`, `.dict`, `bwa/`).                                                                                                                                                                                                                                                                    |
| `mapped_bams/`          | `<sample>_mapped_merged.bam`: the aligned BAM with the UMI tags.                                                                                                                                                                                                                                                          |
| `grouped_by_umi/`       | The BAM grouped by UMI and the family size histogram.                                                                                                                                                                                                                                                                     |
| `consensus/`            | The duplex consensus reads: unmapped, mapped, filtered (`_filtered.bam`) and clipped for variant calling (`_filtered_clipped.bam`).                                                                                                                                                                                       |
| `variants/`             | `<sample>_filtered.vcf`, the variant calls, and the raw calls: `<sample>.pileup.vcf.gz` (the mpileup records of the candidate positions) or, with `--variant_caller nvc`, `<sample>.vcf` from nvc.                                                                                                                        |
| `QC/`                   | FastQC, FastQ Screen, MarkDuplicates metrics, samtools, Qualimap, `mosdepth/` (coverage of the duplex reads), `duplex_metrics/` and, with `--output_read_info`, `read_info/`. The consensus reads have their own `QC/consensus/`.                                                                                         |
| `QC/duplex_errors/`     | With `--negative_space_bed`, per sample: `<sample>.duplex_errors.summary.tsv` (the rates and checks), `.breakdowns.tsv` (rate per bin), the counts, events (every mismatching base), sites, blocks and QC files of the scanner, and the `.json` read by the MultiQC plugin.                                               |
| `QC/duplex_recurrence/` | With `--negative_space_bed`: `recurrence_by_sample.tsv` and `recurrence_summary.tsv` (per sample) and, with two or more samples, `site_alleles.tsv.gz`, `recurrence_chance.tsv`, `excludelist.bed`, `possible_real_variants.tsv` and `rates_after_exclusion.tsv`; `duplex_recurrence.json` is read by the MultiQC plugin. |
| `QC/multiqc/`           | The MultiQC report (`multiqc_report.html`).                                                                                                                                                                                                                                                                               |
| `pipeline_info/`        | Tool versions (`software_versions.yml`), the execution report, timeline, trace and DAG.                                                                                                                                                                                                                                   |

## Development

The tests use [nf-test](https://www.nf-test.com): `nf-test test --profile test,docker`. The FastQ Screen test needs a
database, so run it with `FASTQ_SCREEN_DB` set to the `FastQ_Screen_Genomes` folder made by
`tests/scripts/build_fastq_screen_db.sh` (bowtie2 is in `tests/scripts/environment.yml`). A GitHub Actions workflow
(`.github/workflows/nf-test.yml`) builds that database and runs all tests with docker on pushes and pull requests to `main`
and `dev`. The Python scripts in `bin/` that have unit tests are tested with pytest on simulated data
(`pytest tests/bin`; `-m "not slow"` skips the 100-seed simulation tests, which take several minutes), in
`.github/workflows/python-tests.yml`. The linters (prettier, editorconfig,
`nextflow lint`) run as [pre-commit](https://pre-commit.com) hooks. `CHANGELOG.md` lists the changes with respect to the
Snakemake version (0.1.0), and open work is tracked as
[GitHub issues](https://github.com/WEHIGenomicsRnD/duplex-seq-pipeline/issues).

## Legacy Snakemake version

The first release of the pipeline (0.1.0) was written in [Snakemake](https://snakemake.readthedocs.io). It is no longer
maintained or part of this branch, but you can still run it from the tag, which has its own README with the
installation, configuration (`config/config.yaml`, `config/fastq_screen.conf` of that tag) and output description:

```bash
git clone --branch 0.1.0 https://github.com/WEHIGenomicsRnD/duplex-seq-pipeline.git duplex-seq-pipeline-0.1.0
cd duplex-seq-pipeline-0.1.0
mamba create -c conda-forge -c bioconda -n snakemake snakemake=7.0.0-0
conda activate snakemake
snakemake --use-conda --conda-frontend mamba --cores 4
```

The Nextflow pipeline gives the same alignments; the differences in the other results and the changed defaults are listed
in the [changelog](CHANGELOG.md), and [`tests/parity`](tests/parity/README.md) compares the two on the test data.
