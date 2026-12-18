//
// QC: FastQC, FastQ Screen, MarkDuplicates metrics, samtools stats/flagstat, Qualimap, the optional
// read info table and the duplex metrics on the mapped and consensus BAMs, mosdepth coverage of the clipped
// duplex BAM and, with a negative-space BED file, the per-base duplex error rate and the recurrence of the errors
// within and across samples, summarised in a single MultiQC report.
// Consensus outputs get a `_consensus` prefix so they are separate samples in MultiQC.
//

include { FASTQC } from '../../../modules/nf-core/fastqc/main'
include { FASTQSCREEN_FASTQSCREEN as FASTQSCREEN } from '../../../modules/nf-core/fastqscreen/fastqscreen/main'
include { PICARD_MARKDUPLICATES } from '../../../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_STATS } from '../../../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_FLAGSTAT } from '../../../modules/nf-core/samtools/flagstat/main'
include { QUALIMAP_BAMQC } from '../../../modules/nf-core/qualimap/bamqc/main'
include { SAMTOOLS_STATS as SAMTOOLS_STATS_CONSENSUS } from '../../../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_FLAGSTAT as SAMTOOLS_FLAGSTAT_CONSENSUS } from '../../../modules/nf-core/samtools/flagstat/main'
include { QUALIMAP_BAMQC as QUALIMAP_BAMQC_CONSENSUS } from '../../../modules/nf-core/qualimap/bamqc/main'
include { MOSDEPTH } from '../../../modules/nf-core/mosdepth/main'
include { GET_READ_INFO } from '../../../modules/local/getreadinfo/main'
include { CALC_DUPLEX_METRICS } from '../../../modules/local/calcduplexmetrics/main'
include { DUPLEX_ERRORS } from '../../../modules/local/duplexerrors/main'
include { DUPLEX_RECURRENCE } from '../../../modules/local/duplexrecurrence/main'
include { MULTIQC } from '../../../modules/nf-core/multiqc/main'
include { readStructureLengths } from '../utils_pipeline/main'

workflow QC {
    take:
    reads // channel: [ val(meta), [ path(fastq_1), path(fastq_2) ] ]
    bam_bai // channel: [ val(meta), path(bam), path(bai) ] mapped, UMI-tagged BAM
    consensus_bam_bai // channel: [ val(meta), path(bam), path(bai) ] filtered consensus BAM
    duplex_bam_bai // channel: [ val(meta), path(bam), path(bai) ] clipped (overlapping read pairs hard-clipped) consensus BAM
    fasta_fai // channel: [ val(meta), path(fasta), path(fai) ]
    target_bed // value: path(bed) or [] (enables the on-target duplex metrics)
    fastq_screen_db // channel: path(dir with fastq_screen.conf), or empty to skip FastQ Screen
    run_qualimap // value: boolean
    output_read_info // value: boolean, write the read info table and compute the duplex metrics from it
    negative_space_bed // value: path(bed) or [] (enables the duplex error rate)
    error_strata_bed // value: path(bed) or [] (repeat classes of the error rate breakdown)
    error_excludelist_bed // value: path(bed) or [] (positions left out of the error rate)
    multiqc_config // value: path(config) or [path(config), path(config)...]

    main:

    ch_multiqc_files = channel.empty()

    // raw reads
    FASTQC(reads)
    FASTQSCREEN(reads, fastq_screen_db)

    // mapped BAM. The statistics tools read the duplicate-marked BAM, so the duplicate counts
    // in samtools stats/flagstat and Qualimap are the UMI-aware ones from MarkDuplicates (on the
    // unmarked BAM samtools reports 0 and Qualimap its own UMI-blind estimate). Nothing else
    // changes with the flags, but only QC uses the marked BAM: consensus calling and the duplex
    // metrics keep the unmarked BAM, so no tool that honours the flag can drop UMI family members.
    PICARD_MARKDUPLICATES(bam_bai.map { meta, bam, _bai -> [meta, bam] }, fasta_fai)
    ch_marked_bam = PICARD_MARKDUPLICATES.out.bam
    SAMTOOLS_STATS(ch_marked_bam.map { meta, bam -> [meta, bam, []] }, fasta_fai)
    SAMTOOLS_FLAGSTAT(ch_marked_bam.map { meta, bam -> [meta, bam, []] })

    // duplex metrics are computed from the mapped BAM (as in Snakemake), not the consensus BAM;
    // with output_read_info the read info table is made first and used as the input instead
    ch_mapped_bam = bam_bai.map { meta, bam, _bai -> [meta, bam] }
    if (output_read_info) {
        GET_READ_INFO(ch_mapped_bam)
        ch_duplex_metrics_input = GET_READ_INFO.out.rinfo
    }
    else {
        ch_duplex_metrics_input = ch_mapped_bam
    }

    // calc-duplex-metrics' --rlen and --skips follow the sample's read structure (conf/modules.config)
    CALC_DUPLEX_METRICS(
        ch_duplex_metrics_input.map { meta, input -> [meta + [duplex_lengths: readStructureLengths(meta.read_structure)], input] },
        fasta_fai.map { meta, fasta, _fai -> [meta, fasta] },
        target_bed,
        output_read_info ? 'rinfo' : 'bam',
    )

    // consensus BAM
    SAMTOOLS_STATS_CONSENSUS(consensus_bam_bai, fasta_fai)
    SAMTOOLS_FLAGSTAT_CONSENSUS(consensus_bam_bai)

    // coverage of the duplex reads: the clipped BAM, so that the two mates of a pair are not counted twice where they overlap
    // (with a target BED file the coverage is also summarised per region; a BAM needs no reference FASTA)
    MOSDEPTH(duplex_bam_bai.map { meta, bam, bai -> [meta, bam, bai, target_bed] }, [[:], []], [])

    // per-base duplex error rate over the negative space, on the clipped BAM so no base is counted twice
    if (negative_space_bed) {
        DUPLEX_ERRORS(duplex_bam_bai, fasta_fai, negative_space_bed, error_strata_bed, error_excludelist_bed, target_bed)
        ch_multiqc_files = ch_multiqc_files.mix(DUPLEX_ERRORS.out.json.map { _meta, f -> f })

        // recurrence of the errors within and across samples, and the excludelist: one task once every sample's
        // error rate is done. The per-position depth file is only written for a small enough negative space, so
        // it is joined with remainder (null without it)
        ch_recurrence_input = DUPLEX_ERRORS.out.counts
            .join(DUPLEX_ERRORS.out.events)
            .join(DUPLEX_ERRORS.out.sites)
            .join(DUPLEX_ERRORS.out.summary)
            .join(DUPLEX_ERRORS.out.depth_hist)
            .join(DUPLEX_ERRORS.out.depth, remainder: true)
            .map { meta, counts, events, sites, summary, depth_hist, depth ->
                [
                    [id: meta.id, excludelist_source: meta.excludelist_source != false, prefix: events.name - ~/\.events\.tsv\.gz$/],
                    [counts, events, sites, summary, depth_hist] + (depth ? [depth] : []),
                ]
            }
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .map { rows ->
                def sources = rows.count { row -> row[0].excludelist_source }
                if (rows.size() > 1 && sources == rows.size()) {
                    log.warn("Every sample is an excludelist source of the duplex error excludelist. Mark the samples that should define it (pure controls, normal samples) with excludelist_source = true and the others false in the samplesheet: real variants shared by related samples would otherwise be excluded.")
                }
                if (rows.size() > 1 && sources == 0) {
                    log.warn("No sample is an excludelist source (excludelist_source is false for every sample): the duplex error excludelist is empty")
                }
                [[id: 'duplex_recurrence'], rows.collect { row -> row[0] }, rows.collectMany { row -> row[1] }]
            }
        DUPLEX_RECURRENCE(ch_recurrence_input)
        ch_multiqc_files = ch_multiqc_files.mix(DUPLEX_RECURRENCE.out.json.map { _meta, f -> f })
    }

    ch_multiqc_files = ch_multiqc_files
        .mix(FASTQC.out.zip.map { _meta, f -> f })
        .mix(FASTQSCREEN.out.txt.map { _meta, f -> f })
        .mix(PICARD_MARKDUPLICATES.out.metrics.map { _meta, f -> f })
        .mix(SAMTOOLS_STATS.out.stats.map { _meta, f -> f })
        .mix(SAMTOOLS_FLAGSTAT.out.flagstat.map { _meta, f -> f })
        .mix(CALC_DUPLEX_METRICS.out.csv.map { _meta, f -> f })
        .mix(SAMTOOLS_STATS_CONSENSUS.out.stats.map { _meta, f -> f })
        .mix(SAMTOOLS_FLAGSTAT_CONSENSUS.out.flagstat.map { _meta, f -> f })
        .mix(MOSDEPTH.out.global_txt.map { _meta, f -> f })
        .mix(MOSDEPTH.out.summary_txt.map { _meta, f -> f })
        .mix(MOSDEPTH.out.regions_txt.map { _meta, f -> f })

    // Qualimap is resource-intensive, so it is opt-in (--run_qualimap)
    if (run_qualimap) {
        QUALIMAP_BAMQC(ch_marked_bam, [])
        QUALIMAP_BAMQC_CONSENSUS(consensus_bam_bai.map { meta, bam, _bai -> [meta, bam] }, [])
        ch_multiqc_files = ch_multiqc_files
            .mix(QUALIMAP_BAMQC.out.results.map { _meta, f -> f })
            .mix(QUALIMAP_BAMQC_CONSENSUS.out.results.map { _meta, f -> f })
    }

    ch_multiqc_input = ch_multiqc_files
        .collect()
        .map { files -> [[id: 'multiqc'], files, multiqc_config, [], [], []] }

    MULTIQC(ch_multiqc_input)

    // MultiQC exits 0 when it does not know about the duplex plugin (for example a container without
    // duplex-multiqc), and --strict only catches a plugin that crashes. Either way the duplex section
    // would silently be missing, so fail when the plugin wrote none of its files (and, with a
    // negative-space BED file, none of the error-rate or error-recurrence files).
    def check_error_section = negative_space_bed as boolean
    MULTIQC.out.data.subscribe { _meta, data_dir ->
        def names = workflow.stubRun ? [] : data_dir.listFiles()*.name
        if (!workflow.stubRun && !names.any { n -> n.startsWith('duplex_seq') }) {
            error("The MultiQC report has no duplex section: the MULTIQC container must include the duplex-multiqc plugin (see conf/modules.config)")
        }
        if (!workflow.stubRun && check_error_section && !names.any { n -> n.startsWith('duplex_errors') }) {
            error("The MultiQC report has no duplex error rate section: the MULTIQC container needs a duplex-multiqc plugin with the duplex_errors module (see conf/modules.config)")
        }
        if (!workflow.stubRun && check_error_section && !names.any { n -> n.startsWith('duplex_recurrence') }) {
            error("The MultiQC report has no duplex error recurrence section: the MULTIQC container needs a duplex-multiqc plugin with the duplex_recurrence module (see conf/modules.config)")
        }
    }

    emit:
    report = MULTIQC.out.report // channel: [ val(meta), path(html) ]
    data = MULTIQC.out.data // channel: [ val(meta), path(dir) ]
}
