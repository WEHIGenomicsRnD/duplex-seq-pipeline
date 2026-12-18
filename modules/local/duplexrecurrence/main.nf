process DUPLEX_RECURRENCE {
    tag "${meta.id}"
    label 'process_single'

    // the duplex-errors image has Python with numpy, scipy and pandas for the pipeline's scripts
    conda "${moduleDir}/environment.yml"
    container 'ghcr.io/wehigenomicsrnd/duplex-errors:0.2.0'

    input:
    // samples: one map per sample, [ id:, excludelist_source:, prefix: ], where prefix is the name of the sample's
    // DUPLEX_ERRORS files without the suffix (<prefix>.counts.tsv.gz, ...); files: those files of every sample
    tuple val(meta), val(samples), path(files)

    output:
    tuple val(meta), path("recurrence_by_sample.tsv"), emit: by_sample
    tuple val(meta), path("recurrence_summary.tsv"), emit: summary
    tuple val(meta), path("duplex_recurrence.json"), emit: json
    // across samples: only with two or more samples, each with a per-position depth file
    tuple val(meta), path("site_alleles.tsv.gz"), emit: site_alleles, optional: true
    tuple val(meta), path("recurrence_chance.tsv"), emit: chance, optional: true
    tuple val(meta), path("excludelist.bed"), emit: excludelist, optional: true
    tuple val(meta), path("possible_real_variants.tsv"), emit: possible_real_variants, optional: true
    tuple val(meta), path("rates_after_exclusion.tsv"), emit: rates_after_exclusion, optional: true
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"'), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval('python3 -c "import pandas; print(pandas.__version__)" 2>&1 | tail -1'), topic: versions, emit: versions_pandas
    tuple val("${task.process}"), val('scipy'), eval('python3 -c "import scipy; print(scipy.__version__)" 2>&1 | tail -1'), topic: versions, emit: versions_scipy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // the manifest: one quoted, tab-separated line per sample (sample names and prefixes have no quotes or spaces)
    def rows = ["sample\texcludelist_source\tprefix"] + samples.collect { s -> "${s.id}\t${s.excludelist_source}\t${s.prefix}" }
    def manifest = rows.collect { row -> "'${row}'" }.join(' ')
    """
    printf '%s\\n' ${manifest} > manifest.tsv

    duplex_recurrence.py \\
        --manifest manifest.tsv \\
        ${args}
    """

    stub:
    def multi = samples.size() > 1
    """
    touch recurrence_by_sample.tsv recurrence_summary.tsv
    echo '{}' > duplex_recurrence.json
    if ${multi}; then
        echo | gzip > site_alleles.tsv.gz
        touch recurrence_chance.tsv excludelist.bed possible_real_variants.tsv rates_after_exclusion.tsv
    fi
    """
}
