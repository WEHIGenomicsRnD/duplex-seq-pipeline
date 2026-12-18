process DUPLEX_ERRORS {
    tag "${meta.id}"
    label 'process_medium'

    // the duplex-errors scanner (https://github.com/WEHIGenomicsRnD/duplex-errors) with Python, numpy and scipy for the summary; the
    // image is built and published by that repository. The conda environment has only the Python part: with
    // conda, put the scanner on the PATH (cargo install --git https://github.com/WEHIGenomicsRnD/duplex-errors).
    conda "${moduleDir}/environment.yml"
    container 'ghcr.io/wehigenomicsrnd/duplex-errors:0.2.0'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta), path(fai)
    // each BED file in its own folder, so files with the same name do not collide; the strata, excludelist and
    // target BED files are optional ([])
    path negative_bed, stageAs: 'negative/*'
    path strata_bed, stageAs: 'strata/*'
    path excludelist_bed, stageAs: 'excludelist/*'
    path target_bed, stageAs: 'target/*'

    output:
    tuple val(meta), path("*.counts.tsv.gz"), emit: counts
    tuple val(meta), path("*.events.tsv.gz"), emit: events
    tuple val(meta), path("*.sites.tsv.gz"), emit: sites
    tuple val(meta), path("*.blocks.tsv.gz"), emit: blocks
    tuple val(meta), path("*.depth_hist.tsv.gz"), emit: depth_hist
    // only when the negative space is at most --depth-positions-max bp (ext.args)
    tuple val(meta), path("*.depth.tsv.gz"), emit: depth, optional: true
    tuple val(meta), path("*.qc.tsv"), emit: qc
    tuple val(meta), path("*.summary.tsv"), emit: summary
    tuple val(meta), path("*.breakdowns.tsv"), emit: breakdowns
    tuple val(meta), path("*.duplex_errors.json"), emit: json
    tuple val("${task.process}"), val('duplex-errors'), eval('duplex-errors --version | sed "s/^duplex-errors //"'), topic: versions, emit: versions_duplex_errors
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"'), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('scipy'), eval('python3 -c "import scipy; print(scipy.__version__)" 2>&1 | tail -1'), topic: versions, emit: versions_scipy

    when:
    task.ext.when == null || task.ext.when

    script:
    // ext.args: options of the scanner; ext.args2: options of bin/duplex_errors_summary.py
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    // every output ends in .duplex_errors.<suffix>, which the MultiQC plugin looks for, whatever ext.prefix is
    def prefix = "${task.ext.prefix ?: meta.id}.duplex_errors"
    def strata = strata_bed ? "--strata-bed ${strata_bed}" : ''
    def excludelist = excludelist_bed ? "--excludelist-bed ${excludelist_bed}" : ''
    def target = target_bed ? "--target-bed ${target_bed}" : ''
    """
    duplex-errors \\
        --bam ${bam} \\
        --reference ${fasta} \\
        --negative-bed ${negative_bed} \\
        ${strata} \\
        ${excludelist} \\
        ${target} \\
        --threads ${task.cpus} \\
        --out-prefix ${prefix} \\
        ${args}

    duplex_errors_summary.py \\
        ${prefix} \\
        ${prefix} \\
        --sample ${meta.id} \\
        ${args2}
    """

    stub:
    def prefix = "${task.ext.prefix ?: meta.id}.duplex_errors"
    """
    for f in counts events sites blocks depth_hist depth; do
        echo | gzip > ${prefix}.\$f.tsv.gz
    done
    touch ${prefix}.qc.tsv ${prefix}.summary.tsv ${prefix}.breakdowns.tsv
    echo '{}' > ${prefix}.json
    """
}
