/*
 * Module: REPEAT_OVERLAP
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-11-30
 *
 * Checks whether a HOMER peak set is dominated by one repeat family, and
 * writes the peak set and its background with the flagged repeats removed so
 * HOMER can be rerun without them.
 *
 * Why: a de novo motif that sits inside an interspersed repeat is reported
 * several times, once per conserved stretch of the repeat consensus, and reads
 * like several independent motifs.
 *
 * The background is filtered by the same rule as the targets. Removing a
 * repeat from the targets alone would make that repeat's sequence look
 * depleted, which is a new artefact and not a control.
 *
 * bin/repeat_overlap.py is standard library only, so a bare python image is
 * enough; no venv step as in create_motif_comparison_tables.nf.
 */
process REPEAT_OVERLAP {
    tag "$meta.id"
    label 'process_low'

    conda "conda-forge::python=3.8.3"
    container "quay.io/biocontainers/python:3.8.3"

    input:
    tuple val(meta), path(bed)
    path background
    path repeats
    val  size
    val  filter

    output:
    tuple val(meta), path("*.repeat_enrichment.tsv")                     , emit: enrichment
    tuple val(meta), path("*.peak_repeats.tsv")                          , emit: peak_repeats
    tuple val(meta), path("*.repeat_overlap.log")                        , emit: log
    // Present only when something was removed and enough peaks remain.
    // norepeat_bg holds the filtered background, or a file named NO_FILE when
    // there was no background to filter (HOMER genomic background mode).
    tuple val(meta), path("*.norepeat.bed"), path("norepeat_bg/*")       , emit: norepeat, optional: true
    path "versions.yml"                                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bg     = background.name != 'NO_FILE' ? "--background ${background}" : ''
    """
    repeat_overlap.py \\
        --peaks ${bed} \\
        ${bg} \\
        --repeats ${repeats} \\
        --size ${size} \\
        --filter '${filter}' \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        repeat_overlap.py: \$(repeat_overlap.py --version)
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.repeat_enrichment.tsv ${prefix}.peak_repeats.tsv ${prefix}.repeat_overlap.log
    cp ${bed} ${prefix}.norepeat.bed
    mkdir -p norepeat_bg && touch norepeat_bg/NO_FILE

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
