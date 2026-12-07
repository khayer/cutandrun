/*
 * Module: REPORT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 2.0.1  |  Date: 2026-12-07
 *
 * Writes two self-contained HTML pages into <outdir>/report:
 *   cutandrun_qc_report.html       did the experiment work?
 *   cutandrun_results_report.html  what can be taken to the bench?
 * See docs/REPORTS.md.
 *
 * The pages are built from the PUBLISHED results folder, so the input is only
 * a signal that the other steps have finished (all version files and the
 * MultiQC report). cache is off for the same reason: the folder's content is
 * not an input Nextflow can track, so a resumed run must rebuild the pages.
 * The script uses the Python standard library only; nothing is installed.
 */
process REPORT {
    tag "qc_and_results"
    label 'process_single'
    cache false

    conda "conda-forge::python=3.11"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.33--pyhdfd78af_0' :
        'biocontainers/multiqc:1.33--pyhdfd78af_0' }"

    input:
    val outdir
    path multiqc_data   // staged, not read from the published folder: publishing may still be running

    output:
    path "cutandrun_qc_report.html"     , emit: qc
    path "cutandrun_results_report.html", emit: results
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def results = outdir.toString().startsWith('/') ? outdir : "${workflow.launchDir}/${outdir}"
    """
    python ${workflow.projectDir}/bin/cutandrun_reports.py \\
        --results "${results}" \\
        --multiqc-data ${multiqc_data} \\
        --outdir . \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
        cutandrun_reports.py: \$(python ${workflow.projectDir}/bin/cutandrun_reports.py --version)
    END_VERSIONS
    """

    stub:
    """
    touch cutandrun_qc_report.html cutandrun_results_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
