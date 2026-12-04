/*
 * Module: PEAK_SIGNAL_REPLICATE_QC
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.1.0  |  Date: 2026-12-04
 *
 * Replicate quality on SIGNAL AT PEAKS: a clustered correlation heatmap, a
 * PCA, and one table per target group that compares replicate-vs-replicate
 * agreement with target-vs-IgG agreement on the group's own peaks.
 *
 * Why it exists beside DEEPTOOLS_QC and the upset plots: genome-wide 500 bp
 * bins are almost all background when FRiP is a few percent, so replicates
 * agree there regardless; overlap of thresholded peak lists errs the other
 * way. See docs/PEAK_SIGNAL_REPLICATE_QC.md.
 *
 * Inputs are tables the pipeline already makes, so this adds no BAM pass:
 *   counts    DEEPTOOLS_MULTIBAMSUMMARY_BED raw counts over the merged peaks
 *   presence  MERGE_PEAKS_TABLE merged_peaks_table.txt
 *
 * Container and venv follow plot_repeat_enrichment.nf; matplotlib brings numpy.
 */
process PEAK_SIGNAL_REPLICATE_QC {
    tag "peak_signal_qc"
    label 'process_single'

    conda "bioconda::multiqc=1.33"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.33--pyhdfd78af_0' :
        'biocontainers/multiqc:1.33--pyhdfd78af_0' }"

    input:
    path counts
    path presence
    path samplesheet

    output:
    path "peak_signal_qc.replicate_summary.tsv"  , emit: summary
    path "peak_signal_qc.correlation_matrix.tsv" , emit: matrix
    path "peak_signal_qc.pca.tsv"                , emit: pca_table
    path "peak_signal_qc.top_peak_recovery.tsv"     , emit: top_recovery, optional: true
    path "peak_signal_qc.cross_replicate_signal.tsv", emit: cross_signal, optional: true
    path "peak_signal_qc.*.pdf"                  , emit: pdf
    path "peak_signal_qc.*.png"                  , emit: png
    path "versions.yml"                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    python -m venv .plotenv
    source .plotenv/bin/activate
    python -m pip install --no-cache-dir matplotlib

    python ${workflow.projectDir}/bin/peak_signal_replicate_qc.py \\
        --counts ${counts} \\
        --presence ${presence} \\
        --samplesheet ${samplesheet} \\
        --out-prefix peak_signal_qc \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        numpy: \$(python -c "import numpy; print(numpy.__version__)")
        matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
        peak_signal_replicate_qc.py: \$(python ${workflow.projectDir}/bin/peak_signal_replicate_qc.py --version)
    END_VERSIONS
    """

    stub:
    """
    touch peak_signal_qc.replicate_summary.tsv peak_signal_qc.correlation_matrix.tsv peak_signal_qc.pca.tsv
    touch peak_signal_qc.correlation_heatmap.pdf peak_signal_qc.pca.pdf peak_signal_qc.correlation_heatmap.png peak_signal_qc.pca.png

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
