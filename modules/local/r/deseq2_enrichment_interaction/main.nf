// Module: DESEQ2_ENRICHMENT_INTERACTION
// Authors: Katharina E. Hayer, co-created with Claude
// Version: 1.0.0  |  Date: 2026-12-04
//
// Does a peak's enrichment OVER ITS CONTROL ANTIBODY change between the two
// conditions of a contrast? Fits ~ antibody + treatment + antibody:treatment
// over the four groups, so anything that moves the target and its control
// antibody together cancels. Needs no spike-in.
//
// A contrast whose two conditions share one control group, or that has no
// control antibody in both conditions, cannot be tested: the script writes
// *_enrichment_interaction_SKIPPED.txt and exits 0.
//
// See docs/DESEQ2_ENRICHMENT_INTERACTION.md.

process DESEQ2_ENRICHMENT_INTERACTION {
    tag "${meta.treatment}_vs_${meta.control}"
    label 'process_medium'

    conda "bioconda::deseq2=1.44.0 bioconda::bioconductor-genomicranges=1.56.1 bioconda::bioconductor-rtracklayer=1.62.0 conda-forge::r-base=4.4.0 conda-forge::r-optparse=1.7.3"
    container "docker://rocker/verse:4.3"

    publishDir "${params.outdir}/03_peak_calling/09_deseq2_analysis/${meta.treatment}_vs_${meta.control}", mode: 'copy'

    input:
    tuple val(meta), path(counts_table), path(narrowpeak_dir)
    path gtf_file
    path samplesheet

    output:
    tuple val(meta), path("*_enrichment_interaction.csv")            , emit: results    , optional: true
    tuple val(meta), path("*_enrichment_interaction_significant.csv"), emit: significant, optional: true
    tuple val(meta), path("*_enrichment_interaction_summary.tsv")    , emit: summary    , optional: true
    tuple val(meta), path("*_enrichment_interaction_ma_plot.pdf")    , emit: ma_plot    , optional: true
    tuple val(meta), path("*_enrichment_interaction_ma_plot.png")    , emit: ma_plot_png, optional: true
    tuple val(meta), path("*_enrichment_interaction_SKIPPED.txt")    , emit: skipped    , optional: true
    path "versions.yml", emit: versions

    when:
    params.run_deseq2_enrichment_interaction

    script:
    def prefix = "${meta.treatment}_vs_${meta.control}"
    def args = task.ext.args ?: ''
    """
    Rscript ${workflow.projectDir}/bin/deseq2_enrichment_interaction.R \\
        --counts-table ${counts_table} \\
        --samplesheet ${samplesheet} \\
        --gtf-file ${gtf_file} \\
        --peak-dir ${narrowpeak_dir} \\
        --treated-group ${meta.treatment} \\
        --untreated-group ${meta.control} \\
        --output-prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e "cat(strsplit(R.version.string, ' ')[[1]][3])")
        deseq2_enrichment_interaction.R: \$(Rscript ${workflow.projectDir}/bin/deseq2_enrichment_interaction.R --version)
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.treatment}_vs_${meta.control}"
    """
    touch ${prefix}_enrichment_interaction.csv ${prefix}_enrichment_interaction_significant.csv
    touch ${prefix}_enrichment_interaction_summary.tsv
    touch ${prefix}_enrichment_interaction_ma_plot.pdf ${prefix}_enrichment_interaction_ma_plot.png

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: stub
    END_VERSIONS
    """
}
