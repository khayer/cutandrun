/*
 * Module: PLOT_REPEAT_ENRICHMENT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-01
 *
 * One heatmap over all peak sets from the REPEAT_OVERLAP tables: repeat classes
 * and families as rows, peak sets as columns, each cell the target/background
 * ratio. Also writes the combined long table.
 *
 * Container and venv follow summarize_peak_annotations.nf: the multiqc image
 * supplies python only, and matplotlib is pip-installed into a venv at
 * runtime. The script needs matplotlib and nothing else.
 *
 * The outputs are optional because in HOMER genomic background mode there is
 * no background, hence no ratio and no figure; the script says so and exits 0.
 */
process PLOT_REPEAT_ENRICHMENT {
    tag "repeat_enrichment"
    label 'process_single'

    conda "bioconda::multiqc=1.33"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.33--pyhdfd78af_0' :
        'biocontainers/multiqc:1.33--pyhdfd78af_0' }"

    input:
    path tables   // *.repeat_enrichment.tsv and *.repeat_overlap.log, all peak sets

    output:
    path "repeat_enrichment.heatmap.pdf" , emit: pdf     , optional: true
    path "repeat_enrichment.heatmap.png" , emit: png     , optional: true
    path "repeat_enrichment.all_sets.tsv", emit: table   , optional: true
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    python -m venv .plotenv
    source .plotenv/bin/activate
    python -m pip install --no-cache-dir matplotlib

    python ${workflow.projectDir}/bin/plot_repeat_enrichment.py \\
        *.repeat_enrichment.tsv \\
        --out-prefix repeat_enrichment \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
        plot_repeat_enrichment.py: \$(python ${workflow.projectDir}/bin/plot_repeat_enrichment.py --version)
    END_VERSIONS
    """

    stub:
    """
    touch repeat_enrichment.heatmap.pdf repeat_enrichment.heatmap.png repeat_enrichment.all_sets.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
