/*
 * Module: SPIKEIN_QC_REPORT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-02
 *
 * One table per sample, one per group, a figure and a list of warnings from
 * the per-sample spike-in counts. See docs/SPIKEIN_QC.md.
 */
process SPIKEIN_QC_REPORT {
    tag "spikein_qc"
    label 'process_single'

    conda "bioconda::multiqc=1.33"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.33--pyhdfd78af_0' :
        'biocontainers/multiqc:1.33--pyhdfd78af_0' }"

    input:
    path counts        // *.spikein_counts.tsv, all samples
    path nucleosome    // *.nucleosome_spikein.tsv, all samples, or assets/NO_FILE

    output:
    path "spikein_qc.samples.tsv" , emit: samples
    path "spikein_qc.groups.tsv"  , emit: groups
    path "spikein_qc.warnings.txt", emit: warnings
    path "spikein_qc.pdf"         , emit: pdf, optional: true
    path "spikein_qc.png"         , emit: png, optional: true
    path "versions.yml"           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def nuc  = nucleosome.toString().contains('NO_FILE') ? '' : '--nucleosome *.nucleosome_spikein.tsv'
    """
    python -m venv .plotenv
    source .plotenv/bin/activate
    python -m pip install --no-cache-dir matplotlib || true

    python ${workflow.projectDir}/bin/spikein_qc.py \\
        --counts *.spikein_counts.tsv \\
        ${nuc} \\
        --out-prefix spikein_qc \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        spikein_qc.py: \$(python ${workflow.projectDir}/bin/spikein_qc.py --version)
    END_VERSIONS
    """

    stub:
    """
    touch spikein_qc.samples.tsv spikein_qc.groups.tsv spikein_qc.warnings.txt spikein_qc.pdf spikein_qc.png

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
