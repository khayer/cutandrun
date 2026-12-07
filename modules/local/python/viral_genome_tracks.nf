/*
 * Module: VIRAL_GENOME_TRACKS
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-07
 *
 * Whole-genome signal tracks for the viral contigs of the run
 * (params.species_composition_viral), one figure per target group with its
 * control antibody and the genes. Output: 04_reporting/viral_genome_tracks.
 * Uses the pipeline's per-sample bigWig files, so the tracks carry the run's
 * normalisation; the figure subtitle says which. See docs/VIRAL_GENOME_TRACKS.md.
 */
process VIRAL_GENOME_TRACKS {
    tag "viral_genome_tracks"
    label 'process_single'

    conda "bioconda::pygenometracks=3.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pygenometracks:3.9--pyhdfd78af_0' :
        'biocontainers/pygenometracks:3.9--pyhdfd78af_0' }"

    input:
    path samplesheet
    path gtf
    path bigwigs, stageAs: 'bigwig/*'

    output:
    path "viral_genome_tracks", emit: folder
    path "versions.yml"       , emit: versions

    when:
    params.run_viral_genome_tracks && params.species_composition_viral

    script:
    def args = task.ext.args ?: ''
    def norm = params.normalisation_mode == 'Spikein' ?
        ( params.normalisation_mode_dual ? 'Spike-in (E. coli) and target-abundance scaled (dual normalisation)' : 'Spike-in scaled (E. coli)' ) :
        "Scaled by ${params.normalisation_mode}"
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    bws=\$(ls bigwig/*.bigWig bigwig/*.bw 2>/dev/null || true)

    python ${workflow.projectDir}/bin/viral_genome_tracks.py \\
        --bigwigs \$bws \\
        --samplesheet ${samplesheet} \\
        --gtf ${gtf} \\
        --contigs "${params.species_composition_viral}" \\
        --norm-label "${norm}" \\
        --outdir viral_genome_tracks \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        viral_genome_tracks.py: \$(python ${workflow.projectDir}/bin/viral_genome_tracks.py --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p viral_genome_tracks
    touch viral_genome_tracks/README.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
