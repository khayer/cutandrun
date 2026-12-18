/*
 * Module: SPLICE_SITE_PROFILE
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.1.0  |  Date: 2026-12-17
 *
 * Average signal per base across the exon-intron junctions of internal exons
 * (3' splice site and 5' splice site), one figure per target group with its
 * paired control subtracted. Layout after Figure 1D of Glaich et al., Nucleic
 * Acids Res 2019 (doi:10.1093/nar/gkz338). Output:
 * 04_reporting/splice_site_profile. See docs/SPLICE_SITE_PROFILE.md.
 *
 * Host exons only by default: the viral contigs (species_composition_viral)
 * and the contigs of deseq2_exclude_contigs are left out.
 *
 * 1.1.0: splice_profile_contigs (e.g. 'Ad5') adds one more profile per named
 * contig, in splice_site_profile/<contig>/, over every UNIQUE splice site of
 * that contig. The host profile is unchanged.
 */
process SPLICE_SITE_PROFILE {
    tag "splice_site_profile"
    label 'process_medium'

    conda "bioconda::pygenometracks=3.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pygenometracks:3.9--pyhdfd78af_0' :
        'biocontainers/pygenometracks:3.9--pyhdfd78af_0' }"

    input:
    path samplesheet
    path gtf
    path bigwigs, stageAs: 'bigwig/*'
    val reference_is_file
    path reference_bw

    output:
    path "splice_site_profile", emit: folder
    path "versions.yml"       , emit: versions

    when:
    params.run_splice_site_profile

    script:
    def args = task.ext.args ?: ''
    def norm = params.normalisation_mode == 'Spikein' ?
        ( params.normalisation_mode_dual ? 'spike-in (E. coli) and target-abundance scaled bigWig files (dual normalisation)' : 'spike-in scaled (E. coli) bigWig files' ) :
        "bigWig files scaled by ${params.normalisation_mode}"
    def viral = params.species_composition_viral ? params.species_composition_viral.toString().split(',').collect { it.trim() }.findAll { it }.join('|') : ''
    def parts = []
    if (params.splice_profile_exclude_contigs) { parts << params.splice_profile_exclude_contigs }
    else {
        if (params.deseq2_exclude_contigs) parts << "(${params.deseq2_exclude_contigs})"
        if (viral) parts << "^(${viral})\$"
    }
    def exclude = parts ? "--exclude-contigs '${parts.join('|')}'" : ''
    def reference = params.splice_profile_reference ?
        ( reference_is_file ? "--reference '${reference_bw}'" : "--reference '${params.splice_profile_reference}'" ) : ''
    def contigs = params.splice_profile_contigs ? params.splice_profile_contigs.toString().split(',').collect { it.trim() }.findAll { it ==~ /[A-Za-z0-9._-]+/ }.join(' ') : ''
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    bws=\$(ls bigwig/*.bigWig bigwig/*.bw 2>/dev/null || true)

    python ${workflow.projectDir}/bin/splice_site_profile.py \\
        --bigwigs \$bws \\
        --samplesheet ${samplesheet} \\
        --gtf ${gtf} \\
        --intron-bp ${params.splice_profile_intron_bp} \\
        --exon-bp ${params.splice_profile_exon_bp} \\
        --biotype "${params.splice_profile_biotype ?: ''}" \\
        --smooth ${params.splice_profile_smooth} \\
        --max-exons ${params.splice_profile_max_exons} \\
        --norm-label "${norm}" \\
        ${exclude} \\
        ${reference} \\
        --outdir splice_site_profile \\
        ${args}

    # one more profile per named contig, over its unique splice sites
    for contig in ${contigs}; do
        python ${workflow.projectDir}/bin/splice_site_profile.py \\
            --bigwigs \$bws \\
            --samplesheet ${samplesheet} \\
            --gtf ${gtf} \\
            --contigs "\$contig" \\
            --site-mode junctions \\
            --intron-bp ${params.splice_profile_intron_bp} \\
            --exon-bp ${params.splice_profile_exon_bp} \\
            --smooth ${params.splice_profile_smooth} \\
            --norm-label "${norm}" \\
            ${reference} \\
            --outdir "splice_site_profile/\$contig" \\
            ${args}
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        splice_site_profile.py: \$(python ${workflow.projectDir}/bin/splice_site_profile.py --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p splice_site_profile
    touch splice_site_profile/README.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
