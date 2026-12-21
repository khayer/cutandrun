/*
 * Module: VIRAL_VPLOT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.2.0  |  Date: 2026-12-21
 *
 * V-plots for a viral contig: fragment SIZE against fragment MIDPOINT, one
 * panel per sample. Output: 04_reporting/viral_vplot.
 *
 * WHY THIS IS ON BY DEFAULT while the peak calling is not. On a small contig
 * at saturating coverage, a region with fewer reads is ambiguous in a way no
 * marginal statistic can resolve. It can mean the DNA is protected and the
 * nuclease cannot reach it, or the opposite - so accessible that it is cut
 * below the library's size floor and the fragments are lost. Those are
 * opposite conclusions from the same dip in coverage.
 *
 * Baumgartl et al (EMBO Reports 2025, doi:10.1038/s44319-025-00598-z) hit this
 * on Ad5 and settled it with V-plots: their five low-signal regions were
 * covered by SHORT fragments, so it was over-fragmentation, not protection.
 * Nothing else in this pipeline can tell those apart.
 * plot_fragsize_by_genome.py gives the marginal size distribution summed over
 * position; this is the joint distribution, and only the joint one answers it.
 *
 * It is cheap, it reads the contig-subset BAMs that already exist, and it
 * produces a figure rather than a number - so unlike a periodicity statistic
 * it cannot be quoted out of its own context.
 *
 * 1.1.0 WRITES TWO PANELS, with duplicates kept and removed. On a saturated
 * viral contig this is not optional: the Ad5 arm of the C14 run is 53%
 * duplicates and the GFP-vs-33K run is 81% at about 18,000x. A coordinate
 * duplicate stack is many pairs at one (start, length), which draws a point
 * mass indistinguishable from a tightly positioned particle - so the plot could
 * manufacture the very artifact it exists to detect. A stripe present in both
 * panels is structure; one that vanishes is amplification. Set
 * viral_vplot_both = false to write only the duplicates-kept panel.
 *
 * 1.2.0 PUTS EVERY PANEL ON ONE COLOUR SCALE by default. Until now each panel
 * carried its own, so a stack of rows invited exactly the comparison it could
 * not support: on the GFP-vs-33K run the 33K panels held about eight times the
 * pairs of the GFP panels and topped out at log10 2.0 against 1.4, so 33K
 * looked denser partly because it had more data. viral_vplot_match_depth adds
 * random thinning to a common depth; it is off by default because it discards
 * data, and within-panel structure needs none of it.
 */
process VIRAL_VPLOT {
    tag "$contig"
    label 'process_low'

    // The same image VIRAL_GENOME_TRACKS uses: matplotlib, numpy and pysam are
    // all in it. Deliberately NOT a hand-built mulled hash - an invented digest
    // fails at pull time, long after the run has started.
    conda "bioconda::pygenometracks=3.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pygenometracks:3.9--pyhdfd78af_0' :
        'biocontainers/pygenometracks:3.9--pyhdfd78af_0' }"

    input:
    tuple val(contig), path(bams, stageAs: 'subset/*')
    path  fai

    output:
    path "viral_vplot/*", emit: results
    path "versions.yml" , emit: versions

    when:
    params.run_viral_vplot

    script:
    def args = task.ext.args ?: ''
    def cmp  = (params.viral_vplot_shared_scale ? '--shared-scale ' : '') +
               (params.viral_vplot_match_depth ?
                   "--match-depth ${params.viral_vplot_match_depth} " : '')
    """
    set -euo pipefail
    export MPLCONFIGDIR=\$PWD/.mpl
    mkdir -p viral_vplot

    GLEN=\$(awk -v c="${contig}" 'BEGIN{FS="\\t"} \$1==c {print \$2; exit}' ${fai})
    if [ -z "\${GLEN}" ]; then
        # species_composition_viral is shared with other steps and may name a
        # contig this reference does not carry. Saying so beats failing the run.
        printf '%s\\n' "Contig ${contig} is not in the reference index." \\
            > viral_vplot/${contig}.README.txt
        printf '"%s":\\n    viral_vplot.py: skipped\\n' "${task.process}" > versions.yml
        exit 0
    fi

    python ${workflow.projectDir}/bin/viral_vplot.py \\
        --bam subset/*.bam \\
        --contig ${contig} \\
        --contig-length "\${GLEN}" \\
        --max-size ${params.viral_vplot_max_size} \\
        --pos-bin ${params.viral_vplot_pos_bin} \\
        --size-bin ${params.viral_vplot_size_bin} \\
        --out viral_vplot/${contig}.vplot \\
        ${cmp}${args}

    if [ "${params.viral_vplot_both}" = "true" ]; then
        python ${workflow.projectDir}/bin/viral_vplot.py \\
            --bam subset/*.bam \\
            --contig ${contig} \\
            --contig-length "\${GLEN}" \\
            --max-size ${params.viral_vplot_max_size} \\
            --pos-bin ${params.viral_vplot_pos_bin} \\
            --size-bin ${params.viral_vplot_size_bin} \\
            --drop-dups \\
            --out viral_vplot/${contig}.vplot.nodups \\
            ${cmp}${args}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/^Python //')
        viral_vplot.py: \$(python ${workflow.projectDir}/bin/viral_vplot.py --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p viral_vplot
    touch viral_vplot/${contig}.vplot.png viral_vplot/${contig}.vplot.pdf
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
