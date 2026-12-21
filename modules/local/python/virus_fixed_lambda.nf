/*
 * Module: VIRUS_FIXED_LAMBDA
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.2.0  |  Date: 2026-12-21
 *
 * MACS2 on one viral contig with the genome size set to that contig, and the
 * two comparisons that have to be run beside it: control against control, and
 * the swapped call. A target region is reported only after everything the
 * nulls call has been subtracted. Output: 04_reporting/virus_fixed_lambda.
 *
 * The nulls are not a flag here because the failure they catch is invisible
 * without them: a virus-only re-call raised this lab's Ad5 region count 8.5
 * fold, and two IgG replicates against each other then returned more regions
 * than any real comparison. See docs/VIRUS_FIXED_LAMBDA.md.
 *
 * The sample table arrives as a FILE, not as a value interpolated into a
 * heredoc. A heredoc body at column 0 sets Nextflow's common indent to zero,
 * so the whole script block stops being dedented and the versions.yml
 * terminator is never recognised - the file then ends up holding its own
 * END_VERSIONS line. VIRAL_WINDOW_COUNTS had that bug.
 *
 * The per-group negative-control split runs on this process's own peak
 * outputs, so the result table and the peak calls stay together.
 *
 * It is run on <contig>.reproducible.<group>.bed, the set called in every
 * replicate BEFORE null subtraction, against <contig>.null_union.bed.
 *
 * It must not be run on .specific.<group>.bed or on .all_reps.<group>.bed.
 * BOTH of those have already had null_union removed, so an overlap test
 * against the nulls returns zero by construction - a test that can only pass.
 * The name .all_reps is the trap here: it reads like "every replicate" but it
 * is reproducible-minus-nulls. An earlier version of this module globbed it
 * and would have reported a clean result on every run forever.
 *
 * Runs in the MACS2 image. matplotlib may be absent there, in which case the
 * tables and the verdict are still written and the results page draws the
 * counts itself.
 */
process VIRUS_FIXED_LAMBDA {
    tag "$contig"
    label 'process_medium'

    conda "bioconda::macs2=2.2.7.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/macs2:2.2.7.1--py38h4a8c8d9_3' :
        'biocontainers/macs2:2.2.7.1--py38h4a8c8d9_3' }"

    input:
    tuple val(contig), path(bams, stageAs: 'subset/*'), path(counts, stageAs: 'counts/*')
    path  fai
    path  sample_table

    output:
    path "virus_fixed_lambda/*", emit: results
    path "versions.yml"        , emit: versions

    when:
    params.run_virus_fixed_lambda

    script:
    def args = task.ext.args ?: ''
    """
    set -euo pipefail
    export MPLCONFIGDIR=\$PWD/.mpl
    mkdir -p virus_fixed_lambda/${contig}

    cat counts/* > contig_counts.tsv

    GLEN=\$(awk -v c="${contig}" 'BEGIN{FS="\\t"} \$1==c {print \$2; exit}' ${fai})
    if [ -z "\${GLEN}" ]; then
        # Not an error. species_composition_viral is shared with other steps and
        # may name a contig this reference does not carry; stopping the whole run
        # over that would be worse than saying so here.
        printf '%s\\n' "Contig ${contig} is not in the reference index, so nothing was called." \\
            > virus_fixed_lambda/${contig}/README.txt
        printf '"%s":\\n    macs2: skipped\\n' "${task.process}" > versions.yml
        exit 0
    fi

    python ${workflow.projectDir}/bin/virus_fixed_lambda.py \\
        --bams subset/*.bam \\
        --sample-table ${sample_table} \\
        --counts contig_counts.tsv \\
        --contig ${contig} \\
        --genome-size "\${GLEN}" \\
        --pre-subset \\
        --qvalue ${params.virus_peaks_qvalue} \\
        --keep-dup ${params.virus_peaks_keep_dup} \\
        --slocal ${params.virus_peaks_slocal} \\
        --llocal ${params.virus_peaks_llocal} \\
        --min-fragments ${params.virus_peaks_min_fragments} \\
        --slop ${params.virus_peaks_slop} \\
        --outdir virus_fixed_lambda/${contig} \\
        ${args}

    SPLIT_ARGS=()
    for f in virus_fixed_lambda/${contig}/${contig}.reproducible.*.bed; do
        [ -e "\$f" ] || continue
        g=\$(basename "\$f" .bed)
        g=\${g#${contig}.reproducible.}
        SPLIT_ARGS+=(--repro "\$g=\$f" --pair "\$g=nulls")
    done

    NULLS=virus_fixed_lambda/${contig}/${contig}.null_union.bed
    if [ "\${#SPLIT_ARGS[@]}" -gt 0 ]; then
        python ${workflow.projectDir}/bin/viral_peak_group_split.py \\
            --contig-length "\${GLEN}" \\
            --neg "nulls=\$NULLS" \\
            "\${SPLIT_ARGS[@]}" \\
            --out virus_fixed_lambda/${contig}/${contig}.group_split \\
            > virus_fixed_lambda/${contig}/${contig}.group_split.txt 2>&1
    else
        printf '%s\\n' \\
          "No group split: no reproducible regions." \\
          > virus_fixed_lambda/${contig}/${contig}.group_split.txt
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        macs2: \$(macs2 --version 2>&1 | sed 's/^macs2 //')
        virus_fixed_lambda.py: \$(python ${workflow.projectDir}/bin/virus_fixed_lambda.py --version)
        viral_peak_group_split.py: \$(python ${workflow.projectDir}/bin/viral_peak_group_split.py --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p virus_fixed_lambda/${contig}
    touch virus_fixed_lambda/${contig}/README.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        macs2: stub
    END_VERSIONS
    """
}
