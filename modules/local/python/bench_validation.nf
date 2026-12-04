/*
 * Module: BENCH_VALIDATION
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-04
 *
 * Lists and genome tracks for follow-up at the bench, in one folder:
 * 04_reporting/for_bench_validation. Per DESeq2 contrast the peaks that went
 * up (and down) with their position and nearest gene, a per-gene table, and
 * one track page per locus; per target group the reproducible peaks.
 * It selects from results the pipeline already has and runs no new test.
 * See docs/BENCH_VALIDATION.md.
 *
 * The pyGenomeTracks container is used because it ships pyBigWig, matplotlib
 * and numpy; pyGenomeTracks itself is not called.
 */
process BENCH_VALIDATION {
    tag "for_bench_validation"
    label 'process_single'

    conda "bioconda::pygenometracks=3.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pygenometracks:3.9--pyhdfd78af_0' :
        'biocontainers/pygenometracks:3.9--pyhdfd78af_0' }"

    input:
    path counts
    path presence
    path samplesheet
    path gtf
    path deseq_files, stageAs: 'deseq/*'
    path bigwigs,     stageAs: 'bigwig/*'

    output:
    path "for_bench_validation", emit: folder
    path "versions.yml"        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    deseq=\$(ls deseq/*_results.csv deseq/*_results_spikein.csv 2>/dev/null || true)
    sizef=\$(ls deseq/*_size_factors.tsv 2>/dev/null || true)
    interaction=\$(ls deseq/*_enrichment_interaction.csv 2>/dev/null || true)
    bws=\$(ls bigwig/*.bigWig bigwig/*.bw 2>/dev/null || true)

    python ${workflow.projectDir}/bin/bench_validation.py \\
        --counts ${counts} \\
        --presence ${presence} \\
        --samplesheet ${samplesheet} \\
        --gtf ${gtf} \\
        --deseq \$deseq \\
        --size-factors \$sizef \\
        --interaction \$interaction \\
        --bigwigs \$bws \\
        --outdir for_bench_validation \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        bench_validation.py: \$(python ${workflow.projectDir}/bin/bench_validation.py --version)
    END_VERSIONS
    """

    stub:
    """
    mkdir -p for_bench_validation
    touch for_bench_validation/README.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
