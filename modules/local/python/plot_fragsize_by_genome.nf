/*
 * Module: PLOT_FRAGSIZE_BY_GENOME
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.1.1  |  Date: 2026-12-18
 *
 * One figure over all samples: fragment-length distribution on host and on
 * each viral contig, a panel per sample group, a line per replicate. Also the
 * summary table (median, size classes, duplicate rate per genome) and the
 * 10 bp histogram behind the figure.
 *
 * Container and venv follow plot_repeat_enrichment.nf: the multiqc image
 * supplies python, matplotlib is pip-installed at runtime.
 *
 * The figure is optional: with no viral contig, or too few fragments, the
 * script writes the tables and says why there is no plot.
 *
 * The host label passed to fragsize_classes.py is the literal 'host', NOT
 * params.species_composition_host: FRAGSIZE_BY_GENOME_COUNT writes 'host' in
 * the genome column for every contig matching the host regex, and the viral
 * contigs keep their own names.
 *
 * 1.1.0 also runs fragsize_classes.py on the same per-sample tables, which
 * costs no second pass over the BAMs: the share of each genome's fragments in
 * each size class, and how much of a class a target carries on the virus
 * relative to its OWN paired control, with the control-against-control spread
 * as the null. See docs/FRAGSIZE_CLASSES.md.
 */
process PLOT_FRAGSIZE_BY_GENOME {
    tag "fragsize_by_genome"
    label 'process_single'

    conda "bioconda::multiqc=1.33"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.33--pyhdfd78af_0' :
        'biocontainers/multiqc:1.33--pyhdfd78af_0' }"

    input:
    path lenhists     // *.fragsize_lenhist.tsv, all samples
    path samplesheet  // for the target-to-control pairing

    output:
    path "fragsize_by_genome.pdf"          , emit: pdf     , optional: true
    path "fragsize_by_genome.png"          , emit: png     , optional: true
    path "fragsize_by_genome.summary.tsv"  , emit: summary
    path "fragsize_by_genome.hist_10bp.tsv", emit: hist
    path "fragsize_classes*"               , emit: classes , optional: true
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    """
    python -m venv .plotenv
    source .plotenv/bin/activate
    python -m pip install --no-cache-dir matplotlib

    python ${workflow.projectDir}/bin/plot_fragsize_by_genome.py \\
        --lenhist *.fragsize_lenhist.tsv \\
        --out-prefix fragsize_by_genome \\
        ${args}

    python ${workflow.projectDir}/bin/fragsize_classes.py \\
        --lenhist *.fragsize_lenhist.tsv \\
        --samplesheet ${samplesheet} \\
        --classes "${params.fragsize_classes}" \\
        --index-key ${params.fragsize_index_key} \\
        --host-label host \\
        --min-fragments ${params.fragsize_min_fragments} \\
        --outdir . ${args2}
    if [ -f README.txt ]; then mv README.txt fragsize_classes_README.txt; fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | grep -E -o "([0-9]{1,}\\.)+[0-9]{1,}")
        matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
        plot_fragsize_by_genome.py: \$(python ${workflow.projectDir}/bin/plot_fragsize_by_genome.py --version)
        fragsize_classes.py: \$(python ${workflow.projectDir}/bin/fragsize_classes.py --version)
    END_VERSIONS
    """

    stub:
    """
    touch fragsize_by_genome.pdf fragsize_by_genome.png fragsize_by_genome.summary.tsv fragsize_by_genome.hist_10bp.tsv
    touch fragsize_classes.composition.tsv fragsize_classes.index.tsv fragsize_classes_README.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
