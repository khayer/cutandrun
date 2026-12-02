/*
 * Module: SPIKEIN_COUNT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-02
 *
 * Counts spike-in read pairs per sample three ways, from the unfiltered
 * bowtie2 output for the spike-in and for the target genome:
 *   spikein_pairs        concordant pairs on the spike-in genome. This is the
 *                        number the pipeline scales by (bt2_total_aligned).
 *   spikein_pairs_mapq   the same with read 1 at MAPQ >= min_mapq
 *   cross_mapped_pairs   pairs that are concordant on BOTH genomes
 *   spikein_pairs_clean  MAPQ-filtered pairs that do not also align to the target
 * The two genomes are aligned separately in this pipeline, so a pair can be
 * counted on both. Patel et al. 2024 (Nat Biotechnol 42:1343) recommend one
 * merged genome with primary alignments at MAPQ > 10; this module measures
 * what that would change without touching the alignment.
 * Read 1 of each proper pair is counted (-f 66 -F 2308).
 */
process SPIKEIN_COUNT {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.19.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.19.2--h50ea8bc_0' :
        'biocontainers/samtools:1.19.2--h50ea8bc_0' }"

    input:
    tuple val(meta), path(spikein_bam, stageAs: 'spikein/*'), path(target_bam, stageAs: 'target/*')
    val   min_mapq

    output:
    tuple val(meta), path("*.spikein_counts.tsv"), emit: counts
    path  "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def role   = meta.is_control ? 'control' : 'target'
    """
    samtools view -@ ${task.cpus} -f 66 -F 2308 ${spikein_bam} | cut -f 1,5 > spikein_names.txt

    samtools view -@ ${task.cpus} -f 66 -F 2308 ${target_bam} | cut -f 1,5 \\
        | awk -v q=${min_mapq} -v s='${meta.id}' -v g='${meta.group}' -v r='${role}' '
            BEGIN { FS = "\\t"; OFS = "\\t" }
            NR == FNR { m[\$1] = \$2; raw++; if (\$2 >= q) mq++; next }
            { t++; if (\$2 >= q) tq++
              if (\$1 in m) { x++; if (m[\$1] >= q) xq++ } }
            END {
                print "sample", "group", "role", "spikein_pairs", "spikein_pairs_mapq", "cross_mapped_pairs", "spikein_pairs_clean", "target_pairs", "target_pairs_mapq", "min_mapq"
                print s, g, r, raw + 0, mq + 0, x + 0, mq - xq, t + 0, tq + 0, q
            }' spikein_names.txt - > ${prefix}.spikein_counts.tsv
    rm -f spikein_names.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tgroup\\trole\\tspikein_pairs\\tspikein_pairs_mapq\\tcross_mapped_pairs\\tspikein_pairs_clean\\ttarget_pairs\\ttarget_pairs_mapq\\tmin_mapq\\n' > ${prefix}.spikein_counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
