/*
 * Module: VIRUS_CONTIG_SUBSET
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-17
 *
 * Keeps one sample's proper pairs on ONE contig, for VIRUS_FIXED_LAMBDA.
 *
 * Subsetting, not re-aligning: the reads kept are those that already won
 * competitive assignment against the whole combined reference. Re-aligning to
 * a virus-only index would let host reads with partial similarity force-map
 * onto a small genome with nothing to compete against, trading a background
 * problem for an assignment problem.
 *
 * The BAM must be the duplicate-MARKED one for every sample, controls
 * included. With dedup_target_reads = false the pipeline dedups controls only,
 * so a markdup target against a dedup control compares a library with its
 * duplicates against one without - measured at 53% on one Ad5 library, which
 * inverts the comparison before any peak is called. MACS2 --keep-dup then
 * discards duplicates on both sides equally.
 */
process VIRUS_CONTIG_SUBSET {
    tag "${meta.id} ${contig}"
    label 'process_low'

    conda "bioconda::samtools=1.19.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.19.2--h50ea8bc_0' :
        'biocontainers/samtools:1.19.2--h50ea8bc_0' }"

    input:
    tuple val(meta), path(bam), path(bai), val(contig)
    val   min_mapq

    output:
    tuple val(contig), path("subset/${meta.id}.bam"), path("${meta.id}.count.tsv"), emit: bam
    path  "versions.yml"                                                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def mapq = min_mapq ? "-q ${min_mapq}" : ''
    """
    set -euo pipefail
    mkdir -p subset

    # An absent contig is not an error: a run may carry contigs that this
    # sample has no reads on, and the caller reports the empty result.
    if samtools view -H ${bam} | grep -qw "SN:${contig}"; then
        samtools view -b -f 2 -F 2304 ${mapq} ${bam} ${contig} > subset/${meta.id}.bam
    else
        samtools view -H ${bam} | samtools view -b -o subset/${meta.id}.bam -
    fi

    printf '%s\\t%s\\n' "${meta.id}" "\$(samtools view -c -f 64 subset/${meta.id}.bam)" > ${meta.id}.count.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/^samtools //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p subset
    touch subset/${meta.id}.bam
    printf '%s\\t0\\n' "${meta.id}" > ${meta.id}.count.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
