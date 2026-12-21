/*
 * Module: VIRUS_CONTIG_SUBSET
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.1.0  |  Date: 2026-12-20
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
 *
 * 1.1.0 FRAGMENT-SIZE STRATIFICATION, through task.ext.args.
 * Schwartz et al (EMBO J 2023, doi:10.15252/embj.2023114162) separate two
 * different nucleoprotein species on one viral genome purely by insert
 * length: 139 bp and below for pVII, 137 to 157 bp for nucleosomes. Set it
 * per run in conf/modules.config, for example
 *
 *   withName: VIRUS_CONTIG_SUBSET {
 *       ext.args   = "-e 'abs(tlen) >= 121 && abs(tlen) <= 270'"
 *       ext.prefix = "frag121_270"
 *   }
 *
 * Use abs(tlen), never tlen, so both mates of a pair are kept or dropped
 * together. Filtering one mate leaves the other failing the -f 2 proper-pair
 * requirement downstream, which silently halves the input to the caller.
 *
 * This process does not use ext.prefix; its outputs retain the sample-based
 * filename. Run each fragment class with a distinct --outdir so downstream
 * results from separate classes do not overwrite each other.
 *
 * The Python flags --frag-min / --frag-max on virus_fixed_lambda.py are for
 * running the script standalone on unsubset BAMs. In the Nextflow path the
 * BAMs this process hands on are already subset, so configure the filter here,
 * not there.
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
    def args = task.ext.args ?: ''
    """
    set -euo pipefail
    mkdir -p subset

    # An absent contig is not an error: a run may carry contigs that this
    # sample has no reads on, and the caller reports the empty result.
    if samtools view -H ${bam} | grep -qw "SN:${contig}"; then
        samtools view -b -f 2 -F 2304 ${mapq} ${args} ${bam} ${contig} > subset/${meta.id}.bam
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
