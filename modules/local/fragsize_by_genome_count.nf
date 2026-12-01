/*
 * Module: FRAGSIZE_BY_GENOME_COUNT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-01
 *
 * Fragment-length histogram per genome (host, and each viral contig) for one
 * sample, from its duplicate-MARKED BAM. One pass over the BAM.
 *
 *   fragment   read 1 of a proper pair; secondary and supplementary excluded
 *   length     abs(TLEN)
 *   output     sample, group, role, genome, length, n_nondup, n_dup
 *
 * Duplicates are kept apart, not dropped, so the plot can be made either way
 * and the duplicate rate per genome falls out of the same table. The flag is
 * read as int(flag/1024)%2 because plain awk has no and().
 *
 * The BAM must be the markdup one for every sample, controls included: the
 * deduplicated control BAMs have had their duplicates physically removed and
 * would report a duplicate rate of zero.
 */
process FRAGSIZE_BY_GENOME_COUNT {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::samtools=1.19.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.19.2--h50ea8bc_0' :
        'biocontainers/samtools:1.19.2--h50ea8bc_0' }"

    input:
    tuple val(meta), path(bam)
    val   host_regex     // contigs counted as host, e.g. ^(chr|GL|KI)
    val   host_exclude   // host contigs to leave out, e.g. ^(chrM|chrEBV)$
    val   viral_contigs  // comma list, each reported under its own name

    output:
    tuple val(meta), path("*.fragsize_lenhist.tsv"), emit: lenhist
    path  "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def role   = meta.is_control ? 'control' : 'target'
    """
    samtools view -@ ${task.cpus} -f 66 -F 2304 ${bam} \\
        | awk -v inc='${host_regex}' -v exc='${host_exclude}' -v vir='${viral_contigs}' \\
              -v s='${meta.id}' -v g='${meta.group}' -v r='${role}' '
            BEGIN { FS = "\\t"; OFS = "\\t"; nv = split(vir, a, ","); for (i = 1; i <= nv; i++) if (a[i] != "") isvir[a[i]] = 1
                    print "sample", "group", "role", "genome", "length", "n_nondup", "n_dup" }
            {
                c = \$3
                if (c in cls) gen = cls[c]
                else {
                    if (c in isvir) gen = c
                    else if (c ~ inc && (exc == "" || c !~ exc)) gen = "host"
                    else gen = ""
                    cls[c] = gen
                }
                if (gen == "") next
                t = \$9; if (t < 0) t = -t
                if (t == 0) next
                seen[gen] = 1
                if (int(\$2 / 1024) % 2 == 1) d[gen, t]++; else n[gen, t]++
                if (t > mx) mx = t
            }
            END {
                for (gen in seen) for (t = 1; t <= mx; t++)
                    if (((gen, t) in n) || ((gen, t) in d)) print s, g, r, gen, t, n[gen, t] + 0, d[gen, t] + 0
            }' > ${prefix}.fragsize_lenhist.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tgroup\\trole\\tgenome\\tlength\\tn_nondup\\tn_dup\\n' > ${prefix}.fragsize_lenhist.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
