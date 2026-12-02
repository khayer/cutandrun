/*
 * Module: NUCLEOSOME_SPIKEIN_COUNT
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-02
 *
 * Optional. Counts reads from barcoded spike-in nucleosomes, which carry
 * synthetic DNA and align to neither the target nor the spike-in genome.
 * Read 1 of each sample is searched for every sequence in a two-column file
 * (name <TAB> sequence, no header), in both orientations. A sequence can be a
 * stretch shared by all spike-in nucleosomes or a single barcode with enough
 * flank to be unique. No sequences ship with the pipeline.
 */
process NUCLEOSOME_SPIKEIN_COUNT {
    tag "$meta.id"
    label 'process_low'

    conda "conda-forge::gawk=5.1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gawk:5.1.0' :
        'biocontainers/gawk:5.1.0' }"

    input:
    tuple val(meta), path(reads)
    path  seqs

    output:
    tuple val(meta), path("*.nucleosome_spikein.tsv"), emit: counts
    path  "versions.yml"                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def r1     = reads instanceof List ? reads[0] : reads
    """
    gzip -cdf ${r1} | awk -v s='${meta.id}' '
        function rc(x,   i, o, c) { o = ""; for (i = length(x); i >= 1; i--) { c = substr(x, i, 1)
            o = o (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : c == "T" ? "A" : "N") } return o }
        BEGIN { FS = "\\t"; OFS = "\\t" }
        NR == FNR { if (\$1 != "" && \$2 != "") { k++; name[k] = \$1; fw[k] = toupper(\$2); rv[k] = rc(toupper(\$2)) } next }
        FNR % 4 == 2 { n++; for (i = 1; i <= k; i++) if (index(\$0, fw[i]) || index(\$0, rv[i])) c[i]++ }
        END { print "sample", "sequence_name", "reads", "total_reads"
              for (i = 1; i <= k; i++) print s, name[i], c[i] + 0, n + 0 }' ${seqs} - > ${prefix}.nucleosome_spikein.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gawk: \$(awk -Wversion 2>/dev/null | head -n 1 | sed 's/GNU Awk //; s/,.*//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tsequence_name\\treads\\ttotal_reads\\n' > ${prefix}.nucleosome_spikein.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gawk: stub
    END_VERSIONS
    """
}
