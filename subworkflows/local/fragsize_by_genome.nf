/*
 * Subworkflow: FRAGSIZE_BY_GENOME
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-01
 *
 * Fragment-length distribution on the host and on each viral contig, per
 * sample, with one summary figure. Asks whether MNase is cutting the two
 * genomes differently; the comparison is within each library, so prep and
 * sequencing act on both sides alike.
 *
 * Which contigs are host and which are viral is taken from the parameters the
 * species-composition step already uses, so there is one definition:
 *   host   the regex of the group named by species_composition_host inside
 *          species_composition_groups, minus fragsize_host_exclude
 *   viral  species_composition_viral (comma list)
 *
 * Takes the BAMs straight after MARK_DUPLICATES_PICARD, i.e. duplicate-marked
 * for ALL samples, before DEDUPLICATE_PICARD removes duplicates from controls.
 *
 * A subworkflow, to keep the body of workflow CUTANDRUN under the 65535
 * code-unit limit (see deeptools_heatmaps.nf).
 */

include { FRAGSIZE_BY_GENOME_COUNT } from "../../modules/local/fragsize_by_genome_count"
include { PLOT_FRAGSIZE_BY_GENOME  } from "../../modules/local/python/plot_fragsize_by_genome"

workflow FRAGSIZE_BY_GENOME {
    take:
        ch_markdup_bam   // [ meta, bam ]  duplicate-marked, every sample

    main:
        ch_versions = Channel.empty()

        // "human=^(chr|GL|KI);mycoplasma=^Myco_"  ->  [human: '^(chr|GL|KI)', ...]
        def groups = [:]
        (params.species_composition_groups ?: '').tokenize(';').each { item ->
            def kv = item.split('=', 2)
            if (kv.size() == 2) { groups[kv[0].trim()] = kv[1].trim() }
        }
        def host_regex = groups[params.species_composition_host]
        if (!host_regex) {
            error "fragsize_by_genome: no group named '${params.species_composition_host}' in --species_composition_groups ('${params.species_composition_groups}'), so the host contigs are undefined."
        }
        def viral = (params.species_composition_viral ?: '').toString().replaceAll(/\s/, '')

        // TLEN is only meaningful for paired-end reads
        ch_pe = ch_markdup_bam.filter { meta, bam -> !meta.single_end }

        FRAGSIZE_BY_GENOME_COUNT (
            ch_pe,
            host_regex,
            params.fragsize_host_exclude ?: '',
            viral
        )
        ch_versions = ch_versions.mix(FRAGSIZE_BY_GENOME_COUNT.out.versions.first())

        PLOT_FRAGSIZE_BY_GENOME (
            FRAGSIZE_BY_GENOME_COUNT.out.lenhist.map { it[1] }.collect(),
            file(params.input)
        )
        ch_versions = ch_versions.mix(PLOT_FRAGSIZE_BY_GENOME.out.versions)

    emit:
        lenhist  = FRAGSIZE_BY_GENOME_COUNT.out.lenhist   // [ meta, tsv ]
        summary  = PLOT_FRAGSIZE_BY_GENOME.out.summary
        versions = ch_versions
}
