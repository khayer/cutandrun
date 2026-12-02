/*
 * Subworkflow: SPIKEIN_QC
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-02
 *
 * Quality control of the spike-in, run on every sample. It reports and warns;
 * it does not change any scale factor. The checks follow the recommendations
 * of Patel et al. 2024, "The Wild West of spike-in normalization"
 * (Nat Biotechnol 42:1343), as far as they apply to CUT&RUN with a DNA
 * spike-in, where there is no input sample:
 *   - spike-in to target ratio per sample, and its spread within each group
 *   - how many spike-in pairs survive a MAPQ filter and are not also aligned
 *     to the target genome (the pipeline aligns the two genomes separately)
 *   - optionally, reads from barcoded spike-in nucleosomes as a second,
 *     independent reference
 *
 * A subworkflow, to keep the body of workflow CUTANDRUN under the 65535
 * code-unit limit (see deeptools_heatmaps.nf).
 */

include { SPIKEIN_COUNT            } from "../../modules/local/spikein_count"
include { NUCLEOSOME_SPIKEIN_COUNT } from "../../modules/local/nucleosome_spikein_count"
include { SPIKEIN_QC_REPORT        } from "../../modules/local/python/spikein_qc_report"

workflow SPIKEIN_QC {
    take:
        ch_spikein_bam   // [ meta, bam ]  bowtie2 output on the spike-in genome, unfiltered
        ch_target_bam    // [ meta, bam ]  bowtie2 output on the target genome, unfiltered
        ch_reads         // [ meta, [ fastq ] ]  trimmed reads

    main:
        ch_versions = Channel.empty()

        // pair the two alignments of each sample; proper pairs need paired-end reads
        ch_pair = ch_spikein_bam
            .filter { meta, bam -> !meta.single_end }
            .map { meta, bam -> [ meta.id, meta, bam ] }
            .join ( ch_target_bam.map { meta, bam -> [ meta.id, bam ] } )
            .map { id, meta, sbam, tbam -> [ meta, sbam, tbam ] }

        SPIKEIN_COUNT ( ch_pair, params.spikein_qc_min_mapq )
        ch_versions = ch_versions.mix(SPIKEIN_COUNT.out.versions.first())

        ch_nuc = Channel.value( file("$projectDir/assets/NO_FILE") )
        if (params.spikein_nucleosome_seqs) {
            NUCLEOSOME_SPIKEIN_COUNT (
                ch_reads,
                file(params.spikein_nucleosome_seqs, checkIfExists: true)
            )
            ch_versions = ch_versions.mix(NUCLEOSOME_SPIKEIN_COUNT.out.versions.first())
            ch_nuc = NUCLEOSOME_SPIKEIN_COUNT.out.counts.map { it[1] }.collect()
        }

        SPIKEIN_QC_REPORT (
            SPIKEIN_COUNT.out.counts.map { it[1] }.collect(),
            ch_nuc
        )
        ch_versions = ch_versions.mix(SPIKEIN_QC_REPORT.out.versions)

    emit:
        samples  = SPIKEIN_QC_REPORT.out.samples
        groups   = SPIKEIN_QC_REPORT.out.groups
        warnings = SPIKEIN_QC_REPORT.out.warnings
        versions = ch_versions
}
