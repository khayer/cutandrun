/*
 * Subworkflow: REPEAT_MOTIF_CHECK
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.1.0  |  Date: 2026-12-01
 *
 * For every peak set HOMER is run on (merged peaks, and each consensus set):
 *
 *   1. REPEAT_OVERLAP - fraction of HOMER target windows overlapping each
 *      repeat class / family / name, against the same fraction in the HOMER
 *      background.
 *   1b. PLOT_REPEAT_ENRICHMENT - one heatmap of those ratios over all peak
 *      sets (v1.1.0).
 *   2. HOMER_FINDMOTIFSGENOME_NOREPEAT - findMotifsGenome.pl again, with the
 *      flagged repeats removed from BOTH targets and background.
 *
 * Reading the result: a motif that survives step 2 at a similar rank and
 * ratio is not explained by the repeat. A motif that disappears was the
 * repeat. Neither outcome says whether the factor binds the repeat; that is
 * a separate, biological question.
 *
 * Kept as a subworkflow because the body of workflow CUTANDRUN is compiled
 * into one JVM string constant capped at 65535 code units (see
 * deeptools_heatmaps.nf). The call site there is deliberately a few lines.
 *
 * The peak set and its filtered background leave REPEAT_OVERLAP as ONE tuple
 * and are split with multiMap, so the two HOMER inputs cannot drift out of
 * step with each other across peak sets.
 */

include { REPEAT_OVERLAP                                            } from "../../modules/local/python/repeat_overlap"
include { PLOT_REPEAT_ENRICHMENT                                    } from "../../modules/local/python/plot_repeat_enrichment"
include { HOMER_FINDMOTIFSGENOME as HOMER_FINDMOTIFSGENOME_NOREPEAT } from "../../modules/local/homer/findmotifsgenome/main"

workflow REPEAT_MOTIF_CHECK {
    take:
        ch_peak_sets    // [ meta, bed ]  meta.id names the set
        ch_background   // value channel: HOMER -bg BED, or assets/NO_FILE
        ch_fasta        // value channel: genome fasta
        size            // params.homer_motif_size

    main:
        ch_versions = Channel.empty()

        if (!params.repeat_annotation) {
            error "--run_repeat_overlap needs --repeat_annotation: UCSC rmsk.txt.gz, a RepeatMasker .out, or a BED4 named repName#class/family, on the same genome build and contig names as the reference."
        }
        ch_repeats = Channel.fromPath(params.repeat_annotation, checkIfExists: true).collect()

        REPEAT_OVERLAP (
            ch_peak_sets,
            ch_background,
            ch_repeats,
            size,
            params.repeat_filter
        )
        ch_versions = ch_versions.mix(REPEAT_OVERLAP.out.versions)

        // One figure over all peak sets. The logs travel with the tables so
        // the column headers can show the exact number of target windows.
        PLOT_REPEAT_ENRICHMENT (
            REPEAT_OVERLAP.out.enrichment.map { it[1] }
                .mix(REPEAT_OVERLAP.out.log.map { it[1] })
                .collect()
        )
        ch_versions = ch_versions.mix(PLOT_REPEAT_ENRICHMENT.out.versions)

        REPEAT_OVERLAP.out.norepeat
            .multiMap { meta, bed, bg ->
                peaks: [ meta, bed ]
                bg:    bg
            }
            .set { ch_norepeat }

        HOMER_FINDMOTIFSGENOME_NOREPEAT (
            ch_norepeat.peaks,
            ch_fasta,
            size,
            ch_norepeat.bg
        )
        ch_versions = ch_versions.mix(HOMER_FINDMOTIFSGENOME_NOREPEAT.out.versions)

    emit:
        enrichment = REPEAT_OVERLAP.out.enrichment              // [ meta, tsv ]
        overlap_log = REPEAT_OVERLAP.out.log                    // [ meta, log ]
        heatmap    = PLOT_REPEAT_ENRICHMENT.out.pdf             // pdf, absent in genomic background mode
        motifs     = HOMER_FINDMOTIFSGENOME_NOREPEAT.out.motifs // [ meta, dir ]
        versions   = ch_versions
}
