/*
 * Subworkflow: VIRAL_CONTIG_WF
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 2.0.0  |  Date: 2026-12-17
 *
 * The two things worth doing on a viral contig, each on its own switch:
 *
 *   run_viral_window_db      windowed differential coverage (edgeR)
 *   run_virus_fixed_lambda   MACS2 with the genome size set to the contig,
 *                            WITH its control-against-control and swapped
 *                            comparisons, which is the only form in which a
 *                            peak call on a small genome is readable
 *
 * Both take the same inputs, so they share a subworkflow; that also keeps two
 * more calls out of the main workflow body, which is near the JVM method size
 * limit. Windowed counts are the method to trust when the two disagree: a peak
 * caller has no model of how much coverage varies between replicates by
 * chance, and that is the dominant signal here.
 *
 * Windowed differential coverage on one or more viral contigs, as an
 * alternative to peak calling on a small genome.
 *
 * Measured on the C14 Ad5 data: MACS2 called 23 peaks between two replicates
 * of the same IgG control, against 15-21 for the real comparisons, and 14 of
 * 18 "reproducible" target peaks were also called by IgG vs IgG. A peak caller
 * has no model of how much coverage varies between replicates by chance, and
 * on a 36 kb contig at ~24,000x that variation is the dominant signal. This
 * counts windows and lets edgeR estimate that variation from the replicates.
 * See claude/weitzman-jack/ad5_peak_calling_limit.md.
 */

include { VIRAL_WINDOW_COUNTS  } from "../../modules/local/viral_window_counts"
include { VIRAL_WINDOW_DB      } from "../../modules/local/r/viral_window_db/main"
include { VIRUS_CONTIG_SUBSET  } from "../../modules/local/virus_contig_subset"
include { VIRUS_FIXED_LAMBDA   } from "../../modules/local/python/virus_fixed_lambda"
include { VIRAL_VPLOT          } from "../../modules/local/python/viral_vplot"

workflow VIRAL_CONTIG_WF {
    take:
        ch_bam_bai   // [ meta, bam, bai ] every sample, targets and controls
        ch_markdup_bam_bai // duplicate-marked BAMs, before physical deduplication
        ch_fai       // PREPARE_GENOME.out.fai

    main:
        ch_versions = Channel.empty()
        ch_fai_one  = ch_fai.map { it instanceof List ? it[-1] : it }.first()

        if (params.run_viral_window_db && !params.viral_db_contigs) {
            error "run_viral_window_db needs --viral_db_contigs"
        }
        if (params.run_viral_window_db && !params.viral_db_container) {
            error "run_viral_window_db needs --viral_db_container (an image with edgeR)"
        }
        def peak_contigs = params.virus_peaks_contigs ?: params.species_composition_viral
        if ((params.run_virus_fixed_lambda || params.run_viral_vplot) && !peak_contigs) {
            error "Viral peak calling and V-plots need --virus_peaks_contigs (or --species_composition_viral)"
        }
        if (params.run_virus_fixed_lambda && !params.run_mark_dups) {
            error "run_virus_fixed_lambda needs run_mark_dups so targets and controls are both duplicate-marked"
        }

        // One ordered list of every sample, so the count columns and the
        // sample table cannot drift out of step.
        ch_bam_bai
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .map { rows ->
                def metas  = rows.collect { it[0] }
                def bams   = rows.collect { it[1] }
                def bais   = rows.collect { it[2] }
                def names  = metas.collect { it.id }
                def lines  = ["sample\tgroup\tis_control\tcontrol_group"]
                metas.each { m ->
                    lines << [ m.id,
                               m.group,
                               m.is_control ? 1 : 0,
                               m.is_control ? '' : (m.control_group ?: '') ].join('\t')
                }
                [ bams, bais, names, lines.join('\n') ]
            }
            .set { ch_all_samples }

        // As a FILE, not a value: interpolating it into a heredoc would put a
        // line at column 0 in the script block and stop Nextflow dedenting it.
        ch_sample_table = ch_all_samples
            .map { it[3] + '\n' }
            .collectFile(name: 'viral_sample_table.tsv')

        // ---- contig-subset BAMs: shared by the fixed-lambda call and the V-plots --
        // The subset runs if EITHER consumer is on. V-plots are on by default and
        // the peak calling is not, so without the || the default path would do the
        // subsetting for nobody - or, worse, the V-plots would silently not run.
        if (params.run_virus_fixed_lambda || params.run_viral_vplot) {
            ch_peak_contigs = Channel.from(peak_contigs.split(',').collect { it.trim() }.findAll { it })

            VIRUS_CONTIG_SUBSET ( ch_markdup_bam_bai.combine(ch_peak_contigs), params.virus_peaks_min_mapq )
            ch_versions = ch_versions.mix(VIRUS_CONTIG_SUBSET.out.versions.first())

            // ---- MACS2 with a fixed lambda, and the nulls that make it readable ----
            if (params.run_virus_fixed_lambda) {
                VIRUS_FIXED_LAMBDA (
                    VIRUS_CONTIG_SUBSET.out.bam
                        .groupTuple(by: 0)
                        .map { contig, bams, counts -> [ contig, bams.flatten(), counts.flatten() ] },
                    ch_fai_one,
                    ch_sample_table
                )
                ch_versions = ch_versions.mix(VIRUS_FIXED_LAMBDA.out.versions.first())
            }

            // ---- V-plots: protection against over-fragmentation ----------------
            // Grouped the same way, dropping the count files, which this step does
            // not read. A process output can feed more than one consumer in DSL2,
            // so grouping twice from the same .out is fine.
            if (params.run_viral_vplot) {
                VIRAL_VPLOT (
                    VIRUS_CONTIG_SUBSET.out.bam
                        .groupTuple(by: 0)
                        .map { contig, bams, counts -> [ contig, bams.flatten() ] },
                    ch_fai_one
                )
                ch_versions = ch_versions.mix(VIRAL_VPLOT.out.versions.first())
            }
        }

        // ---- windowed differential coverage (edgeR) ----------------------------
        if (params.run_viral_window_db) {
            ch_contigs = Channel.from(params.viral_db_contigs.split(',').collect { it.trim() }.findAll { it })

            VIRAL_WINDOW_COUNTS (
                ch_contigs,
                // SAMTOOLS_FAIDX emits [meta, fai], so PREPARE_GENOME.out.fasta_index
                // is a tuple, not a bare path. ch_fai_one accepts either shape.
                ch_fai_one,
                // toSortedList already yields a VALUE channel holding one list,
                // so these need neither .collect() (which would wrap the list in a
                // second list) nor .first() (which warns that it is useless here).
                ch_all_samples.map { it[0] },
                ch_all_samples.map { it[1] },
                ch_all_samples.map { it[2] },
                ch_sample_table,
                params.viral_db_window,
                params.viral_db_step,
                params.viral_db_min_mapq
            )
            ch_versions = ch_versions.mix(VIRAL_WINDOW_COUNTS.out.versions)

            ch_contrasts = params.viral_db_contrasts
                ? Channel.fromPath(params.viral_db_contrasts, checkIfExists: true).collect()
                : Channel.value(file("${projectDir}/assets/NO_FILE"))

            VIRAL_WINDOW_DB (
                VIRAL_WINDOW_COUNTS.out.counts,
                ch_contrasts,
                params.viral_db_fdr,
                params.viral_db_merge_gap,
                params.viral_db_min_count,
                params.viral_db_norm
            )
        }

    emit:
        versions = ch_versions
}
