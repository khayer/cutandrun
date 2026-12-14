/*
 * Subworkflow: BENCH_VALIDATION_LISTS
 * Authors: Katharina E. Hayer, co-created with Claude
 * Version: 1.0.0  |  Date: 2026-12-04
 *
 * Collects what BENCH_VALIDATION needs. Kept out of the main workflow body
 * because of the JVM method size limit there. The DESeq2 files may be absent
 * (run_deseq2_peak_analysis = false): the reproducible peak lists are still
 * written.
 */

include { BENCH_VALIDATION } from "../../modules/local/python/bench_validation"
include { VIRAL_GENOME_TRACKS } from "../../modules/local/python/viral_genome_tracks"
include { SPLICE_SITE_PROFILE } from "../../modules/local/python/splice_site_profile"

workflow BENCH_VALIDATION_LISTS {
    take:
    counts_table     // [ meta, multiBamSummary raw counts ]
    presence_table   // merged_peaks_table.txt
    gtf              // gtf file
    deseq_files      // channel of DESeq2 result / size factor files; may be empty
    bigwigs          // [ meta, bigWig ] per sample

    main:
    ch_deseq   = deseq_files.collect().ifEmpty( file("${projectDir}/assets/NO_FILE") )
    ch_bigwigs = bigwigs.map { it[1] }.collect().ifEmpty( file("${projectDir}/assets/NO_FILE") )

    BENCH_VALIDATION (
        counts_table.map { it[1] },
        presence_table,
        file(params.input),
        gtf,
        ch_deseq,
        ch_bigwigs
    )

    // 2026-12-07: whole-genome tracks for the viral contigs. Called here because it
    // needs the same inputs and the main workflow body has no room for another call.
    VIRAL_GENOME_TRACKS ( file(params.input), gtf, ch_bigwigs )

    // 2026-12-14: signal across exon-intron junctions of internal exons. Same inputs,
    // and the main workflow body has no room for another call.
    splice_reference_is_file = params.splice_profile_reference && file(params.splice_profile_reference).exists() ? true : false
    splice_reference_bw = splice_reference_is_file ? file(params.splice_profile_reference) : file("${projectDir}/assets/NO_FILE")
    SPLICE_SITE_PROFILE ( file(params.input), gtf, ch_bigwigs, splice_reference_is_file, splice_reference_bw )

    emit:
    folder   = BENCH_VALIDATION.out.folder
    versions = BENCH_VALIDATION.out.versions.mix(VIRAL_GENOME_TRACKS.out.versions, SPLICE_SITE_PROFILE.out.versions)
}
