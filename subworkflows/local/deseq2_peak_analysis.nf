/*
 * Subworkflow: DESeq2 Peak Differential Analysis
 * Performs DESeq2 differential abundance testing on peak data
 *
 * 2026-12-01 (Katharina E. Hayer, co-created with Claude): every contrast is
 * also run with spike-in size factors when the run is in Spikein mode
 * (params.deseq2_spikein_size_factors, default true). The default
 * median-of-ratios normalisation cannot see a change that moves all peaks
 * together; the spike-in version can. Its files carry the suffix _spikein and
 * the original outputs are unchanged. See docs/DESEQ2_SPIKEIN.md.
 */

include { DESEQ2_PEAK_ANALYSIS } from "../../modules/local/r/deseq2_peak_analysis/main"
include { DESEQ2_ENRICHMENT_INTERACTION } from "../../modules/local/r/deseq2_enrichment_interaction/main"

workflow DESEQ2_PEAK_DIFF_ANALYSIS {
    take:
    counts_table_channel
    gtf_file
    spikein_metadata   // [ meta, bowtie2 spike-in csv ] per sample; may be empty

    main:
    ch_versions = Channel.empty()

    // Extract table file from channel
    counts_table_channel
        .map { meta, table -> table }
        .set { counts_table }

    // Parse contrasts file
    if (!params.deseq2_contrasts) {
        error "run_deseq2_peak_analysis=true requires --deseq2_contrasts file"
    }

    def deseq2_contrasts = []
    def contrasts_file = file(params.deseq2_contrasts)
    if (!contrasts_file.exists()) {
        error "deseq2_contrasts file not found: ${params.deseq2_contrasts}"
    }

    contrasts_file.readLines().eachWithIndex { line, idx ->
        def trimmed = line.trim()
        if (!trimmed || trimmed.startsWith("#")) {
            return
        }

        def fields = trimmed.split(/\t/)
        if (fields.size() < 2) {
            error "Invalid deseq2_contrasts row ${idx+1}: '${line}'\nExpected TSV format: treatment_group control_group\nExample: RAD51_B02_26 RAD51_DMSO_26"
        }

        def treatment_group = fields[0].trim()
        def control_group = fields[1].trim()

        deseq2_contrasts << [
            id: "${treatment_group}_vs_${control_group}",
            treatment: treatment_group,
            control: control_group
        ]
    }

    if (!deseq2_contrasts.isEmpty()) {
        log.info "DESeq2: Processing ${deseq2_contrasts.size()} contrast(s)"

        Channel
            .fromList(deseq2_contrasts)
            .combine(counts_table)
            .map { contrast, table ->
                def meta = [
                    id: contrast.id,
                    treatment: contrast.treatment,
                    control: contrast.control
                ]
                [meta, table, file("${params.outdir}/03_peak_calling/04_called_peaks/macs2")]
            }
            .set { ch_deseq2_inputs }

        // sample<TAB>spike-in aligned reads, one line per sample. A VALUE
        // channel, so every contrast gets it; falls back to NO_FILE when there
        // is no spike-in alignment or the option is off, and the module then
        // runs exactly as before.
        ch_spikein_table = Channel.value(file("${projectDir}/assets/NO_FILE"))
        if (params.deseq2_spikein_size_factors && params.normalisation_mode == "Spikein") {
            ch_spikein_table = spikein_metadata
                .splitCsv(header: true, sep: ",")
                .map { row -> "${row[0].id}\t${row[1].bt2_total_aligned}\n" }
                .collectFile(name: "spikein_reads.tsv", sort: true)
                .ifEmpty(file("${projectDir}/assets/NO_FILE"))
                .first()
        }

        DESEQ2_PEAK_ANALYSIS (
            ch_deseq2_inputs,
            gtf_file,
            file(params.input),
            ch_spikein_table
        )
        ch_versions = ch_versions.mix(DESEQ2_PEAK_ANALYSIS.out.versions)

        // 2026-12-04: the same contrasts, asking instead whether the peak's
        // enrichment OVER ITS CONTROL ANTIBODY changes. Runs here rather than in
        // the main workflow body, which is at the JVM method size limit.
        DESEQ2_ENRICHMENT_INTERACTION (
            ch_deseq2_inputs,
            gtf_file,
            file(params.input)
        )
        ch_versions = ch_versions.mix(DESEQ2_ENRICHMENT_INTERACTION.out.versions)
    }

    emit:
    results = DESEQ2_PEAK_ANALYSIS.out.results
    significant = DESEQ2_PEAK_ANALYSIS.out.significant
    bedgraph = DESEQ2_PEAK_ANALYSIS.out.bedgraph
    volcano_plot = DESEQ2_PEAK_ANALYSIS.out.volcano_plot
    ma_plot = DESEQ2_PEAK_ANALYSIS.out.ma_plot
    interaction = DESEQ2_ENRICHMENT_INTERACTION.out.results
    // files BENCH_VALIDATION reads (2026-12-04): both result tables and the size factors
    bench_files = DESEQ2_PEAK_ANALYSIS.out.results
        .mix(DESEQ2_PEAK_ANALYSIS.out.spikein_results, DESEQ2_PEAK_ANALYSIS.out.size_factors,
             DESEQ2_ENRICHMENT_INTERACTION.out.results)
        .map { it[1] }
    versions = ch_versions
}
