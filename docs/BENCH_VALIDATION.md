# Lists and genome tracks for bench validation (BENCH_VALIDATION)

Authors: Katharina E. Hayer, co-created with Claude. Version 1.0.0, 2026-12-04.

Writes `04_reporting/for_bench_validation/`: what to take to the bench after a
run (qPCR primer targets, reference sites for a pilot). It selects from results
the pipeline already has and runs no new test.

| File | Content |
| --- | --- |
| `reproducible_peaks/<group>.reproducible_peaks.tsv`, `.bed`, `.tracks.pdf` | Peaks called in at least two replicates of the group and above the paired control replicate in each. Called-in-all first, then strongest first. |
| `<treatment>_vs_<control>/increased_in_<treatment>.tsv`, `.bed`, `.tracks.pdf` | Peaks that went up in the DESeq2 contrast: position, width, nearest gene, distance to its start, promoter / gene body / intergenic, fold changes, reads per replicate. |
| `<treatment>_vs_<control>/decreased_in_<treatment>.*` | The mirror list. |
| `<treatment>_vs_<control>/target_genes_increased_in_<treatment>.tsv` | The increased peaks, one row per nearest gene. |
| `<treatment>_vs_<control>/reproducible_<control>_peaks_with_change.tsv` | Reproducible control peaks with the fold change of the contrast. |
| `all_regions.bed` | Every listed region, to load into the IGV session in `04_reporting/igv`. |
| `README.txt` | Definitions, cautions and the counts of this run. |

## Reading the increased and decreased lists

A contrast is run twice when the run is in Spikein mode: with median-of-ratios
size factors and with spike-in size factors (docs/DESEQ2_SPIKEIN.md).

* `significant_under = median_ratio` or `both`: the peak changes relative to
  the other peaks, whatever the total does.
* `significant_under = spikein_only`: significant only after scaling by the
  spike-in. When nearly all peaks move one way under that scaling, this can be
  a shift of the whole library and not a property of the site.

`priority` 1: significant with median-of-ratios size factors, every treatment
replicate beyond every control replicate, called in every replicate of the
group where it is higher. 2: the same with spike-in size factors only.
3: significant, with a caution; the `caution` column says which.

## Genome tracks

One PDF page per locus, `bench_validation_top_tracks` loci per list. Rows are
the replicates of the treatment, the control and their control antibody, on
ONE y scale so that heights can be compared. They show the pipeline's bigWig
files, so in Spikein mode they carry the spike-in scaling.

## Cautions

1. Sites were chosen because they looked extreme in these libraries; expect a
   smaller effect on new material.
2. `reproducible_<control>_peaks_with_change.tsv` chooses and measures peaks in
   the same control libraries, which biases the fold change towards "lower in
   the treatment". Use it to pick sites, not to count how many go down.
3. Signal over control is compared as reads per million reads in merged peaks,
   as in PEAK_SIGNAL_REPLICATE_QC. This is strict for a target with many reads
   in peaks.

## Parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `run_bench_validation` | `true` | Run the step. |
| `bench_validation_padj` | `0.05` | Adjusted p-value cut-off for the DESeq2 lists. |
| `bench_validation_top_tracks` | `12` | Loci drawn per list. |
| `bench_validation_flank` | `5000` | Base pairs shown on each side of the peak. |

The step also runs without DESeq2 contrasts; it then writes the reproducible
peak lists only. The enrichment annotation uses the separate
`deseq2_interaction_padj` cut-off.

## Standalone use

```
python3 bin/bench_validation.py \
    --counts 03_peak_calling/08_merged_peaks_table/<counts>.tab \
    --presence 03_peak_calling/08_merged_peaks_table/<merged_peaks_table>.txt \
    --samplesheet samplesheet.csv --gtf genes.gtf \
    --deseq 03_peak_calling/09_deseq2_analysis/*/*_results*.csv \
    --size-factors 03_peak_calling/09_deseq2_analysis/*/*_size_factors.tsv \
    --interaction 03_peak_calling/09_deseq2_analysis/*/*_enrichment_interaction.csv \
    --bigwigs <bigwig folder>/*.bigWig \
    --outdir 04_reporting/for_bench_validation
```
Tracks need pyBigWig and matplotlib; without them the tables are still written.
