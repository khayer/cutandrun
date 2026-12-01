# DESeq2 peak contrasts with spike-in size factors

Katharina E. Hayer, co-created with Claude | v1.0.0 | 2026-12-01

## Why

`DESEQ2_PEAK_ANALYSIS` runs `DESeq()` with the default median-of-ratios size
factors. That method assumes most peaks do not change and rescales every
sample so the typical peak has a fold change of zero. A treatment that moves
all peaks together is normalised away, so an empty `_significant.csv` cannot
tell "no change" from "everything changed by the same factor".

In `Spikein` normalisation mode every contrast is now run a second time with
size factors taken from the spike-in alignment:

    size factor = spike-in aligned reads / geometric mean of spike-in aligned reads

A sample with fewer spike-in reads for its depth is scaled up, the same
direction as the bigWig spike-in factor. Target-genome totals are not used, so
viral load does not enter.

## Switching it off

On by default in `Spikein` mode. `--deseq2_spikein_size_factors false` restores
the previous behaviour exactly. Outside `Spikein` mode nothing changes.

## Output

Same folder as before, `03_peak_calling/09_deseq2_analysis/<treatment>_vs_<control>/`.
The existing files are unchanged. Added:

| file | content |
|---|---|
| `<prefix>_global_shift.tsv` | **read this first.** One row per normalisation: median log2 fold change, percent of peaks below zero, significant up and down |
| `<prefix>_size_factors.tsv` | per sample: spike-in reads, both size factors, counts in peaks, counts in peaks per 1000 spike-in reads |
| `<prefix>_results_spikein.csv` | full results with spike-in size factors |
| `<prefix>_significant_spikein.csv` | padj < 0.05 |
| `<prefix>_ma_plot_spikein.pdf` / `.png` | MA plot with the median fold change drawn |
| `<prefix>_spikein_FAILED.txt` | only if the second analysis failed; the first is unaffected |

## Reading `_global_shift.tsv`

- `median_log2FC` under `spikein` near 0: no global change.
- Clearly above or below 0 with most peaks on one side: a global change, if
  the assumptions below hold.
- `log2_offset_expected_from_size_factors` and `log2_offset_observed` should
  agree closely. The two analyses differ by one constant per contrast, and
  that constant is computable from the size factors alone. A mismatch means
  something other than normalisation differs.
- With a global shift, "significant" under `spikein` mostly restates the
  shift. Use the median and the MA plot, not the count of significant peaks.

## What it assumes

The same amount of spike-in DNA reached every reaction, and the same number of
cells went in. For E. coli carry-over from pA/G-MNase that means the same
enzyme lot and volume per sample. If either is false, the shift is an artefact
of that and the median-of-ratios result is the safer one. Two replicates per
group also means the spike-in read counts themselves are a large part of the
between-replicate variance.

The second analysis reports what happens AT the tested peaks. It says nothing
about reads outside them; a rise in background shows up in
`counts_in_peaks_per_1000_spikein` staying level while total yield rises.

## Contigs left out, and gene names (v1.1, 2026-12-01)

Both apply to the median-of-ratios and the spike-in analysis alike.

- `--deseq2_exclude_contigs` (regular expression) drops peaks on unplaced, random,
  alt and fix scaffolds, chrM and chrEBV before testing. Viral contigs are kept.
  In the first real contrast the two most significant peaks sat on `KI270467.1`.
  What was dropped is listed per contig in `<prefix>_excluded_contigs.tsv`.
  `--deseq2_exclude_contigs null` tests every contig, as before.
- `nearest_gene` was NA for every peak when the annotation was a GTF, because only
  the GFF3 fields (`gene`, `Name`, `locus_tag`, `ID`) were read. The label is now
  the first of `gene_name`, `gene`, `Name`, `locus_tag`, `gene_id`, `ID` with a value.

Leaving contigs out changes `peaks_tested` and, slightly, the median-of-ratios
size factors, so numbers differ a little from runs made before this change.

## Tested

The Nextflow wiring ran in four configurations with a stand-in `Rscript`
(spike-in on, option off, no spike-in metadata, stub). The R code was
syntax-checked with a tree-sitter R grammar. **It was not executed in R** when
written; confirm the first real run against `_spikein_FAILED.txt`.
