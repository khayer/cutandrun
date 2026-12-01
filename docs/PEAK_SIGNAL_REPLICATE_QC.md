# Replicate QC on signal at peaks

Katharina E. Hayer, co-created with Claude | v1.0.0 | 2026-12-01

## Why a third replicate measure

| measure | where | weakness |
|---|---|---|
| deepTools correlation and PCA | `04_reporting/deeptools_qc/` | 500 bp bins over the whole genome. At a FRiP of a few percent that is almost all background, so replicates agree whether or not their peaks do |
| upset plots, peak reproducibility | `04_reporting/consensus_upset_plots/`, MultiQC | overlap of thresholded lists. A peak just over the cutoff in one replicate and just under in the other is a miss |
| **this step** | `04_reporting/peak_signal_replicate_qc/` | signal at the peaks themselves, and against the IgG |

On by default; `--run_peak_signal_qc false` switches it off. It reads two
tables the pipeline already writes (counts over the merged peaks, and which
sample called which peak), so it costs no pass over the BAMs. Peaks on contigs
matching `homer_background_exclude` (viral, decoys, chrM) are left out.

## Output

| file | content |
|---|---|
| `peak_signal_qc.replicate_summary.tsv` | **read this first**; one row per target group |
| `peak_signal_qc.correlation_heatmap.pdf` / `.png` | Spearman on counts at the merged peaks, all samples, ordered by average-linkage clustering with the tree drawn |
| `peak_signal_qc.pca.pdf` / `.png` | PCA of log2(CPM + 1); replicates of a group are joined to their centre |
| `peak_signal_qc.correlation_matrix.tsv`, `peak_signal_qc.pca.tsv` | the numbers behind the two figures |

## Reading `replicate_summary.tsv`

Each row uses the group's OWN peaks: merged peaks called in at least one of
its replicates.

| column | meaning |
|---|---|
| `pct_in_all_replicates` | the list-overlap number, for reference |
| `within_group_spearman` | replicate vs replicate, raw signal at those peaks |
| `vs_control_spearman` | the group's replicates vs its IgG, same peaks |
| `enrichment_spearman` | replicate vs replicate on log2(target / IgG) |

- **`within_group_spearman` is not informative alone.** Raw signal at peaks
  correlates between any two libraries, IgG included, because open chromatin
  and mappability are shared. It only means something where it clearly exceeds
  `vs_control_spearman`.
- **`enrichment_spearman` is the number that can come back near zero.** It
  removes what the IgG also shows. High: the group's peaks carry reproducible
  signal over background. Near zero or negative: they do not.
- It is a conservative number. The peaks were called on these same libraries,
  so a peak called in one replicate only has, by selection, more signal there,
  which pulls the correlation down and can make it negative.

On the synthetic test (three groups against one IgG):

| group | made as | within | vs control | enrichment |
|---|---|---|---|---|
| GOOD | 3,000 shared sites, 4 to 8 fold | 0.979 | 0.881 | 0.875 |
| WEAK | 2,000 shared sites at 1.5 to 2.2 fold, plus 4,000 noise calls per replicate | 0.834 | 0.850 | 0.218 |
| NOISE | 4,000 noise calls per replicate, no real sites | 0.757 | 0.864 | -0.270 |

All three have a raw within-group correlation above 0.75. Only the enrichment
column separates them.

## Limits

- Counts come from `multiBamSummary` on the pipeline BAMs, where targets keep
  duplicates and controls do not. Spearman is rank-based, so a global scale
  difference does not matter, but duplicate stacks at individual peaks can.
- CPM uses counts at the merged peaks as the library size.
- The IgG used for enrichment is the mean of the control group's samples.
- With two replicates there is one pair; the summary is a point estimate with
  no interval.

## Standalone

```bash
bin/peak_signal_replicate_qc.py \
    --counts   <outdir>/03_peak_calling/08_merged_peaks_table/<counts table> \
    --presence <outdir>/03_peak_calling/08_merged_peaks_table/merged_peaks_table.txt \
    --samplesheet samplesheet.csv \
    --exclude-contigs '^(Ad5|HSV17_NR|hRSV_A2|Myco_|chrM|chrEBV)'
```

## Tested

On synthetic tables, standalone and as a Nextflow process. Not yet on real
data or in the cluster containers when written.
