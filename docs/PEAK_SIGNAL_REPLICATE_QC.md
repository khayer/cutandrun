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

## Top-peak recovery and cross-replicate signal (v1.1.1, 2026-12-04)

Overlap of whole peak lists can be low for two different reasons: the peaks are
not real, or they are real but weak, so each replicate catches a different
subset above the calling threshold. Two analyses tell these apart. Both need
the peak calls (`--presence`) and at least two replicates in a group.

**Controls.** Each replicate is compared with the control replicate it was
called against (same replicate number), never the control mean. With a shared
control, loci where the control happens to be low are called in both replicates
and look enriched in both, with no real signal. A synthetic group without any
real peak showed 27 to 45% top-peak recovery under a shared control and chance
level under paired controls.

### `peak_signal_qc.top_peak_recovery.tsv` and `.pdf`

The peaks of one replicate are ranked by signal over its control (difference
over its Poisson error; a plain ratio would put low-count loci with an empty
control on top). For the strongest 100, 250, 500 ... and for all peaks, the
table gives the share also called in the other replicate, next to
`merged_set_pct`, the share of all merged peaks called there. That reference is
not a chance level: the merged set is the union of all calls, so it overstates
chance, and real data fall below it in the tail.

- High at the top ranks and falling towards the tail: real peaks, weak signal.
- Flat and low at every rank: the calls do not replicate.
- Judge against a group known to work (a histone mark reaches 100%).

### `peak_signal_qc.cross_replicate_signal.tsv` and `.pdf`

For each ordered pair (called in A, measured in B), the merged peaks are split
without looking at B's signal: called in both, called in A only, called in
neither replicate of the group (peaks of other groups, as background). The
table gives B's log2 reads over control reads in each set, with reads summed
over all peaks of the set. (v1.1.0 used medians of per-peak values; with a few
reads per peak those are zero and the table was uninformative.)

- `recovered_fraction`: how much of the enrichment at shared peaks is seen, in
  B, at peaks B did not call. Near 1: real, under-called. Near 0: not reproduced.
- `pct_one_only_above_control` against `pct_neither_above_control`: share of
  peaks where B exceeds its control, in the one-replicate-only set and in background.
  A secondary number: with sparse counts many peaks tie at zero, and a set of
  busier loci has fewer ties, so even pure noise can show a few points more
  here. `recovered_fraction` is the one to read.
- `signal_*` and `control_*` are mean CPM per peak in the same sets. If the control
  is lower at the A-only peaks than at background, part of the enrichment there
  is a low control, and the row carries a note.
- Rows with fewer than 50 shared peaks are flagged; their sets are not drawn.
- Read `enrichment_one_only` itself before `recovered_fraction`. Background peaks
  usually sit below the control, so a set can recover part of the distance to the
  shared peaks and still not be above its control. The row then says so (v1.1.2).
- A note also marks groups whose shared peaks have a high control: those are
  regions where every library is high, not clean peaks.

Limits: "neither" is made of peaks of other groups in the run, not of random
genome, so it is a background of peak-like regions. With one control replicate
the same control serves calling and measuring, and values are inflated (noted).

### Two columns added to `replicate_summary.tsv`

The two original correlation columns are biased in opposite directions.
`within_group_spearman` and `enrichment_spearman` are computed on the union of
a group's peaks, which pushes them down (below zero when replicates share few
peaks); `enrichment_spearman` also divides both replicates by the same control
mean, which pushes it up. `within_group_spearman_all_peaks` (all merged peaks)
and `enrichment_spearman_split_control` (a different control replicate each)
remove one bias each. None of the four is a verdict on its own.
