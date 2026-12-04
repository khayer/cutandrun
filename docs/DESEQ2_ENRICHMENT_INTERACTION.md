# Change in enrichment over the control antibody (DESEQ2_ENRICHMENT_INTERACTION)

Authors: Katharina E. Hayer, co-created with Claude. Version 1.0.0, 2026-12-04.

For every DESeq2 contrast, this asks a different question from
`DESEQ2_PEAK_ANALYSIS`. That step asks whether a peak changes between two
conditions. This one asks whether the peak's enrichment **over its own control
antibody** changes:

```
~ antibody + treatment + antibody:treatment
```

over the four groups target/treated, target/untreated, control/treated and
control/untreated. The interaction coefficient is

```
log2( (target_treated / control_treated) / (target_untreated / control_untreated) )
```

## Why it exists

A treatment can change how much DNA ends up in the tube without changing how
much the antibody binds: more non-specific release from the treated cells, a
different amount of material, a different library yield. All of those lift the
target and the control antibody together, so they cancel here. A spike-in
cannot separate them, because it measures how much DNA was in the tube, not how
much came off the antibody.

So a peak that rises only under spike-in scaling, and whose enrichment over its
own IgG does not move, is background. A peak whose enrichment over IgG rises as
well is a real candidate.

## What it cannot do

Libraries are normalised internally (median of ratios), so **a change shared by
every peak is absorbed and invisible here**. This answers "does this peak change
more than the average peak does", not "did total binding go up or down". The
second question still needs an anchor that does not move with the treatment,
such as H3K27me3 in both conditions.

## Power

The test is limited by how many reads the control antibody carries at the peak.
On simulated data with a planted answer it never promoted a background peak
(0 of 60 peaks that rose in target and control alike were called significant,
and 0 of 100 null peaks), but it recovered only about a third of the genuinely
specific peaks when the control carried a few tens of reads. Read a
non-significant result together with `control_antibody_reads`: it can mean low
power rather than background. The summary file warns when the median control
depth is below 20 reads.

## Output

In `03_peak_calling/09_deseq2_analysis/<treatment>_vs_<control>/`:

| File | Content |
| --- | --- |
| `*_enrichment_interaction.csv` | Every peak tested: position, nearest gene, interaction log2 fold change, p value, adjusted p value, mean normalised counts in each of the four cells, control-antibody read total and a flag. |
| `*_enrichment_interaction_significant.csv` | The subset below `deseq2_interaction_padj`. |
| `*_enrichment_interaction_summary.tsv` | Counts, the two main effects and the control-depth warning. |
| `*_enrichment_interaction_ma_plot.pdf` / `.png` | Interaction against mean reads. |
| `*_enrichment_interaction_SKIPPED.txt` | Written instead when the contrast cannot be tested. |

The peaks tested are those called by the **target** antibody in either
condition. The control antibody is the denominator, not a peak caller.
Technical libraries for the same biological replicate are summed before fitting
the model; they are not treated as independent replicates.

`BENCH_VALIDATION` reads the results file and adds
`survives_enrichment_test`, `log2fc_enrichment_over_control`,
`padj_enrichment_over_control` and `control_antibody_reads` to the increased and
decreased lists, with the surviving peaks first.

## When a contrast is skipped

Written to `*_enrichment_interaction_SKIPPED.txt`, exit status 0, the run
continues:

* the two conditions share one control group, so the control antibody does not
  vary with the treatment;
* no control group could be worked out from the samplesheet;
* one of the four cells has no sample;
* four or fewer libraries in total, which leaves nothing to estimate the spread
  from.

## Parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `run_deseq2_enrichment_interaction` | `true` | Run the step for every DESeq2 contrast. |
| `deseq2_interaction_padj` | `0.05` | Cut-off for the significant file. |
| `deseq2_interaction_min_control` | `10` | Below this many control-antibody reads a peak is flagged as having too thin a control. |

Peaks on contigs matching `deseq2_exclude_contigs` are left out, as in
`DESEQ2_PEAK_ANALYSIS`.

## Standalone use

```
Rscript bin/deseq2_enrichment_interaction.R \
    --counts-table 03_peak_calling/08_merged_peaks_table/<counts>.tab \
    --samplesheet samplesheet.csv --gtf-file genes.gtf \
    --peak-dir 03_peak_calling/04_called_peaks/macs2 \
    --treated-group <target treated> --untreated-group <target untreated> \
    --output-prefix <treated>_vs_<untreated>
```
The control groups come from the samplesheet's `control` column;
`--control-treated-group` and `--control-untreated-group` override them.
