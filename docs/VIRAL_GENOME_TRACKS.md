# Whole-genome tracks for viral contigs (VIRAL_GENOME_TRACKS)

Authors: Katharina E. Hayer, co-created with Claude. Version 1.0.0, 2026-12-07.

Writes `04_reporting/viral_genome_tracks/`. For every viral contig of the run
and every target group it draws one figure across the whole contig: a row per
replicate of the group, a row per replicate of its control antibody, and the
genes underneath (plus strand above the line, minus strand below).

| File | Content |
| --- | --- |
| `<contig>.<group>.png` | The figure for one target group. |
| `<contig>.tracks.pdf` | All groups, one per page. |
| `<contig>.binned_signal.tsv` | The plotted values (mean bigWig signal per bin) for every sample. |
| `README.txt` | How to read the figures and what was drawn in this run. |

## Which contigs

Those named in `species_composition_viral` (default `Ad5,HSV17_NR`). A contig
that is not in the bigWig files is skipped and named in the README, so one
setting serves runs on either virus.

## Which signal

The pipeline's per-sample bigWig files (`03_peak_calling/03_bed_to_bigwig`),
the same ones the IGV session uses. The line under each figure title says how
they were scaled:

* `normalisation_mode Spikein`: scaled by the E. coli spike-in.
* `normalisation_mode Spikein` with `normalisation_mode_dual true`: scaled by
  the spike-in **and** by each sample's target-genome read count. That second
  factor evens out library size on the target genome, so heights are then no
  longer a pure spike-in measure. For tracks scaled by E. coli alone, run with
  `--normalisation_mode_dual false`.

## Reading the figures

1. All rows of one figure share one y axis. Scales differ between figures; the
   top value is printed on the first row.
2. Where the control antibody follows the target along the genome, the signal
   reflects how much viral DNA is present or accessible, not where the antibody
   binds.
3. A difference in height between two conditions can come from a different
   amount of viral DNA. The tracks alone cannot separate that from a
   difference in binding.

## Parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `run_viral_genome_tracks` | `true` | Run the step. It sits in the bench validation subworkflow, so it also needs `run_bench_validation`. |
| `species_composition_viral` | `Ad5,HSV17_NR` | The viral contigs. |

## Standalone use

```
python3 bin/viral_genome_tracks.py \
    --bigwigs <outdir>/03_peak_calling/03_bed_to_bigwig/*.bigWig \
    --samplesheet samplesheet.csv --gtf genes.gtf \
    --contigs HSV17_NR --norm-label "Spike-in scaled (E. coli)" \
    --outdir <outdir>/04_reporting/viral_genome_tracks
```
Needs pyBigWig and matplotlib.
