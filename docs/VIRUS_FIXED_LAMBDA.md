# Peak calling on a viral contig (VIRUS_FIXED_LAMBDA)

Authors: Katharina E. Hayer, co-created with Claude. Version 1.0.0, 2026-12-17.

Runs MACS2 on one viral contig with the genome size set to **that contig**, and
runs the two comparisons that have to stand beside it:

| class | what it compares | what it should return |
|---|---|---|
| `real` | a target group against its control group, pooled and per replicate | the result |
| `null_control` | two replicates of the SAME control group | nothing |
| `null_swapped` | the control used as target and the target as control | nothing |

A target region is reported only after every region any null returned has been
subtracted. Output: `04_reporting/virus_fixed_lambda/<contig>/`.

Off by default (`run_virus_fixed_lambda`). Contigs default to
`species_composition_viral`; a contig the reference does not carry is skipped
with a note rather than stopping the run.

## Why the nulls are not optional, and not a flag

The genome-wide lambda in a combined run is set by the host genome, so on a
36 kb contig MACS2's background model means nothing and regions get called.
Re-calling with the contig as the genome size looks like the fix: on this lab's
Ad5 data the region count went from 13 to 110, 8.5-fold.

It was not a fix. Run on the same subset BAMs:

| comparison | regions |
|---|---|
| real target against control, 7 samples | 15-21 (mean 17.7) |
| swapped, 6 pairs | 13-17 |
| control against control, 14 hpi | 0 |
| control against control, 24 hpi | **23** |

Two IgG replicates against each other returned more regions than any real
comparison in the experiment, and **14 of the 18 reproducible target regions
were also called by IgG against IgG**. The 14 hpi zero matters as much: the
method can return nothing, so the 23 is not an artefact of a vacuous test.

Reproducibility does not rescue this. A coverage artefact of library chemistry
or of genome replication repeats across replicates exactly as faithfully as a
binding site does, which is why 81% replicate agreement looked reassuring and
meant nothing.

The general form of the lesson, and the reason the nulls run every time rather
than on request: **a positive result is only informative if the instrument
could have returned a negative.** Run the comparison that should yield nothing
before believing the one that yields something.

The full record of both runs, and of the same finding repeated on a second
virus with the paper settings of Dremel and DeLuca 2019, is in the lab's
internal notes rather than here.

## What the verdict says

`README.txt` carries one of four verdicts, and the results page repeats it:

* **NOT INTERPRETABLE AS OCCUPANCY** - a null called at least as many regions
  as the best real comparison. Do not threshold this contig into peaks. Use
  `run_viral_window_db`, which counts windows and lets edgeR estimate
  replicate variation from the data.
* **Nothing survives** - the nulls are clean and no target region is both
  outside them and present in every replicate. A negative result with a
  demonstrated null, which is worth reporting as such.
* **n regions survive** - candidates to check at the bench, not called peaks.
* **No null could be built** - no control group has two replicates and no swap
  was possible, so the counts are not interpretable at all.

## Reads, duplicates and subsetting

**Subsetting, not re-aligning.** The reads kept are those that already won
competitive assignment against the whole combined reference. Re-aligning to a
virus-only index would let host reads with partial similarity force-map onto a
small genome with nothing to compete against - trading a background problem for
an assignment problem, which is worse.

**Duplicate-marked BAMs for every sample, controls included.** With
`dedup_target_reads = false` the pipeline dedups controls only, so a markdup
target against a dedup control compares a library with its duplicates against
one without. One Ad5 target library was 53.3% duplicates; on unique reads it
was 0.63x its control rather than 1.35x, so the comparison was inverted before
any peak was called. MACS2 `--keep-dup 1` then discards duplicates on both
sides equally.

Depth is not the limiting factor and more depth does not help: 10.2M Ad5 reads
on 35,938 bp is about 24,000x, and that saturation is the problem.

When technical libraries are kept separate (`run_cat_fastq = false`), they are
pooled by biological replicate for the per-replicate calls and the minimum
fragment threshold is applied to their combined proper-pair count.

## Settings

`--nomodel --nolambda --call-summits -q 0.01 --keep-dup 1 -f BAMPE`, after
Dremel and DeLuca 2019 for small viral genomes, with `-g` set to the contig
length read from the reference index.

| Parameter | Default | Meaning |
|---|---|---|
| `run_virus_fixed_lambda` | `false` | Run the step. |
| `virus_peaks_contigs` | none | Comma-separated contigs; empty means `species_composition_viral`. |
| `virus_peaks_qvalue` | `0.01` | MACS2 `-q`. |
| `virus_peaks_keep_dup` | `1` | MACS2 `--keep-dup`, applied to both sides. |
| `virus_peaks_min_mapq` | `0` | MAPQ filter when the contig is subset. |
| `virus_peaks_min_fragments` | `200` | A sample with fewer proper read pairs on the contig is left out and named in the README. |
| `virus_peaks_slop` | `0` | bp of tolerance when matching a region to a null. |

## Output

| File | What it holds |
|---|---|
| `README.txt` | The verdict, the settings, and any sample left out. |
| `<contig>.summary.tsv` | One row per target group: called, also called by a null, outside every null, and of those the ones in every replicate. |
| `<contig>.comparisons.tsv` | Every MACS2 call with its class and region count. |
| `<contig>.specific.<group>.bed` | Regions outside every null. |
| `<contig>.all_reps.<group>.bed` | Those of them called in every replicate. |
| `<contig>.null_union.bed` | Every region any null call returned. |
| `<contig>.peak_controls.png` / `.pdf` | Region counts, real against null. The results page draws the same counts itself, so the picture is there even if matplotlib is absent from the MACS2 image. |

## Running it by hand

```bash
python3 bin/virus_fixed_lambda.py \
    --bams <markdup BAMs> \
    --samplesheet <samplesheet.csv> \
    --contig Ad5 \
    --outdir <outdir>
```

`--sample-table` takes the pipeline's own TSV (sample, group, is_control,
control_group) instead of the samplesheet. `--pre-subset` with `--genome-size`
and `--counts` skips samtools when the BAMs are already restricted to the
contig; `--counts` must list proper read-pair counts for every BAM.
