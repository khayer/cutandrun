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
| `<contig>.reproducible.<group>.bed` | Regions called in every replicate, **before** null subtraction. This is the set an overlap test against the nulls must use. |
| `<contig>.all_reps.<group>.bed` | The reproducible set **minus** `null_union`. Despite the name this is already null-subtracted: testing it against the nulls returns zero by construction. |
| `<contig>.null_union.bed` | Every region any null call returned. |
| `<contig>.group_split.txt` / `.tsv` | The per-group negative-control arithmetic, run inside this process (see below). |
| `<contig>.peak_controls.png` / `.pdf` | Region counts, real against null. The results page draws the same counts itself, so the picture is there even if matplotlib is absent from the MACS2 image. |

## The group split runs here, not afterwards

`viral_peak_group_split.py` is called by this process on its own output, and
publishes beside it. That coupling is deliberate. On 20 Dec 2026 the overlap
between a target's reproducible regions and the nulls was computed separately,
after the fact, against a binomial baseline that treats peaks as points. It put
the chance expectation at 6.2 where random placement actually gives 12.0, and
reported p = 0.005 for a result sitting at the mean of its own null. That number
reached a project document and was quoted for three weeks as decisive evidence.

So peak output and the arithmetic that says whether to believe it are not
separable here. Reading the result:

- **Compare the observed overlap with the permutation expectation, never with
  the raw count.** On a 36 kb contig the null union routinely covers a third to
  a half of the sequence, and peaks have width, so a high overlap is the default
  rather than a finding.
- **A negative set covering more than about 40% of the contig has no power**,
  in either direction, and the output says so.
- **An empty null union does not clear anything.** It means the nulls called
  nothing. Whether the regions are real is settled by the region COUNTS in
  `<contig>.summary.tsv` - two IgG replicates returning as many regions as a
  real pulldown is the argument - and not by overlap at all.

## Local lambda, and how this differs from virus_only_peaks.sh

MACS2's local lambda windows default to 1 kb and 10 kb. On Ad5 the 10 kb window
is 27.8% of the whole contig, so "local" background is most of the genome. Two
ways out, and the pipeline takes the second:

| route | how |
|---|---|
| `virus_only_peaks.sh` 1.5.0 (standalone, post-hoc) | keeps local lambda, shrinks the windows to `--slocal gsize/50 --llocal gsize/10` |
| this module | `--nolambda`, dropping local lambda entirely, leaving the global background from `-g <contig length>` |

`--nolambda` removes the window rather than resizing it, which is the cleaner
answer. But the two are different background models, and comparing them was the
point of that script's `peaks_default` / `peaks_tight` pair. Set
`virus_peaks_slocal` and `virus_peaks_llocal` to get that comparison back -
either one switches `--nolambda` off, because **MACS2 ignores both when
`--nolambda` is set**. On Ad5 the script's pair is 719 and 3594.

**Duplicates also differ.** `virus_only_peaks.sh` defaults to `--keep-dup all`,
matching the main pipeline's MACS2 call; this module defaults to
`virus_peaks_keep_dup = 1`. Section 3 of the lab's `ad5_peak_calling_limit.md`
tested both and the region counts did not move - control-versus-control stayed
at 23 either way - so no result turns on it. But output from the two routes is
not byte-identical, and the standalone `virus_only_Ad5/` tree was produced with
`all`, so it cannot be reproduced through this module without setting
`--keep-dup all` explicitly.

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
