# VIRAL_VPLOT

Fragment **size** against fragment **midpoint** on a viral contig, as a heatmap,
one panel per sample. On by default (`run_viral_vplot = true`).

## Why it is on by default when the viral peak calling is not

On a small contig at saturating coverage, a region with fewer reads is ambiguous
in a way no marginal statistic can resolve. It can mean

- the DNA is **protected** and the nuclease cannot reach it, or
- the opposite: it is so **accessible** that it is cut below the library's size
  floor, and the short fragments are lost.

Those are opposite conclusions from the same dip in coverage, and nothing else
in this pipeline distinguishes them. `plot_fragsize_by_genome.py` gives the
marginal size distribution summed over position; this is the joint distribution,
and only the joint one answers the question.

Baumgartl et al (EMBO Reports 2025, doi:10.1038/s44319-025-00598-z) ran into
this on Ad5 and settled it with V-plots: their five low-signal regions were
covered by short fragments, so it was over-fragmentation rather than protection.

It is also cheap, it reads contig-subset BAMs that the fixed-lambda path already
produces, and it yields a **figure** rather than a number. That last point is the
reason it is on while the periodicity statistic is not in the pipeline at all: a
number printed in every report eventually gets quoted without its control.

## Reading one

| what you see | what it means |
|---|---|
| a vertical stripe at one size over a position | a protected particle of about that size, centred there |
| a "V" opening upward from a stripe | partial digestion products around that particle |
| a cloud pressed against the bottom of the panel, thinning downward | accessibility - the fragments are being cut small and the size floor is removing them |
| an empty vertical band with nothing below it | loss, not protection |

Colour is `log10(pairs + 1)`, **not** column-normalised. Normalising per column
would hide exactly the depletion the plot exists to adjudicate.

## Duplicates

By default the workflow writes two matching sets of plots: one retaining
duplicate-marked reads (`<contig>.vplot.{png,pdf}`) and one excluding flag 1024
(`<contig>.vplot.nodups.{png,pdf}`). On saturated viral contigs, duplicate
stacks can resemble a positioned particle, so compare both: a stripe retained in
both may be structure; one that disappears when duplicates are removed may be
amplification. Neither panel alone is decisive.

Set `viral_vplot_both = false` to write only the duplicates-kept plots. For a
standalone duplicates-removed plot, pass `--drop-dups`.

## Inputs and outputs

Takes the per-contig subset BAMs from `VIRUS_CONTIG_SUBSET` and the reference
`.fai`. The subset step runs when either this or `run_virus_fixed_lambda` is
enabled, so the default path does the subsetting for this step alone.

Publishes to `04_reporting/viral_vplot/<contig>.vplot.{png,pdf}`. A contig absent
from the reference index gets a `README.txt` saying so rather than failing the
run, because `species_composition_viral` is shared with other steps and may name
a contig this reference does not carry.

## Parameters

| param | default | what it does |
|---|---|---|
| `run_viral_vplot` | `true` | |
| `viral_vplot_both` | `true` | Also write the duplicates-removed plot pair. |
| `viral_vplot_max_size` | `600` | upper fragment size drawn, bp |
| `viral_vplot_pos_bin` | `100` | bp per column |
| `viral_vplot_size_bin` | `5` | bp per row |

## Containers

Runs in the `pygenometracks:3.9` image, the same one `VIRAL_GENOME_TRACKS` uses,
which carries matplotlib, numpy and pysam. It deliberately does **not** use a
hand-built mulled container: an invented digest fails at pull time, long after
the run has started. Because that image has no `samtools` binary,
`bin/viral_vplot.py` falls back to pysam when the CLI is absent - the same
htslib, so not a downgrade.

## Running it by hand

```bash
python3 bin/viral_vplot.py \
    --bam <subset BAMs> \
    --contig Ad5 --contig-length 35938 \
    --out vplot

# zoom one region, e.g. the packaging sequence at the left end
python3 bin/viral_vplot.py --bam <BAMs> --contig Ad5 \
    --contig-length 35938 --region 0:3000 --pos-bin 25 --out vplot_psi
```
