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

## Comparing one panel with another (1.3.0)

Up to 1.2.0 each panel carried its own colour scale and its own depth. A stack
of rows invites exactly the comparison that setup cannot support, and on the
GFP-vs-33K run it was actively misleading: the 33K panels held about eight
times the pairs of the GFP panels after deduplication and topped out at
log10 = 2.0 against 1.4, so 33K looked denser partly because it had more data.

Two independent flags fix it.

| flag | param | default | what it does |
|---|---|---|---|
| `--shared-scale` | `viral_vplot_shared_scale` | `true` | one colour scale across every panel, so equal colour means equal count |
| `--match-depth auto\|N` | `viral_vplot_match_depth` | `''` (off) | randomly thin usable panels to the same number of pairs; `auto` uses the smallest panel, and an explicit N cannot exceed it |
| `--seed N` | - | `0` | seed for the thinning, so the figure is reproducible |

Shared scale is on by default because it costs nothing. Depth matching is off
by default because it discards data: within a single panel the positional
structure reads correctly at full depth and needs no thinning. Turn it on when
the depths differ severalfold **and** the claim is a comparison between rows.

Without `--shared-scale` the figure footer now says so in as many words, so a
panel-to-panel comparison cannot be made from the figure by accident.

## The triangle at each contig end is geometry (1.3.0)

A fragment of size `S` has its midpoint at least `S/2` from either end, so a
midpoint at position `p` admits nothing larger than `2 * min(p, L - p)`.
Everything above that line is empty by construction.

On a 36 kb whole-genome panel the triangle is 300 bp wide and invisible. On a
`--region 0:3000` zoom it covers the first tenth of the panel, and the signal
rising off the genome end looks like a real gradient in protection. It is not.
The limit is now drawn as a dashed line wherever it enters the panel;
`--no-end-triangle` suppresses it.

Note that the Ad5 genome ends carry terminal protein covalently attached, so
there may be a real accessibility gradient there as well. The dashed line says
only how much of the apparent one cannot be biology.

## Duplicates on a small, high-copy contig

`--drop-dups` is not simply the honest panel. On a 36 kb contig at high viral
copy number, two independent genome copies cut at the same preferred MNase site
are indistinguishable from one amplified molecule without UMIs. The
duplicates-kept panel is an upper bound on signal and the duplicates-removed
panel a lower one.

The duplicate rate is also not a constant that cancels between target and
control. On the GFP-vs-33K run the 33K arm is 81% duplicates on Ad5 and the GFP
arm is 19%, which is why the target-over-control ratio is 33x with duplicates
kept and 7.8x with them removed. A cheap check on whether that is PCR or
coordinate collision: compare each library's duplicate rate on the host genome,
where collisions are negligible. If host rates are similar and only the viral
rates diverge, it is collision on a small saturated target, not amplification.

## A diamond lattice is not a row of particles (1.4.0)

This is the misreading most likely to be made from a zoomed panel, so it is
worth stating in full.

Fix one fragment **end** at cut site `x` and let the other end vary. The
midpoint moves half as fast as the size, so every fragment sharing that end
lies on a line of slope `+2` (left end fixed) or `-2` (right end fixed) in this
plot. A **discrete** set of preferred cut sites therefore draws a criss-cross
of such lines, and where they intersect you get a regular lattice of bright
spots: period `p` in size, `p/2` in position, for sites `p` bp apart.

That lattice says where the **nuclease cut**, not what was bound. MNase has
strong sequence preference, and Baumgartl et al showed on Ad5 that periodicity
can be sequence-encoded by running protein-free DNA. A genuinely positioned
particle looks different: a blob at one size, with V's, and no diagonal
criss-cross.

**So treat a regular bright-spot pattern as cut-site structure until a
fragment-end control says otherwise**, and be aware that any periodicity
statistic computed from the same fragments inherits the same ambiguity.

The control: take the 5' end positions of every fragment in the window, for the
target and for IgG or a protein-free sample, bin at 1 bp, and compare. If the
same sites fire in both, the lattice is the enzyme and the sequence.

The figure footer now carries a short form of this warning on every panel.
