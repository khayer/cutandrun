# Repeat check on the HOMER peak sets

Katharina E. Hayer, co-created with Claude | v1.0.0 | 2026-11-30

## What it answers

Are the de novo motifs HOMER reports for a peak set coming from one repeat
family?

A motif that sits inside an interspersed repeat is found several times over,
once per conserved stretch of the repeat consensus. The result reads like
several independent motifs, each at a low percentage of targets, each with a
poor match to any known factor. This step measures that directly and reruns
HOMER without the repeat.

It does not answer whether the factor binds the repeat. A factor can genuinely
bind a repeat family; the step only separates "one repeat" from "several
motifs".

## Switching it on

```bash
--run_homer_motifs true \
--run_repeat_overlap true \
--repeat_annotation /path/to/rmsk.txt.gz
```

| parameter | default | meaning |
|---|---|---|
| `run_repeat_overlap` | `false` | run the step; needs `run_homer_motifs` |
| `repeat_annotation` | none | UCSC `rmsk.txt.gz`, a RepeatMasker `.out`, or a BED4 whose name is `repName#class/family` |
| `repeat_filter` | `auto` | `auto`, `none`, or a regular expression |
| `repeat_filter_min_ratio` | `1.5` | `auto` only: minimum target/background ratio |
| `repeat_filter_min_pct` | `1.0` | `auto` only: minimum percent of targets overlapping the family |

The annotation must be on the same genome build and use the same contig names
as the reference. For a combined host plus virus reference, the host
`rmsk.txt.gz` is enough: peaks on contigs the annotation does not have are
counted, reported in the log, and never removed. If no peak at all is on an
annotated contig the step stops with an error, because that is a build or
`chr` prefix mismatch and not a result.

UCSC `rmsk.txt.gz` is the format to prefer. It carries repName, repClass and
repFamily. A plain BED with only repName cannot be grouped into families.

`repeat_filter`:

- `auto` removes every family with q <= 0.05, ratio >= `repeat_filter_min_ratio`
  and at least `repeat_filter_min_pct` percent of targets. It needs a
  background, so it reports only when `homer_background_mode` is `genomic`.
- `none` reports and reruns nothing.
- anything else is a regular expression that must match a WHOLE repName,
  repFamily, repClass or `class/family`. `MIR` removes the MIR family (MIR,
  MIRb, MIRc, MIR3 and so on). `MIR` does not match `MIRb` as a name, and it
  does not need to, since the family match already covers it. `SINE` removes
  every SINE.

## What it does

For the merged peaks and for each consensus peak set:

1. Peaks and background are resized to the window HOMER scans: centre
   +/- `homer_motif_size`/2, or the peak as given when the size is `given`.
2. A window carries a repeat when they overlap by at least 10 bp (or the whole
   repeat, if shorter). Change with `ext.args = '--min-overlap N'`.
3. Per repeat class, family and name: windows overlapping it in the targets and
   in the background, the ratio, a one-sided hypergeometric p value, and a
   Benjamini-Hochberg q value within each level.
4. The flagged repeats are removed from the targets AND from the background,
   and `findMotifsGenome.pl` is run again on the two filtered files.

The background is filtered by the same rule on purpose. Taking a repeat out of
the targets while leaving it in the background would make every sequence
feature of that repeat look depleted. In `genomic` background mode there is no
file to filter; the rerun then uses HOMER's own background, and the log says
so in a WARNING line.

No filtered set is written, and HOMER is not rerun, when nothing is flagged,
when the flagged repeats overlap no peak, or when fewer than 100 peaks would
remain.

## Output

`03_peak_calling/09_homer_motifs/repeat_check/<peak set>/`

| file | content |
|---|---|
| `<set>.repeat_enrichment.tsv` | one row per repeat class, family and name |
| `<set>.peak_repeats.tsv` | one row per peak: its HOMER window, the repeats in it, whether it was removed |
| `<set>.repeat_overlap.log` | counts, thresholds, what was removed, any note or WARNING |
| `<set>.norepeat.bed` | the peak set without the flagged repeats (only when a rerun happened) |
| `<set>_norepeat_motifs/` | the HOMER rerun |

Across all peak sets, directly in `repeat_check/`:

| file | content |
|---|---|
| `repeat_enrichment.heatmap.pdf` / `.png` | repeat classes and families (rows) by peak set (columns); each cell is the target/background ratio |
| `repeat_enrichment.all_sets.tsv` | every row of every per-set table, with a `peak_set` column |

The heatmap colours the log2 ratio on a purple (less than background) to green
(more) scale, clipped at 2-fold, and prints the ratio in each cell. It shows
repeats reaching 0.5 percent of windows in the background or in any peak set.
p and q values are not drawn. To redraw with other settings, for example LINE
and SINE only:

```bash
bin/plot_repeat_enrichment.py repeat_check/*/*.repeat_enrichment.tsv \
    --match '^(LINE|SINE)' --out-prefix line_sine
```

No heatmap is written in `genomic` background mode, where there is no ratio.

In `repeat_enrichment.tsv` the `removed` column reads `yes` when everything
under that label was removed, `partly` when only some of it was (class `SINE`
when the family `SINE/MIR` was flagged), and `no` otherwise.

## Reading it

- **Read the ratio, not the p value.** With tens of thousands of targets and
  millions of background windows a 1.1-fold difference reaches p < 1e-50.
- A motif that keeps a similar rank and target/background ratio in
  `<set>_norepeat_motifs/` is not explained by the repeat.
- A motif that disappears was the repeat.
- A family can be enriched without any motif depending on it; then both runs
  agree and the family is simply where the factor binds or where the assay
  cuts.
- `auto` chooses what to remove from the same data it then reports on. For a
  figure, name the family explicitly with a regular expression and say so.

## Tests

```bash
python3 tests/repeat_overlap/test_repeat_overlap.py
```

Covers the three annotation formats, the HOMER window, the overlap search
against a brute-force reference, the hypergeometric tail against an exact sum,
each filter mode, the no-background sentinel, and the contig mismatch error.
Measured on synthetic data at the size of a real run (3.6 M repeats, 24,718
peaks, 4.7 M background windows): 34 s and 130 MB.
