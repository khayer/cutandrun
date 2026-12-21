# viral_fragment_ends.py - the fragment-end control

`bin/viral_fragment_ends.py` - standalone, not yet wired into the workflow.

## The question

Every regular pattern this pipeline can produce on a viral contig is computed
from fragments, and a fragment is two cuts. MNase has strong sequence
preference, so if it favours a discrete set of sites, the fragments carry a
regular structure that has nothing to do with what was bound. On a V-plot that
appears as a diamond lattice (see `VIRAL_VPLOT.md`); in an autocorrelation it
appears as a period. Neither is evidence of a positioned particle.

Baumgartl et al settled this on Ad5 by running protein-free DNA. We have no
protein-free sample, but we have IgG and a GFP control, which is the same test:

> **If the target and the control cut in the same places, the pattern is the
> enzyme and the sequence.**

## Why a plain correlation will not do

Two tracks at different depths correlate worse than two at the same depth,
however identical the underlying sites, because Poisson noise attenuates the
correlation. On the GFP-vs-33K run the target has about eight times the
control's pairs, so a low target-against-control correlation is expected even
if the sites are identical, and comparing it with zero would mean nothing.

So each sample is split at random into two halves and correlated with itself.
The Spearman-Brown correction turns that split-half correlation into an
estimate of the **full-depth ceiling** - the most any comparison at that depth
can reach. The target-against-control correlation is divided by the geometric
mean of the two corrected ceilings.

| disattenuated value | reading |
|---|---|
| near 1.0 | the two samples cut in the same places; a pattern built from these fragments is the enzyme, not the biology |
| 0.4 - 0.8 | partly shared; inspect |
| near 0.0 | different cut sites, which is what a real difference in occupancy looks like |

Values slightly above 1.0 are sampling noise in the ratio, not a result.

## Guards

A sample whose cuts land on a handful of positions in a narrow stretch
correlates with itself almost perfectly - both halves hit the same few spikes -
and returns a full-depth ceiling near 1.0 while saying nothing about the window.
In testing, 51 fragments covering 5 positions over 600 bp returned a split-half
correlation of 0.96 (corrected full-depth ceiling 0.98) and would have reported
a confident "different cut sites".

So a sample must also clear `--min-cuts` (500) and `--min-sites` (50 distinct
positions) before any comparison it is in gets a number; otherwise the pair is
`TOO LITTLE DATA IN THE WINDOW - no call`. `--match-depth auto` takes its depth
from the samples that clear the guards, so one thin library cannot thin every
other down to itself.

## Outputs

- `PREFIX.samples.tsv` - per sample: fragments, cuts, distinct positions, Spearman-Brown-corrected full-depth ceiling, whether it carries the window
- `PREFIX.pairs.tsv` - per pair: raw Pearson, both ceilings, disattenuated value, top-K site overlap against the hypergeometric expectation, verdict
- `PREFIX.png` / `.pdf` - autocorrelation of each cut-site track (the spacing of the cuts themselves), and the matrix of disattenuated values

## Validation

On synthetic BAMs with a known answer:

| case | expected | got |
|---|---|---|
| same cut sites, 10x depth gap | ~1.0 | 1.02, top-200 overlap 175 against chance 1.1 |
| independently placed cut sites | ~0.0 | 0.008, overlap 3 against chance 1.1 |
| 51 fragments on 5 positions | no call | `NA`, flagged as not carrying the window |
| sites spaced 152 bp | ACF peak at 152 | peaks at 150-155 and the harmonic near 300 |
| randomly placed sites | no ACF peak | none above 0.03 |

## Running it

Genome-wide first - the window must be wide enough for the autocorrelation:

```bash
python3 bin/viral_fragment_ends.py \
  --bam .../33K_Ad5_R1*.bam .../GFP_Ad5_R1*.bam .../igg_ctrl_R1*.bam \
  --contig Ad5 --contig-length 35938 --min-mapq 20 --drop-dups \
  --max-lag 400 --out Ad5.fragment_ends
```

Run it **both** with and without `--drop-dups`. A duplicate stack piles many
pairs on one cut site, which is exactly what this tool measures, so duplicates
inflate the very structure under test.

Read `PREFIX.png` left panel first: if the autocorrelation of the cut-site
track peaks at the same lag as a period found in coverage, that period is the
cut sites.
