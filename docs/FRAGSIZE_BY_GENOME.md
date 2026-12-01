# Fragment size on host vs virus

Katharina E. Hayer, co-created with Claude | v1.0.0 | 2026-12-01

## What it answers

Is MNase cutting the viral genome differently from the host genome?

In an infected sample both genomes go through the same digestion, library prep
and sequencing, so a difference in fragment length between them **within one
library** is a property of the template. Differences **between** libraries are
another matter: digestion time, size selection and batch all move those.

## What runs

On by default (`--run_fragsize_by_genome false` to switch off). Needs
`run_mark_dups` (default on) and paired-end reads.

1. `FRAGSIZE_BY_GENOME_COUNT`, per sample: one pass over the duplicate-marked
   BAM. A fragment is read 1 of a proper pair, secondary and supplementary
   alignments excluded; its length is abs(TLEN). Counts are kept separately for
   duplicate-flagged and other fragments.
2. `PLOT_FRAGSIZE_BY_GENOME`, once: the figure and two tables.

The BAMs are taken straight after duplicate marking, for every sample. That
matters for the controls: their later, deduplicated BAMs would report a
duplicate rate of zero.

## Which contigs are host and viral

There is one definition, shared with the species-composition step:

| | from |
|---|---|
| host | the regex of the group named by `species_composition_host` in `species_composition_groups`, minus `fragsize_host_exclude` (default `^(chrM|chrEBV)$`) |
| viral | each contig in `species_composition_viral`, under its own name |

A viral contig is drawn for a sample only if that sample has at least
`fragsize_min_fragments` (default 1000) fragments on it, so a decoy contig
with no real signal drops out by itself. At most two viral contigs are drawn.

## Output

`04_reporting/fragment_size_by_genome/`

| file | content |
|---|---|
| `fragsize_by_genome.pdf` / `.png` | a panel per sample group, a line per replicate, host and viral curves each scaled to its own total |
| `fragsize_by_genome.summary.tsv` | per sample and genome: fragments, median, mean, percent at or under 120 bp, 121 to 270 bp, over 270 bp, duplicate percent |
| `fragsize_by_genome.hist_10bp.tsv` | the 10 bp histogram behind the figure |
| `per_sample/<sample>.fragsize_lenhist.tsv` | exact-length counts, duplicates and non-duplicates side by side |

The figure excludes duplicate-flagged fragments. To redraw with them, or with
other settings:

```bash
bin/plot_fragsize_by_genome.py --lenhist per_sample/*.fragsize_lenhist.tsv \
    --dups keep --xmax 700 --out-prefix with_duplicates
```

The same script draws the 10 bp table written by `virus_fixed_lambda.sh`:

```bash
bin/plot_fragsize_by_genome.py --hist10 fragsize.markdup/fragsize_hist_10bp.tsv \
    --summary fragsize.markdup/fragsize_summary.tsv --viral-label HSV17_NR
```

## Reading it

- Compare the two curves **inside a panel**. A viral curve shifted left of the
  host curve means shorter fragments on the virus.
- `duplicate_pct` on the viral rows against the host rows of the same sample
  says whether the viral genome is being sequenced to saturation. Similar or
  lower on the virus: it is not.
- Lengths are limited by the alignment (`--minins 10 --maxins 700`) and by
  read trimming. Nothing outside that range can appear.
- The viral curve mixes every viral DNA species in the sample (encapsidated,
  replicating, chromatinised). The figure cannot tell them apart.

## Tested

Run in Nextflow 25.10.3 on synthetic BAMs with real samtools; the summary
numbers match `virus_fixed_lambda.sh` on the same BAMs exactly. Not yet run on
real data or in the cluster containers when written.
