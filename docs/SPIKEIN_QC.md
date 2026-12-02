# Spike-in quality control (`SPIKEIN_QC`)

Authors: Katharina E. Hayer, co-created with Claude
Version: 1.0.0
Date: 2026-12-02

## Why

Spike-in normalisation rescales a whole library by one number (here
`normalisation_c / spike-in pairs`). If that number is unreliable, every peak
moves with it. Patel et al. 2024, "The Wild West of spike-in normalization"
(Nat Biotechnol 42:1343, doi:10.1038/s41587-024-02377-y), surveyed public
ChIP-seq data and found that the checks needed to trust it are often skipped.
This step runs the checks that apply to CUT&RUN with a DNA spike-in on every
run. It reports and warns. It does not change any scale factor.

## What the paper asks for, and what this step does

| Recommendation (ChIP-seq, spike-in chromatin) | Here (CUT&RUN, DNA spike-in) |
|---|---|
| Check the spike-in to sample ratio in every sample, using the input | No input exists. The ratio is reported per sample and its spread among the replicates of each group is flagged. |
| Enough spike-in reads | Samples under `--min-pairs` (1,000) are flagged. |
| Three to four replicates, variation shown | Fold range per group in `spikein_qc.groups.tsv`; single replicates are flagged. |
| One merged genome, primary alignments, MAPQ > 10 | The pipeline aligns the two genomes separately. This step counts how many spike-in pairs pass a MAPQ filter and how many also align to the target, and reports what the filtered count would change. |
| Two independent spike-ins | Optional: reads from barcoded spike-in nucleosomes are counted next to the DNA spike-in. |
| Validate with an independent method | Outside the pipeline. |

The paper also notes that a DNA spike-in in CUT&RUN normalises library
preparation and does not account for differences in antibody efficiency. No
check here changes that; it is a limit of the reference, not of the counting.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `run_spikein_qc` | `true` | Run the step (bowtie2 alignment only). |
| `spikein_qc_min_mapq` | `10` | MAPQ a spike-in pair needs to count as clean. |
| `spikein_qc_max_fold` | `2.0` | Warn when replicates of a group differ by more. |
| `spikein_nucleosome_seqs` | `null` | Optional file, `name<TAB>sequence`, no header. |

## Output: `04_reporting/spikein_qc/`

| File | Content |
|---|---|
| `spikein_qc.samples.tsv` | One row per sample: raw, MAPQ-filtered, cross-mapped and clean spike-in pairs; spike-in per 1,000 target pairs; raw and clean scale factor; `scale_change_pct`. |
| `spikein_qc.groups.tsv` | Per group: replicates, min, max and fold range of the spike-in to target ratio, and a flag. |
| `spikein_qc.warnings.txt` | One line per finding, or `none`. |
| `spikein_qc.pdf` / `.png` | Left: spike-in pairs per 1,000 target pairs. Right: share of spike-in pairs failing the filter. |
| `per_sample/*.spikein_counts.tsv` | The counts per sample. |

## Reading it

- `spikein_per_1000_target`: with the same spike-in amount and cell number in
  every reaction, a lower value means more DNA came out of that reaction.
- `fold_range`: largest over smallest value among the replicates of a group.
  A spike-in scale factor cannot resolve an effect smaller than this.
- `scale_change_pct`: how far a library's scale factor would move, relative to
  the other libraries, if the clean count replaced the raw count. Small values
  everywhere mean the separate alignment is harmless for this run.
- A large fold range is not proof of a technical problem: yield differs between
  preparations. It says how much replicate noise the reference carries.

## How pairs are counted

Read 1 of each proper pair (`samtools view -f 66 -F 2308`) in the unfiltered
bowtie2 output. `spikein_pairs` equals the count the pipeline scales by.
`cross_mapped_pairs` are read names that form a proper pair on both genomes.
`spikein_pairs_clean` are pairs with MAPQ >= `spikein_qc_min_mapq` on the
spike-in genome that do not also align to the target.

## Spike-in nucleosomes (optional)

Barcoded spike-in nucleosomes carry synthetic DNA and align to neither genome.
With `--spikein_nucleosome_seqs`, read 1 of every sample is searched for each
listed sequence in both orientations. A sequence can be a stretch shared by all
spike-in nucleosomes or one barcode with enough flank to be unique. Counts and
counts per spike-in pair are added to `spikein_qc.samples.tsv`. No sequences
ship with the pipeline.

## Tested

Counting logic against synthetic BAMs with known numbers of low-MAPQ and
cross-mapped pairs (exact match). Subworkflow run end to end on six synthetic
samples, with and without the nucleosome option. The full pipeline was parsed
with `-preview -stub` to confirm that the body of workflow CUTANDRUN still
compiles and the processes are created. Not yet run on real data.
