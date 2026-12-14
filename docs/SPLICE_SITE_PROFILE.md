# Signal across exon-intron junctions (SPLICE_SITE_PROFILE)

Authors: Katharina E. Hayer, co-created with Claude. Version 1.0.0, 2026-12-14.

Writes `04_reporting/splice_site_profile/`: the average signal per base across
the exon-intron junctions of internal exons, one figure per target group. The
left panel runs from the intron into the exon at the 3' splice site, the right
panel from the exon into the intron at the 5' splice site, both read in
transcript direction. The layout follows Figure 1D of Glaich, Leader, Lev Maor
and Ast, "Histone H1.5 binds over splice sites in chromatin and regulates
alternative splicing", Nucleic Acids Res 2019, doi:10.1093/nar/gkz338, which
shows 500 bp of intron and 75 bp of exon at each junction.

| File | Content |
| --- | --- |
| `<group>.splice_site_profile.png` / `.pdf` | The figure for one target group. |
| `splice_site_profile.tsv` | Per position: every sample's mean signal and every group's control-subtracted mean. |
| `internal_exons.bed` | The exons used, with the number of transcripts and the flanking intron lengths. |
| `README.txt` | How to read the figures and what was done in this run. |

## How it is computed

1. **Exons.** From the GTF, the first and last exon of every transcript are
   dropped. Overlapping exons on one strand are collapsed to the one annotated
   in the most transcripts (ties: the longer). Exons shorter than
   `splice_profile_exon_bp` are left out, so the exon part of a window never
   reaches the exon's other end. Only `splice_profile_biotype` genes, host
   contigs only by default.
2. **Signal.** For every sample, the mean of the pipeline's bigWig file at each
   position; minus-strand exons are reversed.
3. **Per group.** Each target replicate minus its paired control replicate
   (same replicate number), then the mean over replicates. Replicates are drawn
   as thin lines.

## Where it differs from the paper, and why

* **Every internal exon is averaged.** The exon numbers printed on the paper's
  panel are exons selected for carrying the signal, by clustering the same
  signal that is then plotted. Choosing exons by a signal and then plotting
  that signal produces a peak at the chosen position partly by construction, so
  no such selection is made here. Expect a flatter curve than the paper's.
* **The reference row is optional and is a separate row**, not a second y
  axis. The paper's nucleosome occupancy came from separate MNase-seq data.
  Here `splice_profile_reference` takes a group of the run, for example a
  histone H3 group, or a bigWig file. H3 CUT&RUN is a stand-in for nucleosome
  occupancy, not the same measurement; a histone modification such as H3K4me3
  is not a nucleosome reference.
* **The y axis** is a difference of the pipeline's scaled bigWig signal
  (spike-in, or spike-in and target abundance under dual normalisation), not
  the paper's reads-per-million difference against input.
* **No read shifting.** The bigWig files are fragment coverage from paired-end
  reads.
* **No smoothing by default** (`splice_profile_smooth` = 1).

## Reading the figure

1. A feature that only one replicate shows should not be interpreted.
2. Exons are richer in GC and nucleosomes than introns, so many chromatin
   signals rise over exons. A rise that follows a histone reference is
   nucleosome occupancy.
3. Intron windows of 500 bp can run into a neighbouring exon when the intron
   is shorter. `internal_exons.bed` gives the flanking intron lengths;
   `--min-intron` in the script restricts to exons with long enough introns.
4. Compare heights only within one figure.

## Parameters

| Parameter | Default | Meaning |
| --- | --- | --- |
| `run_splice_site_profile` | `true` | Run the step (inside the bench validation subworkflow, so it also needs `run_bench_validation`). |
| `splice_profile_intron_bp` | `500` | Intron shown at each junction. |
| `splice_profile_exon_bp` | `75` | Exon shown at each junction; also the shortest exon used. |
| `splice_profile_biotype` | `protein_coding` | Gene biotype; empty for all. |
| `splice_profile_smooth` | `1` | Running mean in bp. |
| `splice_profile_max_exons` | `0` | Random subsample of exons; 0 = all. |
| `splice_profile_reference` | none | A group of the run or a bigWig file for the second row. |
| `splice_profile_exclude_contigs` | none | Regular expression; default is `deseq2_exclude_contigs` plus the viral contigs. |

Run time grows with exons times samples. On a test it took about 4 s for 1,168
exons and 5 samples; a human annotation has well over 100,000 internal exons,
so expect tens of minutes for a run with twenty samples.

## Standalone use

```
python3 bin/splice_site_profile.py \
    --bigwigs <outdir>/03_peak_calling/03_bed_to_bigwig/*.bigWig \
    --samplesheet samplesheet.csv --gtf genes.gtf \
    --exclude-contigs '^(chrM|chrUn|Ad5|HSV17_NR)' --reference <H3 group> \
    --outdir <outdir>/04_reporting/splice_site_profile
```
Needs pyBigWig and matplotlib.
