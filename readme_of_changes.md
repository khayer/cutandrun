# Custom Modifications to nf-core/cutandrun Pipeline

**Author:** Katharina E. Hayer (khayer)
**Co-created with:** GitHub Copilot (Claude Sonnet 4.5) and Claude
**Last updated:** 2026-12-18

This document tracks custom modifications made to the nf-core/cutandrun pipeline (base: v3.2.2) for the Weitzman Lab.

## All changes at a glance

Newest first. "On" means the step runs by default. Each row has a section
below or a file under `docs/`.

| Date | Change | Switch (default) | Details |
|---|---|---|---|
| 2026-12-17 | Fragment-size classes per genome, and the level of each class against the paired control, with a control-against-control null | `fragsize_classes`, `fragsize_index_key` (on with `run_fragsize_by_genome`) | [docs/FRAGSIZE_CLASSES.md](docs/FRAGSIZE_CLASSES.md) |
| 2026-12-17 | Peak calling on a viral contig with its control-against-control and swapped nulls | `run_virus_fixed_lambda` (off) | [docs/VIRUS_FIXED_LAMBDA.md](docs/VIRUS_FIXED_LAMBDA.md) |
| 2026-12-17 | Splice-site profile for viral contigs, over their unique splice sites | `splice_profile_contigs` (off; e.g. `Ad5`) | [docs/SPLICE_SITE_PROFILE.md](docs/SPLICE_SITE_PROFILE.md) |
| 2026-12-14 | Signal across exon-intron junctions of internal exons (after Glaich et al. 2019, Fig. 1D); shown in the results page | `run_splice_site_profile` (on, with `run_bench_validation`) | [docs/SPLICE_SITE_PROFILE.md](docs/SPLICE_SITE_PROFILE.md) |
| 2026-12-07 | Whole-genome tracks for the viral contigs; viral tracks and de novo motifs in the results page | `run_viral_genome_tracks` (on, with `run_bench_validation`) | [docs/VIRAL_GENOME_TRACKS.md](docs/VIRAL_GENOME_TRACKS.md) |
| 2026-12-07 | Report reads MultiQC tables from the staged folder (fixes items missing on resumed runs) | fix | [docs/REPORTS.md](docs/REPORTS.md) |
| 2026-12-06 | QC page and results page replace the single HTML report | `with_report` (on, needs MultiQC) | [docs/REPORTS.md](docs/REPORTS.md) |
| 2026-12-06 | Motif table PDFs draw their logos without an SVG converter | part of HOMER motif tables | [below](#motif-table-pdfs-without-an-svg-converter-2026-12-06) |
| 2026-12-04 | First peak of the count table is no longer dropped by the DESeq2 steps | fix | [below](#first-peak-of-the-count-table-2026-12-04) |
| 2026-12-04 | Does enrichment over the control antibody change? (`~ antibody * treatment`) | `run_deseq2_enrichment_interaction` (on, with DESeq2 contrasts) | [docs/DESEQ2_ENRICHMENT_INTERACTION.md](docs/DESEQ2_ENRICHMENT_INTERACTION.md) |
| 2026-12-04 | Lists and genome tracks for bench validation | `run_bench_validation` (on) | [docs/BENCH_VALIDATION.md](docs/BENCH_VALIDATION.md) |
| 2026-12-04 | Replicate QC: top-peak recovery and signal at one-replicate-only peaks | part of `run_peak_signal_qc` | [docs/PEAK_SIGNAL_REPLICATE_QC.md](docs/PEAK_SIGNAL_REPLICATE_QC.md) |
| 2026-12-02 | Spike-in QC: mapping quality, cross-mapping, spread within groups | `run_spikein_qc` (on) | [docs/SPIKEIN_QC.md](docs/SPIKEIN_QC.md) |
| 2026-12-02 | Replicate QC heatmap colour scale fixed | fix | [below](#replicate-qc-on-signal-at-peaks-2026-12-01) |
| 2026-12-01 | DESeq2: nearest gene filled for every GTF style; unplaced contigs excluded | `deseq2_exclude_contigs` (set) | [below](#deseq2-gene-names-and-excluded-contigs-2026-12-01) |
| 2026-12-01 | Replicate QC on signal at peaks | `run_peak_signal_qc` (on) | [docs/PEAK_SIGNAL_REPLICATE_QC.md](docs/PEAK_SIGNAL_REPLICATE_QC.md) |
| 2026-12-01 | Fragment size on host against virus | `run_fragsize_by_genome` (on) | [docs/FRAGSIZE_BY_GENOME.md](docs/FRAGSIZE_BY_GENOME.md) |
| 2026-12-01 | DESeq2 also run with spike-in size factors | `deseq2_spikein_size_factors` (on in Spikein mode) | [docs/DESEQ2_SPIKEIN.md](docs/DESEQ2_SPIKEIN.md) |
| 2026-11-30 | HOMER background cap | `homer_background_max_regions` (400000) | [below](#homer-background-cap-2026-11-30) |
| 2026-11-30 | Repeat check on HOMER peak sets | `run_repeat_overlap` (off) | [docs/REPEAT_CHECK.md](docs/REPEAT_CHECK.md) |
| 2026 | DESeq2 peak contrasts | `run_deseq2_peak_analysis` (off), `deseq2_contrasts` | [docs/DESEQ2_PEAK_ANALYSIS.md](docs/DESEQ2_PEAK_ANALYSIS.md) |
| 2026 | Split metagene, PeakSignalProfiler, species composition | see sections | below |
| 2026-04 | Promoter GC differential binding; genome track snapshots | `run_promoter_gc_diffbind`, `run_pygenometracks_top10` (off) | below |
| 2026-03-23 | ChIPseeker plots | `run_chipseeker` (off) | below |
| 2026-03-19 | Peak feature annotation plot (HOMER annotatePeaks) | `run_homer_peak_annotation` (off) | below |
| 2026-02-06 | HOMER motif analysis; dual normalisation | `run_homer_motifs`, `normalisation_mode_dual` (off) | below |
| before 2026-02-06 | BigWig minus IgG; merged peaks table; read counts at merged peaks | see sections | below |

**What a default run adds to nf-core/cutandrun now.** With no extra flags the
fork also writes `04_reporting/spikein_qc/`, `fragment_size_by_genome/`,
`peak_signal_replicate_qc/`, `for_bench_validation/`, `species_composition/`
and `report/` (two HTML pages). With `--run_deseq2_peak_analysis` and a
contrast file, every contrast is run three ways: peak against peak, spike-in
scaled (Spikein mode), and over the control antibody.

**Limit to keep in mind.** The body of `workflow CUTANDRUN` has about 315 code
units left under the JVM limit of 65,535 (measured 2026-12-07). New steps go
into a subworkflow; an edit to `workflows/cutandrun.nf` that adds text can
break compilation with "String too long".

## How I use it:

```bash
# Dual normalization + Homer motifs (HSV17 custom genome)
./nextflow run main.nf \
  --input samplesheet_just2026.csv \
  --outdir results_dual_norm \
  --normalisation_mode Spikein \
  --normalisation_mode_dual true \
  --normalisation_c 10000 \
  -profile singularity \
  --fasta HSV17_genome_files/17_No_repeats.fasta \
  --bowtie2 /home/hayerk/data/index/weitzman_human_hsv/HSV17_genome/ \
  --gene_bed HSV17_from_gff.bed \
  --gtf HSV17_genome_files/17_No_repeats.gff \
  --macs_gsize 136000 \
  -work-dir work_dual_norm \
  --peakcaller macs2 \
  --run_homer_motifs true \
  --skip_multiqc \
  --bigwigcompare_binsize 5 \
  -resume

# Human run
./nextflow run main.nf \
  --input samplesheet.csv \
  --outdir results_human \
  --normalisation_mode Spikein \
  --normalisation_mode_dual true \
  --normalisation_c 10000 \
  -profile singularity \
  -work-dir work_human \
  --peakcaller macs2 \
  --run_homer_motifs true \
  --skip_multiqc \
  --bigwigcompare_binsize 5 \
  --genome hg38

# 33K run with PeakSignalProfiler
nextflow run main.nf \
  --input samplesheet_33K.csv \
  --outdir results_33K \
  --normalisation_mode Spikein \
  --genome GRCh38 \
  --psp_sif ../peak-signal-profiler/psp-1.0.0.sif \
  --run_peak_signal_profiler true \
  --peakcaller macs2 \
  --run_homer_motifs true \
  --bigwigcompare_binsize 5 \
  -profile singularity \
  -work-dir work_33K \
  -resume



# Re-run only peak annotation summary branch (with cache reuse)
module load Java/17.0.6 && nextflow run main.nf \
  --input samplesheet_33K.csv \
  --outdir results_33K \
  --normalisation_mode Spikein \
  --genome GRCh38 \
  --peakcaller macs2 \
  --run_homer_peak_annotation true \
  --run_homer_motifs false \
  --run_peak_signal_profiler false \
  -profile singularity \
  -work-dir work_33K \
  -resume


  ## 2026_04_25
  nextflow run main.nf --input samplesheet_33K.csv --outdir results_33K --normalisation_mode Spikein -profile singularity,slurm -work-dir work_33K --peakcaller macs2 --run_homer_peak_annotation true --run_chipseeker true --run_chipseeker_compare true --publish_frip true --bigwigcompare_binsize 5 --genome hg38 --run_pygenometracks_top10 --blacklist assets/blacklists/hg38-blacklist.bed --run_promoter_gc_diffbind true --promoter_gc_contrasts assets/promoter_gc_contrasts.example_33K.tsv -resume --pygt_peak_flank 5000 --pygt_window_bp 0 --pygt_rank_mode by_feature --pygt_feature_types promoter,TES,UTR,exon,intron,intergenic --pygt_feature_anchor_window 3000

## 2026_05_20
  module load Java/17.0.6 && nextflow run main.nf --input samplesheet_33K.csv --outdir results_human_33K_final --normalisation_mode Spikein -profile singularity,slurm -work-dir work_human_33K_final --peakcaller macs2 --run_homer_peak_annotation true --run_chipseeker true --run_chipseeker_compare true --run_pygenometracks_top10 true --blacklist assets/blacklists/hg38-blacklist.bed --pygt_peak_flank 5000 --pygt_window_bp 0 --pygt_rank_mode by_feature --pygt_feature_types promoter,TES,UTR,exon,intron,intergenic --pygt_feature_anchor_window 5000 --with_report true --genome hg38  -resume --run_deseq2_peak_analysis --deseq2_contrasts assets/promoter_gc_contrasts.example_33K.tsv --with_report true --promoter_gc_contrasts assets/promoter_gc_contrasts.example_33K.tsv
```


module load Java/17.0.6 && nextflow run main.nf --input samplesheet.csv --outdir results_human_final --normalisation_mode Spikein --normalisation_mode_dual true --normalisation_c 10000 -profile singularity,slurm -work-dir work_human_final --peakcaller macs2 --run_homer_peak_annotation true --run_chipseeker true --run_chipseeker_compare true --run_pygenometracks_top10 true --blacklist assets/blacklists/hg38-blacklist.bed --run_promoter_gc_diffbind true --pygt_peak_flank 5000 --pygt_window_bp 0 --pygt_rank_mode by_feature --pygt_feature_types promoter,TES,UTR,exon,intron,intergenic --pygt_feature_anchor_window 5000 --with_report true --genome hg38 --promoter_gc_contrasts assets/promoter_gc_contrasts.example.tsv


## 2026

> Reconstructed 2026-11-23: these lines were outside a code fence and had wrapped mid-token
> (`--run` + `_deseq2_peak_analysis`), so the command could not be copy-pasted. A duplicate
> of the same command was removed. Verify before relying on it.

```bash
module load Java/17.0.6 && nextflow run main.nf \
  --input samplesheet_33K.csv \
  --outdir results_ad5_33K_final \
  --normalisation_mode Spikein \
  -profile singularity,slurm \
  -work-dir work_ad5_33K_final \
  --peakcaller macs2 \
  --run_homer_peak_annotation true \
  --run_chipseeker true \
  --run_chipseeker_compare true \
  --run_pygenometracks_top10 true \
  --pygt_peak_flank 10000 \
  --pygt_window_bp 0 \
  --pygt_rank_mode by_feature \
  --pygt_feature_types promoter,TES,UTR,exon,intron,intergenic \
  --pygt_feature_anchor_window 10000 \
  --gtf Ad5_genome/Ad5_v9.1.Simple_combined.gtf --macs_gsize 100000 \
  --run_deseq2_peak_analysis \
  --deseq2_contrasts assets/promoter_gc_contrasts.example_33K.tsv \
  --with_report true \
  --promoter_gc_contrasts assets/promoter_gc_contrasts.example_33K.tsv \
  --run_homer_motifs true --publish_frip true --run_promoter_gc_diffbind true --fasta Ad5_genome/Adenovirus-Ad5.fasta
```

## Table of Contents
- [All changes at a glance](#all-changes-at-a-glance)
- [Homer Motif Analysis](#homer-motif-analysis)
- [Signal at splice sites](#signal-at-splice-sites-2026-12-14)
- [Whole-genome viral tracks](#whole-genome-viral-tracks-2026-12-07)
- [QC page and results page](#qc-page-and-results-page-2026-12-06)
- [Motif table PDFs without an SVG converter](#motif-table-pdfs-without-an-svg-converter-2026-12-06)
- [First peak of the count table](#first-peak-of-the-count-table-2026-12-04)
- [Enrichment over the control antibody](#enrichment-over-the-control-antibody-2026-12-04)
- [Lists and genome tracks for the bench](#lists-and-genome-tracks-for-the-bench-2026-12-04)
- [Replicate QC: top-peak recovery and cross-replicate signal](#replicate-qc-top-peak-recovery-and-cross-replicate-signal-2026-12-04)
- [Spike-in QC](#spike-in-qc-2026-12-02)
- [DESeq2 gene names and excluded contigs](#deseq2-gene-names-and-excluded-contigs-2026-12-01)
- [Replicate QC on signal at peaks](#replicate-qc-on-signal-at-peaks-2026-12-01)
- [Fragment size on host vs virus](#fragment-size-on-host-vs-virus-2026-12-01)
- [DESeq2 with spike-in size factors](#deseq2-with-spike-in-size-factors-2026-12-01)
- [HOMER background cap](#homer-background-cap-2026-11-30)
- [Repeat Check on HOMER Peak Sets](#repeat-check-on-homer-peak-sets)
- [Dual Normalization Feature](#dual-normalization-feature)
- [BigWig Subtraction](#bigwig-subtraction)
- [Merged Peaks Table](#merged-peaks-table)
- [Read Count Annotation](#read-count-annotation)
- [Peak Feature Annotation Plot](#peak-feature-annotation-plot)
- [ChIPseeker Enhanced Visualizations](#chipseeker-enhanced-visualizations)
- [Genome Track Snapshots (pyGenomeTracks)](#genome-track-snapshots-pygenometracks)
- [Promoter GC Differential Binding (Top-N Raw P-value Mode)](#promoter-gc-differential-binding-top-n-raw-p-value-mode)
- [Additional Custom Flags](#additional-custom-flags)
- [Comprehensive HTML Report Generation](#comprehensive-html-report-generation)
- [Species Composition (per-species read counts)](#species-composition-per-species-read-counts)
- [PeakSignalProfiler](#peaksignalprofiler)
- [Split Metagene (TSS / TES, grouped genes)](#split-metagene-tss--tes-grouped-genes)
- [Parameters not yet documented](#parameters-not-yet-documented)
- [Version Information](#version-information)
- [Validation Status](#validation-status)

---

## Homer Motif Analysis

**Date Added:** February 6, 2026
**Purpose:** Perform de novo and known motif discovery in peak regions using Homer

### Background

[Homer](http://homer.ucsd.edu/homer/motif/) (Hypergeometric Optimization of Motif EnRichment) is a comprehensive suite for motif discovery and next-generation sequencing analysis. This integration adds motif finding capabilities to identify:
- **De novo motifs**: Novel transcription factor binding motifs enriched in peaks
- **Known motifs**: Enrichment of previously characterized motifs from databases
- **Motif locations**: Precise positions of motifs within peak regions

Motif analysis is performed on:
1. **Merged peaks** - Combined peak set across all samples
2. **Consensus peaks** - Group-specific consensus peaks (per experimental group)

### Usage

Enable Homer motif analysis:

```bash
nextflow run main.nf \
  --run_homer_motifs true \
  --homer_motif_size 200 \
  ... other parameters ...
```

**Parameters:**
- `--run_homer_motifs` (default: false) - Enable/disable Homer motif finding
- `--homer_motif_size` (default: 200) - Size of region for motif finding (bp)
  - Use 200 for promoters
  - Use `given` to use exact peak size
  - Use 50-200 for sharp histone marks (H3K4me3)
  - Use 500-1000 for broad marks (H3K27me3)

### Output

Located in: `results/03_peak_calling/09_homer_motifs/`

**Merged peaks:**
- `merged_peaks/merged_peaks_motifs/` - Complete Homer output directory
- `merged_peaks/merged_peaks_motifs/homerResults.html` - Main results page
- `merged_peaks/merged_peaks_motifs/knownResults.txt` - Known motif enrichment table
- `merged_peaks/merged_peaks_motifs/homerMotifs.all.motifs` - All discovered de novo motifs

**Consensus peaks (per group):**
- `consensus_peaks/{group}_motifs/` - One directory per experimental group
- `consensus_peaks/{group}_motifs/homerResults.html` - Group-specific results
- `consensus_peaks/{group}_motifs/knownResults.txt` - Group-specific known motifs

**Summary Reports:**
- `Known_Motifs_Summary.txt` - Comprehensive comparison of known motifs across all groups
- `DeNovo_Motifs_Summary.txt` - Comprehensive comparison of de novo motifs across all groups

### Key Output Files

| File | Description |
|------|-------------|
| `homerResults.html` | Interactive HTML with motif logos, statistics, and target sequences |
| `knownResults.txt` | Table of known motif enrichment (p-values, % targets, % background) |
| `motifN.motif` | Individual de novo motif files (position weight matrices) |
| `homerMotifs.all.motifs` | Combined file of all discovered motifs |
| `motifN.similar.motifs.html` | Similar known motifs for each de novo motif |
| **`Known_Motifs_Summary.txt`** | **Cross-group comparison of top 10 known motifs** |
| **`DeNovo_Motifs_Summary.txt`** | **Cross-group comparison of top 10 de novo motifs** |

### Summary Reports Format

The automatically generated summary reports provide:

**Per-Group Analysis:**
- Top 10 motifs ranked by p-value
- Motif name, consensus sequence, p-value, and % of peaks containing the motif
- Separate sections for merged peaks and each consensus peak group

**Cross-Group Comparison:**
- Shared motifs between groups
- Unique motifs per group
- Side-by-side comparison of enrichment statistics
- Merged peaks vs. consensus peaks comparison

**Example Summary Output:**
```
====================================================================================================
Peak Set: merged_peaks
====================================================================================================

  Rank   Motif                                    Consensus             P-value          % Target
  ------ ---------------------------------------- -------------------- --------------- ----------
  1      RAD51                                    GCTGGGCG             1e-89            45.3
  2      E2F1                                     TTTCGCGC             1e-42            28.7
  3      TP53                                     RRRCWWGYYY           1e-23            18.2

====================================================================================================
MOTIF COMPARISON ACROSS GROUPS
====================================================================================================

GROUP_A vs GROUP_B:
  Shared motifs: 8
    - RAD51
    - E2F1
    - TP53
  Unique to GROUP_A: 2
  Unique to GROUP_B: 2
```

### Interpreting Results

**Known Motifs Table (`knownResults.txt`):**
- **Motif Name**: Transcription factor or motif ID
- **Consensus**: Best matching sequence
- **P-value**: Statistical significance of enrichment
- **Log P-value**: -log10(p-value) for visualization
- **% of Target**: Percentage of peaks containing motif
- **% of Background**: Percentage in background sequences

**De novo Motifs:**
- Ranked by enrichment p-value
- Include sequence logos and position weight matrices
- Can be compared against known motif databases

### Implementation Details

**Files Modified:**

1. **`modules/local/homer/findmotifsgenome/main.nf`**
   - New module wrapping `findMotifsGenome.pl`
   - Inputs: BED file, genome FASTA, motif size
   - Outputs: Complete Homer directory, HTML results, known motifs table

2. **`workflows/cutandrun.nf`**
   - Added `HOMER_FINDMOTIFSGENOME_MERGED` for merged peaks analysis
   - Added `HOMER_FINDMOTIFSGENOME_CONSENSUS` for consensus peaks analysis
   - Integrated after peak merging/consensus steps

3. **`conf/modules.config`**
   - Added publishDir: `03_peak_calling/09_homer_motifs/`
   - Configured CPU usage: `-p 4` (4 cores for motif finding)
   - Separate outputs for merged and consensus peaks
   - Summary reports published to top-level motifs directory

4. **`nextflow.config`**
   - Added parameters: `run_homer_motifs` and `homer_motif_size`

5. **`modules/local/python/summarize_homer_motifs.nf`**
   - New module that parses all Homer results
   - Generates Known_Motifs_Summary.txt and DeNovo_Motifs_Summary.txt
   - Compares motifs across groups automatically
   - Runs after all Homer analyses complete

### Use Cases

1. **Transcription factor discovery:** Identify enriched TF binding sites in ChIP-seq peaks
2. **Co-factor analysis:** Find motifs co-occurring with primary target
3. **Condition comparison:** Compare motifs between different experimental groups
4. **Motif evolution:** Track motif changes across time points or treatments
5. **Validation:** Confirm expected TF binding in immunoprecipitation experiments

### Notes

- Homer automatically selects background regions matched for GC content
- Motif finding is computationally intensive; runs with 4 CPUs by default
- Results are best interpreted in context of known biology/literature
- Multiple testing correction is applied automatically
- De novo motifs are compared against JASPAR, TRANSFAC, and other databases

### Example Output Interpretation

For a RAD51 ChIP-seq experiment:
```
Known Motifs:
  1. RAD51(Homeo)/K562-RAD51-ChIP-Seq  P-value: 1e-50  % Targets: 45.2%
  2. E2F1(E2F)/Hela-E2F1-ChIP-Seq      P-value: 1e-23  % Targets: 28.7%
```

This suggests:
- Primary RAD51 binding motif is highly enriched (expected)
- E2F1 co-factor binding is also enriched (interesting biological insight)

---

## Signal at splice sites (2026-12-14)

New default step (`--run_splice_site_profile`, on; runs inside the bench
validation subworkflow) that writes `04_reporting/splice_site_profile/`. For
every target group it plots the average signal per base from 500 bp of intron
into 75 bp of exon at the 3' splice site and at the 5' splice site of internal
host exons, each replicate minus its paired control, replicates as thin lines.
The layout follows Figure 1D of Glaich et al., Nucleic Acids Res 2019
(doi:10.1093/nar/gkz338). Unlike that panel, every internal exon is averaged
and none is selected for carrying signal, and the optional reference
(`--splice_profile_reference`, for example an H3 group) is a separate row and
not a second y axis. The results page embeds the figures. Full description:
[docs/SPLICE_SITE_PROFILE.md](docs/SPLICE_SITE_PROFILE.md).

2026-12-17: `--splice_profile_contigs Ad5` adds one more profile per named
contig in `splice_site_profile/<contig>/`, over every unique acceptor and donor
of that contig. The host profile is unchanged. With tens of sites and
overlapping windows these curves are a description, not a test.

## Fragment size by class (2026-12-17)

2026-12-18 fix: the module passed `params.species_composition_host` (for
example `human`) as the host genome label, but `FRAGSIZE_BY_GENOME_COUNT`
writes the literal `host` in the genome column, so the step stopped the run
with "no genome called 'human' in the tables". It now passes `host`.
`fragsize_classes.py` 1.0.1 also falls back to `host` with a note, and a run
with no host genome at all now writes the composition table and says why there
is no index instead of aborting: this step must not stop a pipeline that has
already done the expensive work.

`PLOT_FRAGSIZE_BY_GENOME` 1.1.0 also runs `fragsize_classes.py` on the
per-sample tables it already reads, so this costs no second pass over the BAMs.
It writes `fragsize_classes.composition.tsv` (the share of each genome's
fragments in each size class), `fragsize_classes.index.tsv` and
`fragsize_classes.png` into `04_reporting/fragment_size_by_genome/`, and the QC
page shows them.

The index is (viral fragments of the class / host fragments) in a target over
the same ratio in its paired control, reported under both host denominators:
`idx_total` over all host fragments and `idx_sameclass` over host fragments of
the same class. They can disagree, and when they do it is the host denominator
that moved - in one run `idx_sameclass` read 1.28-1.61 at 1-120 bp while `idx_total` read
0.88-0.98 for the same libraries.

Every control group's replicates are also run against each other through the
same formula, and that spread is drawn as a band behind each class: an index is
not readable without it. One null pair is drawn as a line rather than a band,
and the README says how many pairs the null rests on. Full description:
[docs/FRAGSIZE_CLASSES.md](docs/FRAGSIZE_CLASSES.md).

## Peak calling on a viral contig (2026-12-17)

New optional step (`--run_virus_fixed_lambda`, off) that writes
`04_reporting/virus_fixed_lambda/<contig>/`. MACS2 runs with the genome size
set to the contig rather than to the whole combined reference, and - in the
same step, not on request - with the two comparisons that have to stand beside
it: a control group's replicates against each other, and the swapped call. A
target region is reported only after every region the nulls returned has been
subtracted, and the README carries a verdict saying what the nulls allow the
run to claim.

This is not a flag because the failure it catches is invisible without it. A
virus-only re-call of this lab's Ad5 data raised the region count 8.5-fold and
looked like recovered signal; two IgG replicates against each other then
returned more regions than any real comparison in the experiment, and 14 of 18
reproducible target regions were also called by IgG against IgG. When the
nulls win, the verdict says so and points at `run_viral_window_db`, which
counts windows and lets edgeR estimate replicate variation from the data.

Contigs default to `species_composition_viral`; one the reference does not
carry is skipped with a note rather than stopping the run. The results page
draws the region counts itself, so the picture is there whether or not
matplotlib is in the MACS2 image. Full description:
[docs/VIRUS_FIXED_LAMBDA.md](docs/VIRUS_FIXED_LAMBDA.md).

Two fixes went with it. `VIRAL_WINDOW_COUNTS` and the new module take the
sample table as a FILE: interpolating it into a heredoc put a line at column 0
in the script block, which stops Nextflow dedenting the block, so `versions.yml`
kept its own `END_VERSIONS` line. And a stray comment fragment on the
`viral_db_contrasts` line in `nextflow.config` was returned to
`split_metagene_length_match_bin`, where it belongs.

## Whole-genome viral tracks (2026-12-07)

New default step (`--run_viral_genome_tracks`, on; runs inside the bench
validation subworkflow) that writes `04_reporting/viral_genome_tracks/`. For
every contig in `species_composition_viral` (default `Ad5,HSV17_NR`) that is in
the bigWig files, and every target group, it draws the group's replicates, the
replicates of its control antibody and the genes of the contig, all rows of a
figure on one y axis. It uses the pipeline's per-sample bigWig files, so the
tracks carry the run's normalisation and the figure says which: spike-in only,
or spike-in and target abundance when `normalisation_mode_dual` is on. The
results page embeds the figures and now also lists the top de novo motifs per
group with a weak / ok mark. Full description:
[docs/VIRAL_GENOME_TRACKS.md](docs/VIRAL_GENOME_TRACKS.md).

## QC page and results page (2026-12-06)

`with_report` (now on by default, needs `run_multiqc`) writes two
self-contained HTML files into `<outdir>/report/`:
`cutandrun_qc_report.html` (did the experiment work?) and
`cutandrun_results_report.html` (what can be taken to the bench?). Both open
with one verdict per antibody group from the replicate checks. The results
page shows each comparison three ways at adjusted p-values only, and warns when
a group did not replicate, when changes appear only under spike-in scaling, or
when the control-antibody test was skipped or thin. `bin/cutandrun_reports.py`
uses the Python standard library only and lists what it could not find instead
of guessing. The step runs last and is never cached. It replaces
`bin/report_generator/` (Jinja2, packages installed at run time, a raw p-value
section), which was removed together with three test HTML files in the repo
root. Full description: [docs/REPORTS.md](docs/REPORTS.md).

## Motif table PDFs without an SVG converter (2026-12-06)

The known and de novo motif PDFs showed "No logo" in every row under
Singularity, because the task container has neither `cairosvg` nor
`rsvg-convert`. `bin/create_motif_comparison_tables.py` now draws the logo
with matplotlib from HOMER's motif matrix (`knownResults/known<N>.motif`,
`homerResults/motif<N>.motif`) when no converter is available.

## First peak of the count table (2026-12-04)

`read.delim(counts_table, skip = 1)` skipped the commented deepTools header and
then took the next line, the first peak, as column names. That peak was left
out of every DESeq2 contrast. Both DESeq2 scripts now pass `header = FALSE`.
Results were otherwise correct; fold changes on the other peaks move only
through multiple-testing correction. Contrasts run before this date are one
peak short.

## Enrichment over the control antibody (2026-12-04)

New step for every DESeq2 contrast (`--run_deseq2_enrichment_interaction`, on).
It fits `~ antibody + treatment + antibody:treatment` over the target and its
control antibody in both conditions and reports whether a peak's enrichment
over its own control changes. Anything that moves target and control together
(more DNA released by treated cells, different library yield) cancels, and no
spike-in is needed. It cannot see a change shared by every peak. A contrast
whose two conditions share one control group is skipped with a
`*_SKIPPED.txt` note. Technical libraries of one biological replicate are
summed. Output next to the other DESeq2 files. Full description:
[docs/DESEQ2_ENRICHMENT_INTERACTION.md](docs/DESEQ2_ENRICHMENT_INTERACTION.md).

## Lists and genome tracks for the bench (2026-12-04)

New default step (`--run_bench_validation`, on) that writes
`04_reporting/for_bench_validation/`: reproducible peaks per target group, and
for every contrast the increased and decreased peaks with position, nearest
gene and location, a per-gene table, genome tracks of the top loci with all
replicates on one scale, and a README. Each changed peak says whether it is
significant with median-of-ratios size factors or with spike-in size factors
only, whether its enrichment over the control antibody also changes
(`survives_enrichment_test`), a priority and a caution. It selects from
existing results and runs no new test. Full description:
[docs/BENCH_VALIDATION.md](docs/BENCH_VALIDATION.md).

## Replicate QC: top-peak recovery and cross-replicate signal (2026-12-04)

`bin/peak_signal_replicate_qc.py` (1.1.2) adds two checks to the replicate QC
step. Top-peak recovery: the share of one replicate's N strongest peaks that
the other replicate also calls, with each replicate ranked against its own
paired control. Cross-replicate signal: signal over control, measured in the
replicate that did not call the peak, at shared peaks, one-replicate-only
peaks and background. Outputs `peak_signal_qc.top_peak_recovery.*` and
`peak_signal_qc.cross_replicate_signal.*`. Sample names with a technical
replicate suffix (`_T1`) are accepted. Full description:
[docs/PEAK_SIGNAL_REPLICATE_QC.md](docs/PEAK_SIGNAL_REPLICATE_QC.md).

## Spike-in QC (2026-12-02)

New default step (`--run_spikein_qc`, on) in a subworkflow of its own. Per
sample it counts spike-in pairs raw, at MAPQ >= `spikein_qc_min_mapq` (10),
and cross-mapped to the target genome, and reports spike-in pairs per 1,000
target pairs. Per group it reports the spread between replicates and warns
above `spikein_qc_max_fold` (2.0). `--spikein_nucleosome_seqs` takes an
optional table of barcoded nucleosome spike-in sequences to count in the
reads. It reports only; no scale factor is changed. Output in
`04_reporting/spikein_qc/`. Full description:
[docs/SPIKEIN_QC.md](docs/SPIKEIN_QC.md).

## DESeq2 gene names and excluded contigs (2026-12-01)

`nearest_gene` was `NA` for annotations without a `gene_name` attribute. The
label now falls back through `gene_name`, `gene`, `Name`, `locus_tag`,
`gene_id`, `ID`. `--deseq2_exclude_contigs` (a regular expression, set by
default to mitochondrial, EBV, unplaced, random, alt and fix contigs) removes
peaks on those contigs before testing and writes `<prefix>_excluded_contigs.tsv`.

## Replicate QC on signal at peaks (2026-12-01)

New default step (`--run_peak_signal_qc`, on): a clustered correlation heatmap
and a PCA on counts at the merged peaks, plus `replicate_summary.tsv`, which
compares replicate-vs-replicate agreement with target-vs-IgG agreement on each
group's own peaks. Output in `04_reporting/peak_signal_replicate_qc/`. Reads
existing tables only. Full description:
[docs/PEAK_SIGNAL_REPLICATE_QC.md](docs/PEAK_SIGNAL_REPLICATE_QC.md).

2026-12-02: the heatmap colour scale is set on the off-diagonal values and the
diagonal is drawn grey, so replicate differences are visible.

The headroom of `workflow CUTANDRUN` under the 65535 limit is given at the top
of this file.

## Fragment size on host vs virus (2026-12-01)

New default step (`--run_fragsize_by_genome`, on). For every paired-end sample
it tabulates fragment length separately on the host and on each viral contig,
from the duplicate-marked BAMs, and draws one figure: a panel per sample group,
a line per replicate. Output in `04_reporting/fragment_size_by_genome/`.
Host and viral contigs are the `species_composition_*` ones. Full description:
[docs/FRAGSIZE_BY_GENOME.md](docs/FRAGSIZE_BY_GENOME.md).

## DESeq2 with spike-in size factors (2026-12-01)

In `Spikein` mode each DESeq2 peak contrast is also run with size factors from
the spike-in alignment, because the default median-of-ratios normalisation
cannot see a change that moves all peaks together. Adds `_global_shift.tsv`,
`_size_factors.tsv` and `_spikein` result files next to the unchanged
originals. `--deseq2_spikein_size_factors false` switches it off. Full
description: [docs/DESEQ2_SPIKEIN.md](docs/DESEQ2_SPIKEIN.md).

## HOMER background cap (2026-11-30)

`--homer_background_max_regions` (default 400000, 0 = off) caps the matched
background by a fixed stride over the coordinate-sorted windows.
`findMotifsGenome.pl` scans every sequence given with `-bg`; at
`homer_background_min_cov 1` the pool is about 4.7 million windows, which ran
past both the 8 h and the retried 16 h allocation. `homer_background.log` now
reports `strided N -> M (every Kth window)` and a `bg:peak ratio`. The
too-small check is `min(5 x peaks, 100000)`. HOMER also now runs with
`-p ${task.cpus}` instead of a fixed `-p 4`.

## Repeat Check on HOMER Peak Sets

Added 2026-11-30 (Katharina E. Hayer, co-created with Claude). Full description:
[docs/REPEAT_CHECK.md](docs/REPEAT_CHECK.md).

Asks whether the de novo motifs of a peak set come from one repeat family. For
the merged peaks and each consensus set it reports the fraction of HOMER target
windows overlapping every repeat class, family and name against the same
fraction in the HOMER background, then reruns `findMotifsGenome.pl` with the
flagged repeats removed from targets and background alike.

```bash
--run_homer_motifs true --run_repeat_overlap true \
--repeat_annotation /path/to/rmsk.txt.gz \
--repeat_filter auto        # or none, or a regex such as MIR
```

Output: `03_peak_calling/09_homer_motifs/repeat_check/<peak set>/`.

Files: `bin/repeat_overlap.py`, `modules/local/python/repeat_overlap.nf`,
`subworkflows/local/repeat_motif_check.nf`, `tests/repeat_overlap/`.
The call in `workflows/cutandrun.nf` is kept to a few lines because of the
65535 code unit limit on the workflow body.

## Dual Normalization Feature

![Dual normalization, synthetic example](docs/figures/fig_dual_normalisation.png)

*Synthetic example, not a result.* The left panel is the input: one sample
carries roughly three times the target-genome reads of the others. The right
panel is the consequence - spike-in alone leaves that sample scaled like the
rest, while dual normalization divides by its target abundance and pulls it
down. Regenerate with `docs/figures/make_readme_figures.py`.

**Date Added:** February 6, 2026
**Purpose:** Enable normalization by both spike-in genome (E. coli) and target genome (e.g., HSV) abundance

### Background
Standard spike-in normalization corrects for technical variation in ChIP efficiency between samples using:
```
scale_factor = normalisation_c / spike_in_aligned_reads
```

However, this doesn't account for biological variation in target genome abundance (e.g., different viral loads, genome copy numbers). The dual normalization feature addresses both:

```
scale_factor = (normalisation_c / spike_in_reads) × (mean_target_reads / sample_target_reads)
```

This provides:
- **Technical normalization** (spike-in): Corrects for ChIP efficiency differences
- **Biological normalization** (target genome): Corrects for viral load or genome abundance differences

### Usage

Enable dual normalization by adding the parameter:

```bash
nextflow run main.nf \
  --normalisation_mode Spikein \
  --normalisation_mode_dual true \
  --normalisation_c 10000 \
  ... other parameters ...
```

**Requirements:**
- Must be used with `--normalisation_mode Spikein`
- Requires spike-in genome alignment (default: E. coli K12-MG1655)
- Target genome alignment statistics must be available

### Implementation Details

**Files Modified:**

1. **`nextflow.config`**
   - Added parameter: `normalisation_mode_dual = false` (default: disabled)

2. **`subworkflows/local/prepare_peakcalling.nf`**
   - Added inputs: `target_metadata` and `mean_target_reads`
   - Modified spike-in normalization to:
     - Load both spike-in and target genome alignment metadata
     - Calculate mean target reads across all samples
     - Apply dual factor: `spikein_factor × target_abundance_factor`
   - Added logging to show individual sample scale factors

3. **`workflows/cutandrun.nf`**
   - Added channel to calculate mean target genome reads
   - Passes `ch_metadata_bt2_target` and `ch_mean_target_reads` to PREPARE_PEAKCALLING
   - Calculation only performed when `normalisation_mode_dual = true`

4. **`nextflow_schema.json`**
   - Added `normalisation_mode_dual` parameter definition with help text

### Output Changes

When enabled, scale factors in bigWig files and bedGraph files will reflect both normalizations. The pipeline will log each sample's:
- Spike-in normalization factor
- Target genome abundance factor
- Final combined scale factor

### Example Use Cases

1. **Viral CUT&RUN experiments:** Normalize for both ChIP efficiency and viral genome copy number across infection time points
2. **Copy number variation studies:** Account for both technical and biological variation when genome abundance varies
3. **Multi-condition experiments:** Compare samples with different target genome abundance (e.g., drug treatments affecting viral replication)

### Notes

- If target genome alignment data is missing or zero, falls back to spike-in normalization only
- Mean target reads calculated only from samples with valid alignment counts (> 0)
- Dual normalization factor is multiplicative, not additive
- Compatible with all downstream peak calling and visualization steps

---

## BigWig Subtraction

**Date Added:** Prior to February 6, 2026
**Purpose:** Generate background-subtracted bigWig files (ChIP - IgG control)

### Usage

```bash
nextflow run main.nf \
  --run_bigwig_subtract true \
  --use_control true \
  ... other parameters ...
```

### Files Generated

Located in: `results/03_peak_calling/07_bigwig_minus_igg/`

For each target sample:
- `{sample}.log2ratio.bigWig` - Log2(ChIP/Control)
- `{sample}.subtract.bigWig` - ChIP - Control (linear subtraction)

### Implementation

- Uses `deeptools bigwigCompare` with both `--operation log2` and `--operation subtract`
- Control matching: Targets with replicate N use control replicate N
- Channel matching: Uses `.combine()` + `.filter()` for many-to-one mapping (multiple targets can use same control)
- Integrated into IGV session XML automatically

---

## Merged Peaks Table

**Date Added:** Prior to February 6, 2026
**Purpose:** Create Homer mergePeaks-style presence/absence matrix for peaks across all samples

### Usage

Automatically runs when peak calling is enabled.

### Output

Located in: `results/03_peak_calling/08_merged_peaks_table/`

- `merged_peaks_table.txt` - Tab-delimited table with peak presence (1/0) per sample
- `merged_peaks.bed` - BED file of merged peak regions

### Table Format

```
PeakID  Chr    Start    End      Length  Sample1  Sample2  Sample3  Total
Peak_1  chr1   1000     1500     500     1        0        1        2
Peak_2  chr1   2000     2300     300     1        1        1        3
```

### Implementation

- Module: `modules/local/python/merge_peaks_table.nf`
- Merges overlapping peaks using 50% overlap threshold
- Creates binary presence/absence matrix
- Counts total samples with each peak

---

## Read Count Annotation

**Date Added:** Prior to February 6, 2026
**Purpose:** Annotate merged peaks with read counts from all BAM files using deeptools multiBamSummary

### Usage

Automatically runs after merged peaks table generation.

### Output

Located in: `results/03_peak_calling/08_merged_peaks_table/`

- `all_samples.npz` - Binary numpy matrix (for deeptools)
- `all_samples.tab` - Tab-delimited read counts per peak per sample

### Table Format

```
#chr   start   end     Sample1.bam     Sample2.bam     Sample3.bam
chr1   1000    1500    245             12              189
chr1   2000    2300    567             523             601
```

### Implementation

- Module: `modules/nf-core/deeptools/multibamsummary_bed/main.nf`
- Uses `multiBamSummary BED-file` mode
- Counts reads overlapping each merged peak region
- Includes all BAM files (targets and controls)
- Sample order is sorted alphabetically for consistency

### Use Cases

- Differential binding analysis
- Quantitative comparison of peak intensities
- Statistical testing between conditions
- Input for downstream clustering/heatmaps

---

## Peak Feature Annotation Plot

![Peak feature annotation, synthetic example](docs/figures/fig_peak_feature_annotation.png)

*Synthetic example, not a result.* Each bar is one sample's peaks distributed
over genomic features. The shape to look for is a promoter-dominated profile for
a positive control such as H3K4me3 against a more intronic/intergenic profile
for a sequence-specific factor.

**Date Added:** March 19, 2026
**Purpose:** Plot where each replicate's peaks are located across genomic features (Promoter, 5' UTR, 3' UTR, Exon, Intron, Intergenic, etc.) using HOMER `annotatePeaks.pl`

### Background

This feature runs HOMER peak annotation on each replicate peak BED and then builds a stacked bar plot of feature composition per replicate, similar to classic genome-distribution plots in ChIP/CUT&RUN figures.

Each replicate bar includes:
- **Feature composition** as percent of peaks
- **N peaks** (total peaks in that replicate)
- **Mean GC%** across annotated peaks

### Usage

Enable peak annotation plot generation:

```bash
nextflow run main.nf \
  --run_homer_peak_annotation true \
  --homer_peak_annotation_tss_dist 1000,2000,3000 \
  ... other parameters ...
```

### Parameters

- `--run_homer_peak_annotation` (default: `false`)
  - Run HOMER `annotatePeaks.pl` on **replicate-level primary peaks** and generate summary plots/tables.
- `--homer_peak_annotation_tss_dist` (default: `1000,2000,3000`)
  - Passed to HOMER `annotatePeaks.pl -d` to control TSS/promoter distance windows.

### Output

Located in: `results/03_peak_calling/10_peak_feature_annotation/`

- `homer_peak_annotation.stacked_bar.png` - Replicate stacked bar figure
- `homer_peak_annotation.stacked_bar.pdf` - Vector PDF of same figure
- `homer_peak_annotation.feature_percent_table.tsv` - Wide table used for plotting (% per feature per replicate)
- `homer_peak_annotation.feature_summary.tsv` - Long-format feature counts/percentages
- `homer_peak_annotation.sample_stats.tsv` - Per-replicate peak count and mean GC%
- `homer_peak_annotation.gc_per_peak.tsv` - Per-peak GC percentages used for plotting/statistics
- `homer_peak_annotation.gc_by_sample.tsv` - Per-replicate GC summary (count, mean, median, SD)
- `homer_peak_annotation.gc_by_sample.png` - GC distribution boxplot across replicates
- `homer_peak_annotation.gc_by_sample.pdf` - Vector PDF of GC distribution boxplot
- `homer_peak_annotation.functional_enrichment.tsv` - Top GO BP enrichment terms per sample from annotatePeaks gene assignments
- `homer_peak_annotation.raw_annotation_summary.tsv` - Raw HOMER annotation categories summary

Raw per-replicate HOMER tables are in:

- `results/03_peak_calling/10_peak_feature_annotation/annotatepeaks_raw/*.annotatePeaks.txt`

### Implementation Details

**Files Added/Modified:**

1. **`modules/local/homer/annotatepeaks/main.nf`**
  - New HOMER module for `annotatePeaks.pl`
  - Inputs: replicate peak BED, genome FASTA, GTF annotation, TSS distance windows
  - Uses `-CpG` to include `CpG%` and `GC%` columns in output tables
  - Output: `{sample}.annotatePeaks.txt`

2. **`modules/local/python/summarize_peak_annotations.nf`**
  - New summarization/plot process
  - Combines all replicate annotation outputs into final reports and figures

3. **`bin/summarize_peak_annotations.py`**
  - Parses HOMER annotation tables
  - Keeps raw HOMER categories and mapped feature classes
  - Generates stacked bars with N and GC labels per replicate
  - Exports per-peak and per-sample GC summaries plus GC distribution plots
  - Runs sample-wise functional enrichment (GO BP via gseapy/Enrichr) from annotatePeaks gene columns

4. **`workflows/cutandrun.nf`**
  - Integrated module execution in the peak-calling section
  - Runs on replicate primary peaks (`ch_peaks_primary`)

5. **`conf/modules.config`**, **`nextflow.config`**, **`nextflow_schema.json`**
  - Added process publish rules and user-facing parameters

---

## ChIPseeker Enhanced Visualizations

![Distance to TSS, synthetic example](docs/figures/fig_chipseeker_tss_distance.png)

*Synthetic example, not a result.* Distance from each peak to the nearest TSS.
The dotted lines mark the promoter window set by `--chipseeker_tss_dist`
(default 3000), which is the cut that decides what counts as a promoter peak
everywhere downstream.

**Date Added:** March 23, 2026
**Purpose:** Generate publication-quality peak annotation plots using Bioconductor's ChIPseeker package, complementing HOMER output

### Background

[ChIPseeker](https://bioconductor.org/packages/release/bioc/html/ChIPseeker.html) is an R/Bioconductor package for annotating ChIP-seq data and generating elegant visualizations. This module produces several high-quality plots from HOMER-annotated peaks:

- **Pie charts** showing genomic annotation distribution
- **Bar plots** for comparing annotation across samples
- **Upset plots** for complex overlapping annotations
- **Distance-to-TSS plots** showing peak position distributions
- **TSS heatmaps** (optional, per-sample binding profiles)

### Usage

Enable ChIPseeker visualization:

```bash
nextflow run main.nf \
  --run_homer_peak_annotation true \
  --run_chipseeker true \
  --run_chipseeker_compare true \
  ... other parameters ...
```

### Parameters

- `--run_chipseeker` (default: `false`)
  - When enabled with `run_homer_peak_annotation`, generates per-sample ChIPseeker plots from HOMER outputs.
- `--run_chipseeker_compare` (default: `true`)
  - Generates comparative plots across all samples (annotation bar plots, TSS distance comparisons).
- `--chipseeker_tss_dist` (default: `3000`)
  - TSS window size for annotation and TSS profiling (bp on each side).

### Output

Located in: `results/03_peak_calling/10_peak_feature_annotation/`

Per-sample outputs (when `run_chipseeker` is enabled):
- `{sample}_chipseeker_annotation_pie.png/pdf` - Pie chart of annotation categories
- `{sample}_chipseeker_annotation_bar.png/pdf` - Bar plot of annotation categories
- `{sample}_chipseeker_annotation_upset.png/pdf` - Upset plot showing annotation overlaps
- `{sample}_chipseeker_dist_to_tss.png/pdf` - Distribution of peaks relative to TSS
- `{sample}_chipseeker_annotation.tsv` - Full ChIPseeker annotation table

Comparative plots (when `run_chipseeker_compare` is enabled):
- `chipseeker_comparison_annotation_bar.png/pdf` - Stacked annotation across all samples
- `chipseeker_comparison_dist_to_tss.png/pdf` - TSS distribution comparison plot

### Implementation Details

**Files Added:**

1. **`modules/local/r/chipseeker/main.nf`**
   - `CHIPSEEKER_ANNOTATE` process: Reads HOMER output and generates per-sample plots
   - `CHIPSEEKER_COMPARE` process: Generates comparative plots across samples
   - Uses Singularity container: `weishwu/chipseeker:latest`
   - Dependencies: ChIPseeker, TxDb.Hsapiens.UCSC.hg38.knownGene, org.Hs.eg.db, ggplot2

2. **`bin/install_chipseeker_deps.R`**
   - Optional: Pre-install ChIPseeker dependencies for container optimization

3. **`workflows/cutandrun.nf`**
   - Integrated ChIPseeker module execution in peak annotation section
   - Triggered after HOMER peak annotation when `run_chipseeker` is true

### Container Info

The pipeline uses the pre-built Docker image `weishwu/chipseeker` which includes all R dependencies. The image is automatically converted to Singularity format by Nextflow.

To manually build a Singularity image:
```bash
singularity build chipseeker.sif docker://weishwu/chipseeker:latest
```

---

## Genome Track Snapshots (pyGenomeTracks)

Renders a track snapshot for each of the top N consensus peaks per group, so the
peaks a run calls can be eyeballed without opening a browser. Wired in at
`workflows/cutandrun.nf:1416` via `modules/local/python/pygenometracks_top10.nf`,
which calls `bin/plot_top10_peaks_pygenometracks.py` and then pyGenomeTracks 3.9.

![pyGenomeTracks top-N snapshot, synthetic example](docs/figures/fig_pygenometracks_top10.png)

*Synthetic example, not a result.* The track stack is the one the module writes:
the x-axis on top, a gene track from the GTF, the consensus-peak BED in black,
then one bigWig signal track per sample. Colours are the module's own, and they
carry meaning:

| Colour | Meaning |
|---|---|
| `#1f78b4` blue | a replicate of this group |
| `#33a02c` green | a replicate of another group, shown for comparison |
| `#808080` grey | the control replicate, always the last track |

### Usage

```bash
nextflow run main.nf \
  --run_pygenometracks_top10 true \
  --pygt_top_n 10 \
  --pygt_peak_flank 2000 \
  --pygt_rank_mode by_feature \
  --pygt_feature_types promoter,TES,UTR,exon,intron,intergenic \
  --pygt_feature_anchor_window 3000 \
  --pygt_output_format png \
  ... other parameters ...
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--run_pygenometracks_top10` | `false` | Enables the branch |
| `--pygt_top_n` | `10` | Snapshots per group |
| `--pygt_peak_flank` | `2000` | bp added either side of the peak |
| `--pygt_window_bp` | `0` | Fixed window width; `0` means use the peak plus flank |
| `--pygt_rank_mode` | `by_feature` | How the top N are chosen |
| `--pygt_feature_types` | `promoter,TES,UTR,exon,intron,intergenic` | Feature classes eligible under `by_feature` |
| `--pygt_feature_anchor_window` | `3000` | bp window used to anchor a peak to a feature |
| `--pygt_output_format` | `png` | `png`, `pdf`, or `both` |

Requires ChIPseeker and HOMER annotations as inputs, so run it with
`--run_chipseeker true --run_homer_peak_annotation true`.

### Output

```
results/04_consensus_peaks/pygenometracks_top10/<group>/
  top_regions.tsv      # rank, chrom, peak and window coordinates, nearest gene, distance
  top_peaks.bed        # the regions drawn, as BED
  tracks.ini           # the pyGenomeTracks config, regenerate or edit by hand
  <stub>.png / .pdf    # one file per region
```

`tracks.ini` is published, so a figure can be re-rendered or restyled without
re-running the pipeline:
`pyGenomeTracks --tracks tracks.ini --region chr1:41200-49800 --outFileName out.png`.

### IGV sessions

Separately, `IGV_SESSION` (and `IGV_SESSION_DOWNSAMPLED` for the downsampled
visualisation bigWigs) writes an IGV session so the same tracks can be opened
interactively. Note that at `workflows/cutandrun.nf:1324` the line mixing
`IGV_SESSION.out.versions` into the software-versions channel is commented out,
so IGV's version does not reach the versions report.

---

## Promoter GC Differential Binding (Top-N Raw P-value Mode)

![Top-N raw p-value volcano, synthetic example](docs/figures/fig_promoter_gc_volcano_topn.png)

*Synthetic example, not a result.* Drawn to the selection rules defined below:
Top-N per direction ranked by raw p-value then |log2FC| then baseMean; the
random unchanged set drawn without replacement at seed 42; and the top 5 labels
per class. The example uses `--promoter_gc_top_n 200` so the classes stay
legible - the default is 1000.

**Date Added:** April 2026
**Purpose:** Compare promoter GC content for differential binding contrasts even when adjusted p-values are conservative (small n), by providing a ranked raw p-value Top-N mode.

### What this branch does

1. For each contrast, builds a merged peak universe using only peak files from that contrast's `groupA` and `groupB` samples (not all conditions), then annotates with HOMER (including `GeneName`, `GC_percent`, TSS distance).
2. Counts reads per merged peak and runs DESeq2 for `group_a` vs `group_b`.
3. Keeps only peaks that pass a minimum evidence filter before DESeq2 testing:
  - Peak is kept only if it has at least 5 reads in at least one comparison sample (across either condition).
4. Produces standard FDR-based outputs (`loss`, `gain`, `unchanged`) and a second ranked raw p-value Top-N output mode.

### Exact definition of Top 1000 (or Top N)

Top-N is controlled by `--promoter_gc_top_n` (default 1000). Selection is performed as follows:

1. Start from promoter peaks (`abs(DistanceToTSS) <= promoter window`) with non-missing `pvalue` and `log2FoldChange`.
2. Split into two sets:
  - `loss`: `log2FoldChange < 0`
  - `gain`: `log2FoldChange > 0`
3. Rank each set independently by:
  1. raw `pvalue` ascending (most significant first)
  2. `abs(log2FoldChange)` descending (stronger effect first)
  3. `baseMean` descending (higher signal first)
4. Keep first N rows from each set.
5. If fewer than N exist, keep all available rows (no padding).

### Random unchanged peaks used in Top-N plots

For balanced visualization, the branch also samples unchanged promoter peaks:

1. Candidate pool: promoter peaks with `status == unchanged`, non-missing `pvalue`, non-missing `log2FoldChange`.
2. Sample size: `min(top_n, number_of_available_unchanged)`.
3. Sampling is without replacement, fixed seed `42` (reproducible).
4. The same sampled unchanged set is used in both the Top-N GC plots and the raw p-value volcano.

### Exact definition of Top 5 labels on volcano plots

Gene labels are drawn from `GeneName` for both volcano variants.

1. Consider only rows with non-missing significance metric, non-missing `log2FoldChange`, and non-empty `GeneName`.
2. Restrict to `status` in `{loss, gain}`.
3. Rank separately within `loss` and `gain` by:
  1. volcano metric ascending (`padj` for standard volcano, `pvalue` for raw p-value volcano)
  2. `abs(log2FoldChange)` descending
4. Label top 5 `loss` and top 5 `gain`.
5. If fewer than 5 are available in either class, label all available in that class.

### Usage example

```bash
nextflow run main.nf \
  --input samplesheet.csv \
  --outdir results_human_v2 \
  --normalisation_mode Spikein \
  --normalisation_mode_dual true \
  --normalisation_c 10000 \
  --peakcaller macs2 \
  --genome hg38 \
  --run_promoter_gc_diffbind true \
  --promoter_gc_group_a TARGET_TREATED \
  --promoter_gc_group_b TARGET_UNTREATED \
  --promoter_gc_fdr 0.2 \
  --promoter_gc_log2fc_cutoff 1.0 \
  --promoter_gc_top_n 1000 \
  --skip_bigwigcompare true \
  -profile singularity \
  -work-dir work_human_v2 \
  -resume
```

Multi-contrast mode (recommended when running many pairwise comparisons):

```bash
# contrasts.tsv
# groupA groupB
# TARGET_TREATED TARGET_UNTREATED
# OTHER_TREATED OTHER_UNTREATED

nextflow run main.nf \
  --input samplesheet.csv \
  --outdir results_human_v2 \
  --normalisation_mode Spikein \
  --normalisation_mode_dual true \
  --normalisation_c 10000 \
  --peakcaller macs2 \
  --genome hg38 \
  --run_promoter_gc_diffbind true \
  --promoter_gc_contrasts contrasts.tsv \
  --promoter_gc_fdr 0.2 \
  --promoter_gc_log2fc_cutoff 1.0 \
  --promoter_gc_top_n 1000 \
  --skip_bigwigcompare true \
  -profile singularity \
  -work-dir work_human_v2 \
  -resume
```

An example file is provided at `assets/promoter_gc_contrasts.example.tsv`.

When `--promoter_gc_contrasts` is provided, it takes precedence and the single `--promoter_gc_group_a/--promoter_gc_group_b` pair is ignored.

### New/updated outputs

Located in: `results/03_peak_calling/11_differential_binding/{group_a}_vs_{group_b}/`

- Standard DESeq2/FDR outputs:
  - `{contrast}.deseq2_results.tsv`
  - `{contrast}.promoter_peaks.tsv`
  - `{contrast}.promoter_loss.tsv`
  - `{contrast}.promoter_gain.tsv`
  - `{contrast}.promoter_not_affected.tsv`
  - `{contrast}.volcano.png/.pdf` (with top-5 gain/loss `GeneName` labels)
- Top-N raw p-value outputs:
  - `{contrast}.top{N}_loss.tsv`
  - `{contrast}.top{N}_gain.tsv`
  - `{contrast}.top{N}_promoter_gc_summary.tsv`
  - `{contrast}.top{N}_promoter_gc_test.tsv`
  - `{contrast}.top{N}_promoter_gc_boxplot.png/.pdf`
  - `{contrast}.top{N}_promoter_gc_violin.png/.pdf`
  - `{contrast}.top{N}_volcano_raw_pvalue.png/.pdf` (with top-5 gain/loss `GeneName` labels)
  - `{contrast}.promoter_gc_contrast_qc.tsv` (per-contrast universe QC: `n_input_peak_beds`, `n_merged_peaks`)

### Quick interpretation guide

Use this as a practical reading order for each contrast:

1. Start with `{contrast}.deseq2_results.tsv` and the standard volcano (`padj`) for conservative, publishable significance.
2. If few or no FDR-significant promoter peaks are present, inspect Top-N raw p-value outputs to prioritize candidates, not final claims.
3. Compare `top{N}_loss` versus `top{N}_gain` GC summaries to assess directional GC shifts.
4. Use the raw p-value volcano labels (top 5 gain/loss by rank) as gene-level hypothesis leads for validation.

Recommended interpretation boundaries:

- FDR-based calls (`promoter_loss`, `promoter_gain`, `promoter_not_affected`) should be treated as higher-confidence differential classes.
- Top-N raw p-value calls are ranking-based exploratory sets and are expected to be less stringent.
- With small replicate numbers, effect-size consistency across replicates and orthogonal validation (IGV tracks, qPCR, or follow-up assays) are strongly recommended before biological conclusions.

---

## Species Composition (per-species read counts)

`--run_species_composition` (default **true**, the one addition that is on by
default because it is nearly free and is a safety check). Aggregates
`samtools idxstats` across samples into per-species counts, a MultiQC bargraph
and a two-panel figure, published to
`results/04_reporting/species_composition/`.

**Why two panels.** A 100% stacked bar answers "host or virus", which is the
normalisation question. It cannot answer "is anything contaminating this
library", because 0.4% mycoplasma and 0.0% mycoplasma are the same bar at that
scale. The second panel plots non-host counts on a log axis, where a trace
shows. Colour follows the role, not identity: host is purple, viral contigs
green, decoys grey, so a visible grey bar reads as wrong at a glance.

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--run_species_composition` | `true` | Enables the module |
| `--species_composition_groups` | `human=^(chr\|GL\|KI);mycoplasma=^Myco_` | Semicolon-separated `label=regex` rules collapsing contigs into species |
| `--species_composition_host` | `human` | Which label is the host |
| `--species_composition_viral` | `Ad5,HSV17_NR` | Species drawn as viral |

Contigs matching no rule keep their own name, so a new viral contig appears
without any configuration.

### Output

```
results/04_reporting/species_composition/
  species_composition.tsv       # counts per sample per species, plus totals
  species_composition_mqc.tsv   # MultiQC custom content, rendered as a bargraph
  species_composition.png       # composition + non-host detail
```

### Which samples it reports on

Every sample, taken before de-duplication.

This needs saying because getting it wrong is silent. With
`--dedup_target_reads false` (the default) `MARK_DUPLICATES_PICARD` runs on the
control samples only, and its else-branch mixes the untouched target samples
back into the `bam` and `bai` channels but **not** into `stats`, `flagstat` or
`idxstats` (`subworkflows/local/mark_duplicates_picard.nf`, lines 79-83). From
`DEDUPLICATE_PICARD` onward, `ch_samtools_idxstats` therefore carries the
controls alone. A module that aggregates across that channel produces a figure
that looks complete and silently describes a subset - which is exactly what
happened: a six-sample bargraph for a run with far more than six samples.

`workflows/cutandrun.nf` snapshots `ch_samtools_idxstats_all` before the dedup
step and feeds the module from that, so every sample is present and all of them
are at the same processing stage. Comparing a post-dedup control against a
pre-dedup target would make the percentages incomparable, which is why the
snapshot is taken rather than the two channels mixed back together.

### What it is for

The combined reference carries hRSV and four mycoplasma contigs purely as
decoys, and `HSV17_NR` is a decoy for any run without HSV. All of them should
sit at zero. This module makes that a glance rather than an eight-command awk
session, and it also surfaces the target-genome abundance spread that
`--normalisation_mode_dual` exists to correct.

---

## PeakSignalProfiler

Runs PeakSignalProfiler's `02_run_multisample.R` inside a Singularity image.
Full usage, the preflight package list and the container requirements are in
**[`workflows/peak_signal_profiler/README.md`](workflows/peak_signal_profiler/README.md)**.

**It is already part of the main pipeline.** `workflows/cutandrun.nf:163`
includes `PEAK_SIGNAL_PROFILER` from `subworkflows/local/peak_signal_profiler`
and calls it under `if (params.run_peak_signal_profiler && params.run_peak_calling)`.
`main.nf` does not name it because `main.nf` only includes `CUTANDRUN`; that is
the normal nf-core layering, not a gap. `workflows/peak_signal_profiler/main.nf`
is a **second, standalone entry point** for running PSP on its own samplesheet
without the rest of the pipeline.

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--run_peak_signal_profiler` | `false` | Enables the branch inside a normal run |
| `--run_peak_signal_profile` | `false` | Deprecated alias, remapped in `main.nf` with a log line |
| `--psp_sif` | placeholder | Path to the PeakSignalProfiler Singularity image |

Two things to know before relying on it:

- **`--psp_sif` is not declared in `nextflow_schema.json`**, so schema
  validation does not know about it and will not catch a typo in the flag.
- **PSP's `versions.yml` is deliberately not mixed into the software-versions
  channel** (`cutandrun.nf`, just after the call), to avoid a compile-time
  channel evaluation problem. The file is still published, but PSP will not
  appear in the pipeline's versions report.

---

## Split Metagene (TSS / TES, grouped genes)

**Now a pipeline stage**, and still runnable by hand. Enable with
`--run_split_metagene true`; it draws one figure per target group from that
group's IgG-subtracted replicate bigWigs. Full detail of the standalone route,
the plotter options and the reasoning behind the design is in
**[`split_metagene/README.md`](split_metagene/README.md)** - this section covers
only the pipeline integration.

It needs the IgG-subtracted tracks, so it is skipped with a warning when
`--skip_bigwigcompare true` is set.


![Split metagene, synthetic example](split_metagene/synthetic_demo.png)

Mean profile on top, row-grouped heatmap below, one panel anchored at the TSS
(-1 kb .. +5 kb) and one at the TES (-5 kb .. +1 kb), with a single shared row
order so the two panels are comparable row-for-row.

### Files

| File | Role |
|---|---|
| `make_gene_groups.py` | Splits a GENCODE GTF into intron-containing and intronless BED6 |
| `run_split_metagene.sh` | computeMatrix for both anchors, then the plotter |
| `plot_split_metagene.py` | The figure; `--signal subtract\|log2ratio`, `--ci 95\|sem\|none`, `--sort-by`, `--vmax`, `--ymax` |
| `genes.intron_containing.bed`, `genes.intronless.bed` | Pre-built hg38 groups |

### Usage in the pipeline

```bash
nextflow run main.nf \
  --run_split_metagene true \
  --split_metagene_signal subtract \
  --split_metagene_ci 95 \
  ... other parameters ...
```

### Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--run_split_metagene` | `false` | Enables the branch |
| `--split_metagene_signal` | `subtract` | `subtract` (IgG-subtracted) or `log2ratio` |
| `--split_metagene_ci` | `95` | Band across replicates: `95`, `sem` or `none` |
| `--split_metagene_min_length` | `6000` | Minimum gene length so the TSS and TES windows cannot overlap |
| `--split_metagene_biotype` | `protein_coding` | Gene biotype kept; `all` for no filter |
| `--split_metagene_exclude_contigs` | `chrM,chrY` | Contigs dropped from the gene groups |
| `--split_metagene_neighbour_filter` | `none` | `none`, `tss` or `any` - drop genes sharing sequence with a neighbour |
| `--split_metagene_bin_size` | `50` | computeMatrix bin size (bp) |
| `--split_metagene_tss_up` / `_tss_down` | `1000` / `5000` | TSS window |
| `--split_metagene_tes_up` / `_tes_down` | `5000` / `1000` | TES window |
| `--split_metagene_bed_a` / `_bed_b` | `null` | Optional pre-built group BEDs; bypasses gene-group building |

### Output

```
results/05_split_metagene/
  gene_groups/genes.intron_containing.bed
  gene_groups/genes.intronless.bed
  gene_groups/gene_groups.counts.txt
  <group>.split_metagene.png / .pdf
  <group>.TSS.mat.gz , <group>.TES.mat.gz
```

The matrices are published, so a figure can be re-plotted at a different
`--vmax` or `--ymax` without re-running computeMatrix.

### Files

| File | Role |
|---|---|
| `modules/local/python/make_gene_groups.nf` | `MAKE_GENE_GROUPS` - GTF to the two BED6 files |
| `modules/local/python/split_metagene.nf` | `SPLIT_METAGENE` - computeMatrix x2 then the plotter |
| `subworkflows/local/split_metagene.nf` | `SPLIT_METAGENE_WF` - builds groups once, fans out per group |
| `split_metagene/make_gene_groups.py`, `plot_split_metagene.py` | The scripts both routes call |
| `split_metagene/run_split_metagene.sh` | The standalone runner |

The group split is not hard-wired to introns - hand it any two BEDs (DESeq2 up
vs unchanged promoters, say) and the labels come from the file names.

### Overlapping genes

The groups are one row per GENE, so overlapping transcripts WITHIN a gene are
collapsed to the gene span and no gene appears twice. Overlapping **genes** are
a different matter. Measured on the shipped hg38 groups:

| | count | share |
|---|---|---|
| gene bodies overlapping another gene | 2,991 | 18.0% |
| TSS windows overlapping another TSS window | 1,769 | 10.7% |
| overlapping pairs | 3,762 | 1,671 same strand, 2,091 opposite |

Reads in a shared interval are counted once per gene. `computeMatrix` is
strand-aware so each gene is anchored correctly, but a bidirectional promoter
puts the same reads into two rows facing opposite ways, and a divergent
neighbour's TSS peak lands inside the first gene's upstream window.
`--min-length` only guarantees a gene's own TSS and TES windows do not collide;
it says nothing about neighbours.

`--split_metagene_neighbour_filter` addresses it:

| value | effect | hg38 result |
|---|---|---|
| `none` (default) | every gene kept | 16,587 + 23 |
| `tss` | drop BOTH genes of any pair whose TSS windows overlap | 13,162 + 20 |
| `any` | drop BOTH genes of any pair whose spans overlap | 11,325 + 18 |

Both members of a pair are dropped on purpose: keeping one would be an
arbitrary choice between two equally contaminated genes, and the survivor would
still carry its neighbour's reads. Note the intronless group shrinks too
(23 -> 20 -> 18), so the caveat below gets worse, not better.

### Read this before interpreting the intronless curve

**The pre-built groups are 16,587 intron-containing genes against 23
intronless ones.** That is not a bug; it follows from two filters in
`make_gene_groups.py` that compound:

1. `--min-length 6000`, needed so the TSS and TES windows cannot overlap. Human
   single-exon genes are mostly shorter than that, so most of them are dropped.
2. `intronless` requires **every** transcript of the gene to be single-exon, so
   one multi-exon isoform disqualifies the gene.

The count is of **`exon` features, not CDS**, which is the right choice: a gene
whose coding region is contiguous but whose 5'UTR is spliced is still a spliced
gene, and counting CDS exons would wrongly call it intronless. `MAKE_GENE_GROUPS`
prints both group sizes and warns when fewer than 100 intronless genes survive.

With n = 23, the intronless profile is an average over 23 genes and is
dominated by which genes happen to be in the set. A visible difference between
the two curves is not yet evidence of a difference between the classes.

Note also that the band around each profile is a **replicate** interval (95% t
across replicate mean profiles, or `--ci sem`); it does not carry the
gene-sampling uncertainty, which is the larger term on the 23-gene side.

If the comparison matters, options are: relax `--min-length` and use a narrower
window; loosen the all-transcripts-single-exon rule to a dominant-isoform rule;
or compare against a length-matched random subset of intron-containing genes
rather than all 16,587, repeated to give a null band.

---

## Parameters not yet documented

Declared in `nextflow.config` and wired into the pipeline, but not described
anywhere above. Listed so the gap is visible; descriptions still to be written.

| Parameter | Default | Where it is used |
|---|---|---|
| `--min_frip_overlap` | see config | FRiP calculation |
| `--normalisation_binsize` | see config | bigWig generation |
| `--dt_calc_all_matrix` | see config | deepTools all-sample matrix (prints a warning on large cohorts) |
| `--skip_reporting` | see config | reporting branch |

`--run_deseq2_peak_analysis` and `--deseq2_contrasts` are described in
[docs/DESEQ2_PEAK_ANALYSIS.md](docs/DESEQ2_PEAK_ANALYSIS.md). The peak-density
analysis added later still has no section of its own.

`with_report` is declared twice in `nextflow.config` (both `true`); one of the
two lines can go.

`--run_peak_signal_profile` (no trailing `r`) is accepted as a deliberate
backwards-compatible alias and is remapped in `main.nf` with a log line; the
documented spelling `--run_peak_signal_profiler` is the one to use.

**Dead code:** `modules/local/python/merge_sample_metadata.nf` defines
`MERGE_SAMPLE_METADATA`, which is not included or referenced anywhere in the
repository. It is the only orphaned local process; every other one is wired in.

---

## Version Information

**Figures in this document** are synthetic examples, not results. Regenerate
them with `python3 docs/figures/make_readme_figures.py docs/figures`.


**Pipeline Base:** nf-core/cutandrun v3.2.2
**Nextflow Version:** >=23.04.0
**Custom Modifications Tested With:**
- Singularity containers
- SLURM executor
- HSV-1 viral genome (136 kb)
- E. coli K12-MG1655 spike-in

---

## Validation Status

All custom modifications have been tested with:
- Sample data: 11 target samples + 3 IgG controls
- Genome: HSV-1 strain 17 (136 kb)
- Peak caller: MACS2
- Spike-in: E. coli K12-MG1655
- Execution: Successfully completed end-to-end pipeline runs
- Homer: v4.11 (motif analysis)

---

## Contact

**Lab:** Weitzman Lab
**Modified By:** Katharina E. Hayer, co-created with GitHub Copilot (Claude Sonnet 4.5) and Claude
**User:** hayerk
**Institution:** CHOP

For questions or issues with these modifications, please refer to the commit history or contact the lab directly.

---

## Additional Custom Flags

These flags are custom to this fork and are not described in the base pipeline summary in README.md.

### bigwigCompare visualization

- `--bigwigcompare_binsize` (default: `50`)
  - Sets `--binSize` for `bigwigCompare` operations (`log2ratio` and `subtract`).
  - Example: `--bigwigcompare_binsize 5`

### FRiP publishing

- `--publish_frip` (default: `false`)
  - When enabled, writes per-sample FRiP TSVs to `results/03_peak_calling/07_peak_qc/frip/`.
  - Example: `--publish_frip true`

### Promoter GC differential binding

- `--run_promoter_gc_diffbind` (default: `false`)
  - Enables DESeq2-based promoter GC differential binding branch.
- `--promoter_gc_contrasts` (default: `null`)
  - Optional whitespace-delimited contrasts file with two columns per row: `groupA groupB`.
  - If set, each row is run as an independent contrast under `03_peak_calling/11_differential_binding/`.
  - Header row `groupA groupB` is allowed and ignored.
- `--promoter_gc_group_a` (default: `ADNP_B02_25`)
  - Numerator condition prefix.
- `--promoter_gc_group_b` (default: `ADNP_DMSO_25`)
  - Denominator condition prefix.
- `--promoter_gc_tss_dist` (default: `3000`)
  - Promoter window around TSS (bp).
- `--promoter_gc_fdr` (default: `0.05`)
  - FDR cutoff for standard significance calls.
- `--promoter_gc_log2fc_cutoff` (default: `1.0`)
  - Absolute log2 fold-change cutoff for FDR-based loss/gain status.
- `--promoter_gc_top_n` (default: `1000`)
  - Number of top raw p-value loss and gain promoter peaks retained per direction.

### bigwigCompare skip switch

- `--skip_bigwigcompare` (default: `false`)
  - Skips DEEPTOOLS_BIGWIGCOMPARE execution (useful with `-resume` when subtract bigwigs are not needed).

### Visualization-only downsampling

Downsampling is applied only to visualization bigWigs and does not affect peak calling.

- `--downsample_target_coverage` (default: `0`, disabled)
  - Target coverage depth (e.g., `10` means 10X). If `0`, no downsampling is performed.
- `--downsample_seed` (default: `42`)
  - Random seed for reproducible downsampling.
- `--downsample_apply` (default: `all`)
  - Which samples to downsample: `all`, `targets`, or `controls`.

**Outputs:**
- Downsampled visualization files are written to `_visual` folders:
  - `03_peak_calling/01_bam_to_bedgraph_visual/`
  - `03_peak_calling/02_clip_bed_visual/`
  - `03_peak_calling/03_bed_to_bigwig_visual/`
  - `03_peak_calling/07_bigwig_minus_igg_visual/`

## Comprehensive HTML Report Generation

Replaced on 2026-12-06 by two pages, a QC page and a results page. See
[QC page and results page](#qc-page-and-results-page-2026-12-06) above and
[docs/REPORTS.md](docs/REPORTS.md). The Jinja2 generator described here before
(`bin/report_generator/`, output `report/CUT_and_RUN_report.html`) no longer
exists.
