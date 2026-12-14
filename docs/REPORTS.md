# QC page and results page (REPORT)

Authors: Katharina E. Hayer, co-created with Claude. Version 2.0.0, 2026-12-06.

`with_report` (default `true`, needs `run_multiqc`) writes two self-contained
HTML files into `<outdir>/report/`. Figures are embedded, so each file can be
sent on its own.

| File | Question | For |
| --- | --- | --- |
| `cutandrun_qc_report.html` | Did the experiment work? | whoever ran the experiment and whoever analyses it |
| `cutandrun_results_report.html` | What can be taken to the bench, and how far can it be trusted? | the bench scientist |

Both open with **one verdict per antibody group**, from the replicate checks:

| Verdict | Rule of thumb |
| --- | --- |
| reproducible core | at least 50% of each replicate's 100 strongest peaks are also called in the other replicate |
| weak | 20% to 50% |
| no reproducible peaks | below 20% |

A histone mark is expected near 100%. The cut-offs are arguments of
`bin/cutandrun_reports.py` (`--good-top100`, `--weak-top100`).

## QC page

Included: verdict per group; one row per sample (reads, alignment, duplicates,
fragments on the target genome against the kit's 3 to 8 million, spike-in per
1,000 fragments, reads in peaks, peaks called); spike-in spread within groups
and warnings; top-peak recovery; signal at peaks only one replicate called;
sample correlation; fragment size by genome; read composition.

Left out, with the folder named on the page: FastQC and trimming detail,
library complexity curves, deepTools PCA and fingerprint, per-sample fragment
plots.

## Results page

Included: verdict per group and a fixed "how to read this page" box;
reproducible peaks per group (count, strongest 25, location); for every
comparison the number of changed peaks three ways (peak against peak, spike-in
scaled, over the control antibody) at adjusted p-values, the three MA plots,
the increased and decreased lists with the "holds over control" column, genome
tracks for the first six loci, nearest genes; whole-genome tracks for each viral
contig (docs/VIRAL_GENOME_TRACKS.md); signal across exon-intron junctions
(docs/SPLICE_SITE_PROFILE.md); known and de novo motifs with logos, the
de novo ones with a weak / ok mark (p above 1e-12 or in fewer than 5% of peaks
is weak; `--denovo-weak-p`, `--denovo-min-pct`); a file map.

Left out on purpose: lists and plots at raw p-values, all-called-peak counts
as headline numbers, the promoter GC and "top 1000" sections of the earlier
report, heatmaps over all genes (linked).

A comparison gets a warning box when one of its groups is not a reproducible
core, when changes appear only under spike-in scaling and point one way, when
the control-antibody test was skipped, or when the control is thin.

## How it works

`bin/cutandrun_reports.py` reads named files from the published results
folder. A file that is not there is listed at the end of the page under "Not
available in this run"; nothing is guessed. It uses the Python standard library
only. The process runs after all other steps and is never cached, because the
folder content is not an input Nextflow can track.

Run it by hand on any finished run:

```
python3 bin/cutandrun_reports.py --results <outdir> --outdir <outdir>/report
```

## Replaces

The Jinja2 report in `bin/report_generator/` (one page, packages installed at
run time, a raw p-value section) was removed on 2026-12-06.
