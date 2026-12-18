# Fragment size by class (fragsize_classes.py)

Authors: Katharina E. Hayer, co-created with Claude. Version 1.0.0, 2026-12-17.

Runs inside `PLOT_FRAGSIZE_BY_GENOME`, on the per-sample tables
`FRAGSIZE_BY_GENOME_COUNT` already writes, so it costs no second pass over the
BAMs. Output in `04_reporting/fragment_size_by_genome/`.

It answers two different questions, and keeping them apart is the point.

## Composition: what the template looks like

`fragsize_classes.composition.tsv` gives, for each sample and genome, the share
of that genome's fragments in each size class.

The comparison that holds is **host against virus inside one library**. Both
sat in the same tube and went through the same digestion, library prep and
sequencing, so a difference between them is a property of the template.
Comparing one library with another is a different matter: digestion, size
selection and batch all move these shares.

In one of this lab's runs that comparison was the result: the viral size profile
was nearly the same for every antibody including IgG, while the host profile
differed by antibody, and viral fragments were shifted short in every library.

## Index: how much of a class, against the paired control

`fragsize_classes.index.tsv` gives

    (viral fragments of the class / host fragments) in the target
    -----------------------------------------------------------
    (viral fragments of the class / host fragments) in its control

twice, under two denominators:

| column | host denominator | read it when |
|---|---|---|
| `idx_total` | ALL host fragments | first, always |
| `idx_sameclass` | host fragments of the SAME class | only beside `idx_total` |

Composition is reported per library. For the index, technical libraries with
the same group and biological replicate number are pooled before pairing with
the corresponding control replicate; control-against-control nulls are also
computed between biological replicates, not between technical libraries.

**When the two disagree it is the host denominator that moved, not the viral
numerator.** In one of this lab's runs `idx_sameclass` read 1.28-1.61 at 1-120 bp while
`idx_total` read 0.88-0.98 for the same libraries, because the control's host
fragments were short (36-40% under 120 bp) and the target's were not (24-27%).
That difference was not replicated in the other batch and was not treated as a
finding.

Two more limits that belong next to any number from this table:

* The index is relative to **host** fragments. An antibody with real host
  targets has more host fragments, which lowers the index without meaning less
  viral DNA in absolute terms.
* IgG measures background cutting, not genome copies, so this is "relative to
  the control per host fragment", not literally per genome.

## The null, and why a number without it says nothing

`class_of_row = null` rows are **control against control**: every pair of
replicates inside one control group, through the same formula. That is the
spread an antibody has to clear before it can be called high or low. The figure
draws it as a grey band behind each class, and the README says how many pairs
it rests on - with one or two pairs the spread is poorly estimated, and a
single pair is drawn as a line rather than a band so it cannot be mistaken for
a range.

A control group with no second replicate gives no null at all, and the README
says so. Read nothing as high or low in that case.

A target whose control is not treatment-matched (a drug arm compared with an
untreated control, say) cannot have its level read as binding at all: anything
that differs can come from the treatment's effect on the viral genome. The
pipeline pairs on the samplesheet's `control` column and cannot know this, so
it is the reader's to check.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `fragsize_classes` | `1-120,121-270,271-700` | Size classes in bp, low-high, comma separated. |
| `fragsize_index_key` | `idx_total` | Which index the figure plots. |
| `fragsize_min_fragments` | `1000` | A library with fewer fragments on a genome is omitted from composition; index calculations require at least this many fragments per pooled biological replicate. |
| `species_composition_host` | `human` | Which genome is the host denominator. |

Fragment lengths are bounded by the alignment (`bowtie2 --minins 10
--maxins 700`), so a class above 700 bp will be empty.

## Output

| File | What it holds |
|---|---|
| `fragsize_classes.composition.tsv` | sample, group, role, genome, class, fragments, share of that genome. |
| `fragsize_classes.index.tsv` | Biological-replicate target rows and control-against-control null rows, both indexes; library membership is listed. |
| `fragsize_classes.png` / `.pdf` | Composition per genome, and the index with the null band. |
| `fragsize_classes_README.txt` | Classes, host and viral genomes, and every note about what is missing. |

Shown on the QC page under "Fragment size and read composition", with each
target's index printed beside the control-against-control range for the same
genome and class.

## Running it by hand

```bash
python3 bin/fragsize_classes.py \
    --lenhist <run>/04_reporting/fragment_size_by_genome/*.fragsize_lenhist.tsv \
    --samplesheet <samplesheet.csv> \
    --outdir <outdir>
```
