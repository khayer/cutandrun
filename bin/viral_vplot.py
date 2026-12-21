#!/usr/bin/env python3
# =============================================================================
# viral_vplot.py
# Authors: Katharina E. Hayer, co-created with Claude (Opus 5)
# Version: 1.4.0
# Date:    2026-12-21
#
# V-plots for a viral contig: fragment SIZE against fragment MIDPOINT, as a
# heatmap, one panel per sample.
#
# WHY. On a small contig at saturating coverage, a region with fewer reads is
# ambiguous in a way the marginal size distribution cannot resolve. It can mean
#   (a) compaction - the DNA is protected and nuclease cannot reach it, or
#   (b) the opposite - the DNA is so accessible that it is cut to pieces below
#       the library's size-selection floor, and the fragments are LOST.
# Baumgartl et al (EMBO Reports 2025, doi:10.1038/s44319-025-00598-z) hit
# exactly this on Ad5 and settled it with V-plots: their five low-signal
# regions were covered by short fragments, so it was over-fragmentation, not
# protection.
#
# plot_fragsize_by_genome.py gives the MARGINAL size distribution, summed over
# position. This is the JOINT distribution, and only the joint one answers the
# question.
#
# READING ONE. A protected particle of size S centred at position p draws a
# vertical stripe at size ~S over p, and partial digestion products draw the
# characteristic "V" opening upward from it. A region that is simply accessible
# shows a cloud pressed against the bottom of the panel, thinning as the
# size-selection floor cuts in. An empty vertical band with no cloud below it
# is loss, not protection.
#
# A DIAMOND LATTICE IS NOT A ROW OF PARTICLES (1.4.0, and the reason to read
# this before showing anyone a zoomed panel). Fix one fragment END at cut site
# x and vary the other: the midpoint moves half as fast as the size, so every
# fragment sharing that end falls on a line of slope +2 (left end fixed) or -2
# (right end fixed) in this plot. A DISCRETE set of preferred cut sites
# therefore draws a criss-cross of such lines, and their intersections form a
# regular diamond lattice of bright spots. Sites spaced p bp apart give a
# lattice with period p in size and p/2 in position.
#
# That lattice is a statement about where the NUCLEASE CUTS, not about what is
# bound. MNase has strong sequence preference, so the pattern can be entirely
# sequence-encoded: Baumgartl et al found exactly this on Ad5 with protein-free
# DNA. Positioned particles look different - a blob at ONE size, with V's, and
# no diagonal criss-cross.
#
# So a regular bright-spot pattern in a zoom is cut-site structure until a
# fragment-end control says otherwise. The control: take the 5' end positions
# of all fragments in the window, for the target AND for IgG or a protein-free
# sample, bin at 1 bp, and compare. If the same sites fire in both, the lattice
# is the enzyme and the sequence, and any periodicity derived from it is too.
#
# COMPARING PANELS (1.3.0, and the reason this version exists). Up to 1.2.0
# every panel carried its own colour scale and its own depth, so the rows of
# the figure could NOT be compared by eye - which is the first thing anyone
# does with a stack of rows. On the GFP-vs-33K run the target panels held about
# eight times the pairs of the control panels and topped out at log10 = 2.0
# against 1.4, so 33K looked denser than GFP partly because it simply had more
# data. Two flags fix it, and they are independent:
#   --shared-scale  one colour scale across every panel, so equal colour means
#                   equal count. Use it for any cross-sample claim.
#   --match-depth N randomly thin every panel to N pairs (or "auto" for the
#                   smallest panel). Use it when the depths differ severalfold.
# Within a single panel neither flag is needed: positional structure reads
# correctly either way.
#
# THE TRIANGLE AT EACH CONTIG END IS GEOMETRY, NOT BIOLOGY (1.3.0). A fragment
# of size S has its midpoint at least S/2 from either end, so a midpoint at
# position p admits nothing larger than 2 * min(p, L - p). Everything above
# that line is EMPTY BY CONSTRUCTION. On a 36 kb whole-genome panel the
# triangle is 300 bp wide and invisible; on a --region 0:3000 zoom it covers
# the first tenth of the panel and looks exactly like a real rise in signal off
# the genome end. The line is now drawn, dashed, wherever it enters the panel.
#
# DUPLICATES (1.2.0, and read this before trusting any panel). The default
# filter is -F 2304, which drops secondary and supplementary reads but NOT
# duplicates (flag 1024). On a saturated viral contig that matters more than
# anywhere else in this pipeline: on the GFP-vs-33K run the 33K arm is 81%
# duplicates on Ad5 while the GFP arm is 19%, so the duplicates are not a
# constant that cancels between target and control. A coordinate duplicate
# stack is many pairs at ONE (start, length), which draws a point mass on a
# V-plot - visually identical to a tightly positioned protected particle. So
# the plot could manufacture exactly the artifact it exists to detect.
#
# --drop-dups adds -F 1024 and should be run as a PAIR with the default. A
# stripe present in both is structure; one that vanishes when duplicates go is
# amplification. Neither panel alone answers it. Note also that on a 36 kb
# contig at high viral copy number a coordinate duplicate is NOT proof of PCR:
# two independent genome copies cut at the same preferred MNase site are
# indistinguishable from an amplified molecule without UMIs. The honest reading
# is that the kept panel is an upper bound and the dropped panel a lower one.
#
# READS BAMs VIA PYSAM WHERE THE samtools CLI IS ABSENT (1.1.0). The module runs
# in the pygenometracks image, which carries matplotlib, numpy and pysam but no
# samtools binary. Requiring the CLI meant inventing a multi-tool container, and
# a hand-built mulled digest that does not exist fails at pull time - after the
# run has started. pysam is the same htslib, so the fallback is not a downgrade.
#
# Usage:
#   viral_vplot.py --bam a.bam [b.bam ...] --contig Ad5 --contig-length 35938 \
#       --out vplot [--max-size 600] [--pos-bin 100] [--size-bin 5] \
#       [--min-mapq 20] [--region 0:3000] [--drop-dups] \
#       [--shared-scale] [--match-depth auto|N] [--seed 0]
# =============================================================================
import argparse
import os
import shutil
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, MUTED, GREY = "#1E1B2E", "#4F4866", "#8F88A3"


def die(msg):
    sys.exit("ERROR: " + msg)


def pairs_pysam(bam, contig, min_mapq, max_size, drop_dups=False):
    """(midpoint, size) via pysam, for images with no samtools binary."""
    import pysam
    mids, sizes = [], []
    with pysam.AlignmentFile(bam, "rb") as fh:
        if contig not in fh.references:
            return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
        try:
            it = fh.fetch(contig)
        except ValueError:
            pysam.index(bam)                    # no .bai beside the subset BAM
            with pysam.AlignmentFile(bam, "rb") as fh2:
                return _collect(fh2.fetch(contig), min_mapq, max_size, drop_dups)
        return _collect(it, min_mapq, max_size, drop_dups)


def _collect(it, min_mapq, max_size, drop_dups=False):
    mids, sizes = [], []
    for r in it:
        if not r.is_proper_pair or r.is_secondary or r.is_supplementary:
            continue
        if drop_dups and r.is_duplicate:
            continue
        if min_mapq and r.mapping_quality < min_mapq:
            continue
        tlen = r.template_length
        if tlen <= 0 or tlen > max_size:
            continue
        mids.append(r.reference_start + tlen // 2)
        sizes.append(tlen)
    return np.array(mids, dtype=np.int64), np.array(sizes, dtype=np.int64)


def pairs(bam, contig, min_mapq, max_size, samtools, drop_dups=False):
    """(midpoint, size) for every proper pair on the contig."""
    if shutil.which(samtools) is None:
        try:
            return pairs_pysam(bam, contig, min_mapq, max_size, drop_dups)
        except ImportError:
            die("neither the %s binary nor pysam is available" % samtools)
    cmd = [samtools, "view", "-f", "2", "-F", "3328" if drop_dups else "2304"]
    if min_mapq:
        cmd += ["-q", str(min_mapq)]
    cmd += [bam, contig]
    try:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True)
    except FileNotFoundError:
        die("samtools not on PATH")
    mids, sizes = [], []
    for line in proc.stdout:
        f = line.split("\t", 9)
        if len(f) < 9:
            continue
        try:
            pos, tlen = int(f[3]) - 1, int(f[8])
        except ValueError:
            continue
        if tlen <= 0 or tlen > max_size:
            continue
        mids.append(pos + tlen // 2)
        sizes.append(tlen)
    proc.stdout.close()
    err = proc.stderr.read()
    proc.wait()
    if proc.returncode not in (0, None):
        die("samtools exited %s on %s: %s" % (proc.returncode, bam, err[:200]))
    return np.array(mids, dtype=np.int64), np.array(sizes, dtype=np.int64)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", nargs="+", required=True)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--contig-length", type=int, required=True)
    ap.add_argument("--out", default="vplot")
    ap.add_argument("--max-size", type=int, default=600)
    ap.add_argument("--pos-bin", type=int, default=100)
    ap.add_argument("--size-bin", type=int, default=5)
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--region", default="",
                    help="start:end in bp, to zoom one region such as psi")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--drop-dups", action="store_true",
                    help="also drop flag 1024. Run this AS A PAIR with the "
                         "default: a stripe in both panels is structure, one "
                         "that vanishes is amplification. On a viral contig at "
                         "80 percent duplicates the default panel alone is not "
                         "interpretable.")
    ap.add_argument("--shared-scale", action="store_true",
                    help="one colour scale across every panel, so equal colour "
                         "means equal count. Required for any claim that "
                         "compares one panel with another.")
    ap.add_argument("--match-depth", default="",
                    help="randomly thin every panel to the same number of "
                         "pairs: an integer, or 'auto' for the smallest panel. "
                         "Use when depths differ severalfold.")
    ap.add_argument("--seed", type=int, default=0,
                    help="seed for --match-depth, so a figure is reproducible")
    ap.add_argument("--no-end-triangle", action="store_true",
                    help="do not draw the geometric limit at the contig ends")
    ap.add_argument("--version", action="version", version="1.4.0")
    ap.add_argument("--credit",
                    default="Katharina E. Hayer, co-created with Claude")
    a = ap.parse_args()

    if a.contig_length <= 0 or a.max_size <= 0 or a.pos_bin <= 0 or a.size_bin <= 0:
        ap.error("--contig-length, --max-size, --pos-bin, and --size-bin must be positive")

    target_n = None
    if a.match_depth:
        if a.match_depth.lower() == "auto":
            target_n = "auto"
        else:
            try:
                target_n = int(a.match_depth)
            except ValueError:
                die("--match-depth must be an integer or 'auto'")
            if target_n < 50:
                die("--match-depth below 50 pairs cannot carry a panel")

    lo, hi = 0, a.contig_length
    if a.region:
        try:
            lo, hi = (int(x) for x in a.region.split(":"))
        except ValueError:
            die("--region must be start:end")
        if not 0 <= lo < hi <= a.contig_length:
            die("--region outside the contig")

    pos_edges = np.arange(lo, hi + a.pos_bin, a.pos_bin)
    size_edges = np.arange(0, a.max_size + a.size_bin, a.size_bin)

    # ---- pass 1: read every BAM, so depth matching and a shared colour scale
    # can both be decided from the full set before anything is drawn
    labels, data = [], []
    for bam in a.bam:
        mids, sizes = pairs(bam, a.contig, a.min_mapq, a.max_size, a.samtools,
                            a.drop_dups)
        keep = (mids >= lo) & (mids < hi)
        labels.append(os.path.basename(bam).replace(".bam", ""))
        data.append((mids[keep].astype(np.int32), sizes[keep].astype(np.int32)))

    counts = [len(m) for m, _ in data]
    usable = [c for c in counts if c >= 50]
    if target_n is not None and not usable:
        die("--match-depth needs at least one panel with 50 pairs")
    if target_n == "auto":
        target_n = min(usable)
    elif target_n is not None and target_n > min(usable):
        die("--match-depth %d exceeds the smallest usable panel (%d pairs); "
            "use 'auto' or a smaller value" % (target_n, min(usable)))

    # ---- pass 2: thin, histogram, and find the common colour ceiling
    rng = np.random.default_rng(a.seed)
    thinned, mats = [], []
    for (mids, sizes), c in zip(data, counts):
        n_used = c
        if target_n is not None and c > target_n:
            idx = rng.choice(c, size=target_n, replace=False)
            mids, sizes = mids[idx], sizes[idx]
            n_used = target_n
        thinned.append(n_used)
        if n_used < 50:
            mats.append(None)
            continue
        H, _, _ = np.histogram2d(mids, sizes, bins=[pos_edges, size_edges])
        mats.append(np.log10(H.T + 1.0))

    vmax = None
    if a.shared_scale:
        tops = [M.max() for M in mats if M is not None]
        if tops:
            vmax = max(tops)

    # ---- pass 3: draw
    n = len(a.bam)
    fig, axes = plt.subplots(n, 1, figsize=(11.0, 2.6 * n + 1.4), squeeze=False)
    any_data = False

    xs = np.linspace(lo, hi, 2000)
    env = 2.0 * np.minimum(xs, a.contig_length - xs)
    show_env = (not a.no_end_triangle) and bool((env < a.max_size).any())

    for i, (label, M) in enumerate(zip(labels, mats)):
        ax = axes[i][0]
        if M is None:
            ax.text(0.5, 0.5, "%s: only %d pairs on %s"
                    % (label, thinned[i], a.contig),
                    ha="center", va="center", transform=ax.transAxes,
                    fontsize=9, color=MUTED)
            ax.set_xticks([]); ax.set_yticks([])
            continue
        any_data = True
        # per-column normalisation would hide exactly the depletion we are
        # looking for, so the colour is counts on a log scale instead
        im = ax.imshow(M, origin="lower", aspect="auto", cmap="magma",
                       vmin=0.0, vmax=vmax,
                       extent=[pos_edges[0], pos_edges[-1],
                               size_edges[0], size_edges[-1]])
        if show_env:
            # stop the line where it leaves the panel, rather than clamping it
            # to the top edge, which would draw a spurious horizontal rule
            ax.plot(xs, np.where(env < a.max_size, env, np.nan), ls="--",
                    lw=0.8, color="#7FD4FF", alpha=0.9)
        ax.set_xlim(pos_edges[0], pos_edges[-1])
        ax.set_ylim(size_edges[0], size_edges[-1])
        ax.set_ylabel("fragment size (bp)", fontsize=8, color=INK)
        extra = "" if thinned[i] == counts[i] else " of %d" % counts[i]
        ax.set_title("%s   (%d pairs%s)" % (label, thinned[i], extra),
                     fontsize=9, color=INK, loc="left")
        ax.tick_params(labelsize=7, colors=MUTED)
        cb = fig.colorbar(im, ax=ax, pad=0.01)
        cb.set_label("log10(pairs + 1)", fontsize=7, color=MUTED)
        cb.ax.tick_params(labelsize=6, colors=MUTED)

    axes[-1][0].set_xlabel("%s position (bp)" % a.contig, fontsize=8, color=INK)

    tags = ["duplicates removed" if a.drop_dups else "duplicates KEPT"]
    if a.shared_scale:
        tags.append("one colour scale")
    if target_n is not None:
        tags.append("thinned to %d pairs" % target_n)
    fig.suptitle("V-plots on %s: fragment size against midpoint  [%s]"
                 % (a.contig, "; ".join(tags)),
                 fontsize=11, color=INK, x=0.012, ha="left")

    foot = ("A vertical stripe at one size is a protected particle. A cloud "
            "pressed to the bottom is accessibility, not protection. An empty "
            "band with nothing below it is loss. Diagonals of slope +/-2 are "
            "fragments sharing one END, so a regular diamond lattice of bright "
            "spots means a discrete set of preferred cut sites - the enzyme and "
            "the sequence - not a row of positioned particles.")
    if show_env:
        foot += (" The dashed line is the geometric limit 2*min(p, L-p): above "
                 "it a midpoint cannot carry a fragment, so that triangle is "
                 "empty by construction, not by biology.")
    if not a.shared_scale:
        foot += (" Colour scales are PER PANEL: compare within a panel, never "
                 "between them. Re-run with --shared-scale to compare.")
    fig.text(0.012, 0.004, foot + "   " + a.credit, fontsize=6.5, color=GREY,
             wrap=True)
    fig.tight_layout(rect=[0, 0.03, 1, 0.97])
    for ext in ("png", "pdf"):
        fig.savefig("%s.%s" % (a.out, ext), dpi=160)

    print("Wrote %s.png and %s.pdf" % (a.out, a.out))
    print("contig %s  region %d:%d  %s%s%s"
          % (a.contig, lo, hi,
             "duplicates removed" if a.drop_dups else "duplicates kept",
             "  shared colour scale" if a.shared_scale else "",
             "  thinned to %d" % target_n if target_n is not None else ""))
    for label, c, t in zip(labels, counts, thinned):
        print("  %-40s %9d pairs%s"
              % (label, t, "" if t == c else "  (of %d)" % c))
    if not any_data:
        sys.stderr.write("NOTE: no sample had at least 50 proper pairs on %s; "
                         "the plots contain per-sample counts only\n" % a.contig)


if __name__ == "__main__":
    main()
