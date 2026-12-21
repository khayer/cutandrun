#!/usr/bin/env python3
# =============================================================================
# viral_vplot.py
# Authors: Katharina E. Hayer, co-created with Claude (Opus 5)
# Version: 1.2.0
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
# question. For the FLAG 33K run the open case is the psi end of Ad5, which is
# the least enriched window of those measured (5.5x against 6.4 to 8.2x) and
# currently un-adjudicated between (a) and (b).
#
# READING ONE. A protected particle of size S centred at position p draws a
# vertical stripe at size ~S over p, and partial digestion products draw the
# characteristic "V" opening upward from it. A region that is simply accessible
# shows a cloud pressed against the bottom of the panel, thinning as the
# size-selection floor cuts in. An empty vertical band with no cloud below it
# is loss, not protection.
#
# DUPLICATES (1.2.0, and read this before trusting any panel). The filter is
# -F 2304, which drops secondary and supplementary reads but NOT duplicates
# (flag 1024). On a saturated viral contig that matters more than anywhere else
# in this pipeline: the Ad5 arm of the C14 run is 53% duplicates and the
# GFP-vs-33K run is 81% on the viral contig at about 18,000x. A coordinate
# duplicate stack is many pairs at ONE (start, length), which draws a point mass
# on a V-plot - visually identical to a tightly positioned protected particle.
# So the plot could manufacture exactly the artifact it exists to detect.
#
# --drop-dups adds -F 1024 and should be run as a PAIR with the default. A
# stripe present in both is structure; one that vanishes when duplicates go is
# amplification. Neither panel alone answers it.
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
#       [--min-mapq 20] [--region 0:3000]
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
    ap.add_argument("--version", action="version", version="1.2.0")
    ap.add_argument("--credit",
                    default="Katharina E. Hayer, co-created with Claude")
    a = ap.parse_args()

    if a.contig_length <= 0 or a.max_size <= 0 or a.pos_bin <= 0 or a.size_bin <= 0:
        ap.error("--contig-length, --max-size, --pos-bin, and --size-bin must be positive")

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

    n = len(a.bam)
    fig, axes = plt.subplots(n, 1, figsize=(11.0, 2.6 * n + 1.2), squeeze=False)
    any_data = False

    for i, bam in enumerate(a.bam):
        ax = axes[i][0]
        mids, sizes = pairs(bam, a.contig, a.min_mapq, a.max_size, a.samtools,
                            a.drop_dups)
        keep = (mids >= lo) & (mids < hi)
        mids, sizes = mids[keep], sizes[keep]
        label = os.path.basename(bam).replace(".bam", "")
        if len(mids) < 50:
            ax.text(0.5, 0.5, "%s: only %d pairs on %s" % (label, len(mids), a.contig),
                    ha="center", va="center", transform=ax.transAxes,
                    fontsize=9, color=MUTED)
            ax.set_xticks([]); ax.set_yticks([])
            continue
        any_data = True
        H, _, _ = np.histogram2d(mids, sizes, bins=[pos_edges, size_edges])
        # per-column normalisation would hide exactly the depletion we are
        # looking for, so the colour is counts on a log scale instead
        im = ax.imshow(np.log10(H.T + 1.0), origin="lower", aspect="auto",
                       cmap="magma",
                       extent=[pos_edges[0], pos_edges[-1],
                               size_edges[0], size_edges[-1]])
        ax.set_ylabel("fragment size (bp)", fontsize=8, color=INK)
        ax.set_title("%s   (%d pairs)" % (label, len(mids)),
                     fontsize=9, color=INK, loc="left")
        ax.tick_params(labelsize=7, colors=MUTED)
        cb = fig.colorbar(im, ax=ax, pad=0.01)
        cb.set_label("log10(pairs + 1)", fontsize=7, color=MUTED)
        cb.ax.tick_params(labelsize=6, colors=MUTED)

    axes[-1][0].set_xlabel("%s position (bp)" % a.contig, fontsize=8, color=INK)
    fig.suptitle("V-plots on %s: fragment size against midpoint%s"
                 % (a.contig, "  [duplicates removed]" if a.drop_dups
                    else "  [duplicates KEPT]"),
                 fontsize=11, color=INK, x=0.012, ha="left")
    fig.text(0.012, 0.004,
             "A vertical stripe at one size is a protected particle. A cloud "
             "pressed to the bottom is accessibility, not protection. An empty "
             "band with nothing below it is loss.   " + a.credit,
             fontsize=6.5, color=GREY)
    fig.tight_layout(rect=[0, 0.02, 1, 0.97])
    for ext in ("png", "pdf"):
        fig.savefig("%s.%s" % (a.out, ext), dpi=160)
    print("Wrote %s.png and %s.pdf" % (a.out, a.out))
    if not any_data:
        sys.stderr.write("NOTE: no sample had at least 50 proper pairs on %s; "
                         "the plots contain per-sample counts only\n" % a.contig)


if __name__ == "__main__":
    main()
