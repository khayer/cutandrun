#!/usr/bin/env python3
# =============================================================================
# plot_fragsize_by_genome.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-12-01
#
# Fragment-length distributions, host against virus, one panel per sample
# group with one line per replicate.
#
# Why: MNase cuts chromatin and less-chromatinised DNA differently. In an
# infected sample the viral genome and the host genome sit in the same tube
# and go through the same digestion, library prep and sequencing, so a
# difference in fragment length between them WITHIN one library is a property
# of the template, not of the prep. Comparing libraries with each other is a
# different matter: digestion, size selection and batch all move those.
#
# Two inputs are understood:
#   --lenhist  per-sample tables from the pipeline (FRAGSIZE_BY_GENOME_COUNT):
#              sample, group, role, genome, length, n_nondup, n_dup
#   --hist10   the 10 bp table from virus_fixed_lambda.sh:
#              sample, genome, bin_start, fragments, fraction
#              (medians then come from --summary fragsize_summary.tsv if given,
#              otherwise from the bins and are marked with "~")
#
# Lengths are bounded by the alignment (bowtie2 --minins 10 --maxins 700).
# Needs matplotlib only.
# =============================================================================

import argparse
import csv
import math
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

VERSION = "1.0.0"
MIN_FONT = 12                       # house rule: nothing under 12 pt
INK = "#1A1A1A"
MUTED = "#555555"
GRID = "#DDDDDD"
HOST_COLOUR = "#7A3E9D"             # validated pair (CVD dE 18.2 on white)
VIRAL_COLOURS = ["#2E8B57", "#C8641A"]
# a second viral contig is also drawn dashed: green and orange alone are too
# close for protanopia (dE 6.9), so colour is never the only cue
VIRAL_DASHES = ["-", (0, (5, 2))]
BIN = 10


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def group_of(sample):
    return re.sub(r"_R\d+$", "", sample)


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Arial", "Liberation Sans", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


class Curve(object):
    """One sample on one genome."""

    def __init__(self, sample, group, role, genome):
        self.sample, self.group, self.role, self.genome = sample, group, role, genome
        self.exact = {}             # length -> count  (pipeline input)
        self.bins = {}              # bin_start -> count
        self.n_dup = 0
        self.n_all = 0
        self.median = None
        self.median_exact = False
        self.dup_pct = None

    def add_exact(self, length, count):
        self.exact[length] = self.exact.get(length, 0) + count

    def finish(self):
        if self.exact:
            self.bins = {}
            for length, c in self.exact.items():
                b = (length // BIN) * BIN
                self.bins[b] = self.bins.get(b, 0) + c
        self.n = sum(self.bins.values())
        if self.exact and self.n > 0:
            half, cum = self.n / 2.0, 0
            for length in sorted(self.exact):
                cum += self.exact[length]
                if cum >= half:
                    self.median, self.median_exact = length, True
                    break
        elif self.n > 0 and self.median is None:
            half, cum = self.n / 2.0, 0
            for b in sorted(self.bins):
                cum += self.bins[b]
                if cum >= half:
                    self.median = b + BIN // 2
                    break
        if self.n_all > 0 and self.dup_pct is None:
            self.dup_pct = 100.0 * self.n_dup / self.n_all

    def share(self, lo, hi):
        """Percent of fragments with lo <= length <= hi (exact input only)."""
        if not self.exact or self.n == 0:
            return None
        return 100.0 * sum(c for l, c in self.exact.items() if lo <= l <= hi) / self.n

    def mean(self):
        if not self.exact or self.n == 0:
            return None
        return sum(l * c for l, c in self.exact.items()) / float(self.n)


def read_lenhist(paths, keep_dups):
    curves = {}
    for path in paths:
        with open(path) as fh:
            for rec in csv.DictReader(fh, delimiter="\t"):
                key = (rec["sample"], rec["genome"])
                cv = curves.get(key)
                if cv is None:
                    cv = curves[key] = Curve(rec["sample"], rec.get("group") or group_of(rec["sample"]),
                                             rec.get("role") or "target", rec["genome"])
                nd, dp = int(rec["n_nondup"]), int(rec["n_dup"])
                cv.add_exact(int(rec["length"]), nd + (dp if keep_dups else 0))
                cv.n_dup += dp
                cv.n_all += nd + dp
    return curves


def read_hist10(path, summary):
    curves = {}
    with open(path) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            key = (rec["sample"], rec["genome"])
            cv = curves.get(key)
            if cv is None:
                cv = curves[key] = Curve(rec["sample"], group_of(rec["sample"]), "target", rec["genome"])
            b = int(rec["bin_start"])
            cv.bins[b] = cv.bins.get(b, 0) + int(rec["fragments"])
    if summary:
        with open(summary) as fh:
            for rec in csv.DictReader(fh, delimiter="\t"):
                cv = curves.get((rec["sample"], rec["genome"]))
                if cv is None:
                    continue
                cv.role = rec.get("role", cv.role)
                if rec.get("median_bp") not in (None, "", "NA"):
                    cv.median, cv.median_exact = int(float(rec["median_bp"])), True
                if rec.get("duplicate_pct") not in (None, "", "NA"):
                    cv.dup_pct = float(rec["duplicate_pct"])
    return curves


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lenhist", nargs="+", default=None)
    ap.add_argument("--hist10", default=None)
    ap.add_argument("--summary", default=None, help="fragsize_summary.tsv, with --hist10")
    ap.add_argument("--dups", choices=["remove", "keep"], default="remove",
                    help="with --lenhist: count duplicate-flagged fragments or not")
    ap.add_argument("--host-label", default="host")
    ap.add_argument("--viral-label", default=None,
                    help="with --hist10: name to show for the genome that file calls 'viral', e.g. HSV17_NR")
    ap.add_argument("--min-fragments", type=int, default=1000,
                    help="do not draw a curve built from fewer fragments")
    ap.add_argument("--xmax", type=int, default=500)
    ap.add_argument("--out-prefix", default="fragsize_by_genome")
    ap.add_argument("--title", default="Fragment length on host and virus")
    ap.add_argument("--credit", default="")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    if bool(a.lenhist) == bool(a.hist10):
        die("give exactly one of --lenhist or --hist10")
    curves = read_lenhist(a.lenhist, a.dups == "keep") if a.lenhist else read_hist10(a.hist10, a.summary)
    if not curves:
        die("no data read")
    if a.viral_label:
        renamed = {}
        for (s, g), cv in curves.items():
            if g == "viral":
                cv.genome = a.viral_label
            renamed[(s, cv.genome)] = cv
        curves = renamed
    for cv in curves.values():
        cv.finish()

    # ---- tables (always, also for curves too small to draw) -----------------------
    with open(a.out_prefix + ".summary.tsv", "w") as out:
        out.write("sample\tgroup\trole\tgenome\tfragments\tmedian_bp\tmean_bp\tpct_le120\t"
                  "pct_121_270\tpct_gt270\tduplicate_pct\tdrawn\n")

        def f(x, fmt="%.1f"):
            return "NA" if x is None else fmt % x
        for key in sorted(curves):
            cv = curves[key]
            out.write("\t".join([
                cv.sample, cv.group, cv.role, cv.genome, str(cv.n),
                "NA" if cv.median is None else ("%d" % cv.median if cv.median_exact else "~%d" % cv.median),
                f(cv.mean()), f(cv.share(0, 120)), f(cv.share(121, 270)), f(cv.share(271, 10 ** 9)),
                f(cv.dup_pct, "%.2f"), "yes" if cv.n >= a.min_fragments else "no"]) + "\n")
    with open(a.out_prefix + ".hist_10bp.tsv", "w") as out:
        out.write("sample\tgenome\tbin_start\tfragments\tfraction\n")
        for key in sorted(curves):
            cv = curves[key]
            if cv.n == 0:
                continue
            for b in range(0, max(cv.bins) + BIN, BIN):
                c = cv.bins.get(b, 0)
                out.write("%s\t%s\t%d\t%d\t%.5f\n" % (cv.sample, cv.genome, b, c, c / float(cv.n)))

    # ---- what to draw ---------------------------------------------------------------
    drawn = [cv for cv in curves.values() if cv.n >= a.min_fragments]
    if not drawn:
        sys.stderr.write("NOTE: no sample has %d fragments on any genome; tables written, no figure.\n"
                         % a.min_fragments)
        return
    viral = sorted(set(cv.genome for cv in drawn if cv.genome != a.host_label),
                   key=lambda g: -sum(cv.n for cv in drawn if cv.genome == g))
    if len(viral) > len(VIRAL_COLOURS):
        sys.stderr.write("NOTE: %d non-host genomes; drawing the %d with most fragments (%s)\n"
                         % (len(viral), len(VIRAL_COLOURS), ", ".join(viral[:len(VIRAL_COLOURS)])))
        viral = viral[:len(VIRAL_COLOURS)]
    style = {a.host_label: (HOST_COLOUR, "-")}
    for i, g in enumerate(viral):
        style[g] = (VIRAL_COLOURS[i], VIRAL_DASHES[i])
    genomes = [a.host_label] + viral
    drawn = [cv for cv in drawn if cv.genome in style]

    role = {}
    for cv in drawn:
        role[cv.group] = cv.role
    groups = sorted(role, key=lambda g: (role[g] == "control", g))

    # ---- figure ---------------------------------------------------------------------
    plt.rcParams["font.family"] = pick_font()
    plt.rcParams["font.size"] = MIN_FONT
    plt.rcParams["pdf.fonttype"] = 42
    n = len(groups)
    ncol = 3 if n <= 6 else 4
    ncol = min(ncol, n)
    nrow = int(math.ceil(n / float(ncol)))
    pw, ph = 4.6, 3.5
    top, bottom, left, right = 1.25, 0.95, 0.85, 0.3
    fig_w = left + ncol * pw + right
    fig_h = top + nrow * ph + bottom
    fig = plt.figure(figsize=(fig_w, fig_h))

    ymax = 0.0
    for cv in drawn:
        ymax = max(ymax, max(c / float(cv.n) for b, c in cv.bins.items() if b <= a.xmax))
    ymax *= 1.08

    for k, g in enumerate(groups):
        r, c = divmod(k, ncol)
        ax = fig.add_axes([(left + c * pw + 0.55) / fig_w,
                           (bottom + (nrow - 1 - r) * ph + 0.55) / fig_h,
                           (pw - 0.75) / fig_w, (ph - 1.55) / fig_h])
        ax.axvline(147, color=GRID, linewidth=1.5, zorder=0)
        handles, labels = [], []
        for gen in genomes:
            col, dash = style[gen]
            mine = sorted((cv for cv in drawn if cv.group == g and cv.genome == gen), key=lambda x: x.sample)
            if not mine:
                continue
            for cv in mine:
                xs = list(range(0, a.xmax + BIN, BIN))
                ys = [cv.bins.get(b, 0) / float(cv.n) for b in xs]
                ax.plot([x + BIN / 2.0 for x in xs], ys, color=col, linestyle=dash, linewidth=2, alpha=0.9)
            meds = ", ".join(("%d" if cv.median_exact else "~%d") % cv.median for cv in mine if cv.median is not None)
            handles.append(Line2D([0], [0], color=col, linestyle=dash, linewidth=2))
            labels.append("%s: median %s bp" % (gen, meds))
        ax.set_xlim(0, a.xmax)
        ax.set_ylim(0, ymax)
        ax.set_title("%s%s" % (g, "  (control)" if role[g] == "control" else ""),
                     fontsize=MIN_FONT + 1, color=INK, loc="left", fontweight="bold", pad=44)
        # legend above the axes, so it can never sit on the curves; text in ink
        ax.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.0, 1.0), frameon=False,
                  fontsize=MIN_FONT, handlelength=1.6, borderaxespad=0.1, labelcolor=INK, labelspacing=0.2)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax.spines[sp].set_color(MUTED)
        ax.tick_params(colors=MUTED, labelsize=MIN_FONT)
        ax.set_xticks(list(range(0, a.xmax + 1, 100)))
        if r == nrow - 1 or k + ncol >= n:
            ax.set_xlabel("fragment length (bp)", fontsize=MIN_FONT, color=INK)
        if c == 0:
            ax.set_ylabel("share of fragments\nper %d bp" % BIN, fontsize=MIN_FONT, color=INK)
        else:
            ax.set_yticklabels([])

    fig.text(0.02, 1 - 0.28 / fig_h, a.title, ha="left", va="top",
             fontsize=MIN_FONT + 4, fontweight="bold", color=INK)
    fig.text(0.02, 1 - 0.66 / fig_h,
             "One line per replicate. Each curve is scaled to its own total, so host and virus "
             "compare by shape. Grey line: 147 bp.",
             ha="left", va="top", fontsize=MIN_FONT, color=MUTED)
    notes = ["Lengths are limited to 10-700 bp by the alignment."]
    if a.credit:
        notes.append(a.credit)
    fig.text(0.02, 0.2 / fig_h, "    ".join(notes), ha="left", va="bottom", fontsize=MIN_FONT, color=MUTED)

    fig.savefig(a.out_prefix + ".pdf")
    fig.savefig(a.out_prefix + ".png", dpi=170)
    sys.stderr.write("wrote %s.pdf, .png, .summary.tsv and .hist_10bp.tsv (%d groups, genomes: %s)\n"
                     % (a.out_prefix, n, ", ".join(genomes)))


if __name__ == "__main__":
    main()
