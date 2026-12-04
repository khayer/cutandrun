#!/usr/bin/env python3
# =============================================================================
# peak_signal_replicate_qc.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.1.2
# Date:    2026-12-04
#
# 1.1.2 (2026-12-04): two notes in cross_replicate_signal.tsv, so that the table
#   can be read without working through the signal and control columns:
#   "not above its control" when the other replicate shows no enrichment at the
#   one-replicate-only peaks (recovered_fraction can still be positive there,
#   because background peaks sit below the control), and "shared peaks have a
#   high control" when the peaks both replicates call are places where the
#   control is high as well.
#
# 1.1.1 (2026-12-04): two faults found on the first real data.
#   (a) cross-replicate signal used medians of per-peak values. With a handful
#       of reads per peak most peaks have zero reads in the control and many in
#       the sample, so the medians were exactly zero and recovered_fraction was
#       0.00 for every group, including the histone control. The sets are now
#       POOLED: reads summed over all peaks of a set, then compared.
#   (b) the reference line in the top-peak figure was labelled "chance". It is
#       the share of all merged peaks called in the other replicate. The merged
#       set is the union of all calls, so that share overstates chance; real
#       data fall below it in the tail. Column and legend renamed.
#
# 1.1.0 (2026-12-04): two analyses that overlap of whole peak lists cannot give.
#   (a) top-peak recovery: the peaks of one replicate ranked by signal over its
#       control (difference over its Poisson error); share of the strongest N
#       also called in another replicate.
#   (b) cross-replicate signal: at peaks called in one replicate only, the
#       signal over control in the OTHER replicate, next to peaks called in
#       both and peaks called in neither.
#   Two columns added to replicate_summary.tsv, because the existing two are
#   biased in opposite directions (see "Biases" below):
#       within_group_spearman_all_peaks, enrichment_spearman_split_control
#
# 1.0.1 (2026-12-02): heatmap colouring. (a) A diagonal cell whose correlation came
#   out a rounding error above 1 was clamped to the INTEGER 1, which matplotlib
#   reads as colour index 1 of 256, so it was drawn in the lightest colour. The
#   clamp is now a float. (b) The scale ran up to 1.0 only because of the diagonal,
#   which squeezed every real comparison into the pale end. It now spans the
#   off-diagonal values; the diagonal is drawn neutral grey without a number.
#
# Replicate quality measured on SIGNAL AT PEAKS, not on genome-wide bins and
# not on overlap of peak lists.
#
# Why a third measure. Genome-wide bin correlation (deepTools plotCorrelation
# on 500 bp bins) is almost all background when FRiP is a few percent, so
# replicates agree there whether or not their peaks do. Overlap of thresholded
# peak lists errs the other way: a peak just above the cutoff in one replicate
# and just below in the other counts as a miss. Signal at the peaks sits
# between the two.
#
# What it reports
#   1. correlation heatmap, all samples, ordered by average-linkage clustering
#      with the tree drawn (Spearman on counts in the merged peaks)
#   2. PCA of log2(CPM + 1) at the merged peaks, replicates of a group joined
#   3. replicate_summary.tsv, one row per target group, on that group's OWN
#      peaks (called in at least one of its replicates):
#        within_group_spearman        replicate vs replicate, raw signal
#        vs_control_spearman          the group's replicates vs its IgG, same peaks
#        enrichment_spearman          replicate vs replicate, on log2(target/IgG)
#
# How to read 3. Raw signal at peaks correlates between ANY two libraries,
# IgG included, because open chromatin and mappability are shared. So
# within_group_spearman means little on its own: compare it with
# vs_control_spearman. enrichment_spearman removes what the IgG also shows and
# is the number that can come back near zero. Near zero: the peaks of that
# group do not carry reproducible signal over background.
#
# Biases in the summary columns (measured on real data, 2026-12-04):
#   - Selection. The group's own peaks are the UNION of its replicates' calls.
#     A peak called in one replicate only has, by selection, more signal there
#     and less in the other, which pushes within_group_spearman and
#     enrichment_spearman DOWN, below zero when replicates share few peaks.
#     within_group_spearman_all_peaks is computed on all merged peaks and does
#     not have this bias (it equals the heatmap value).
#   - Shared control. enrichment_spearman divides every replicate by the SAME
#     mean control, which pushes it UP. enrichment_spearman_split_control gives
#     each replicate a different control replicate (needs two or more).
#   Neither column is a verdict on its own. The top-peak recovery and the
#   cross-replicate signal tables are the cleaner tests.
#
# Controls in (a) and (b): each replicate is measured against the control
# replicate it was called against (same replicate number), never the control
# mean. With a shared control, loci where the control happens to be low get
# called in both replicates and look enriched in both, without any real signal.
#
# Reading the cross-replicate table. enrichment_* is log2 of reads over control
# reads, both summed over the peaks of a set (CPM at the merged peaks).
# recovered_fraction is how much of the enrichment seen at shared peaks is also
# seen, in the other replicate, at peaks that replicate did NOT call. Near 1:
# real peaks, under-called. Near 0: not reproduced. signal_* and control_* are
# mean CPM per peak; if the control is lower at the one-replicate-only peaks
# than at background peaks, part of the enrichment there is a low control.
# pct_*_above_control: share of peaks where the replicate has more signal than
# its control; compare the one-only value with the neither value.
#
# Reading the top-peak table. merged_set_pct is the share of all merged peaks
# called in the other replicate. It is NOT a chance level: the merged set is
# the union of every sample's calls, so it overstates chance. Judge the curve
# by its shape (high at the top, falling) and against a group known to work.
#
# Needs numpy and matplotlib.
# =============================================================================

import argparse
import csv
import math
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

VERSION = "1.1.2"
MIN_FONT = 12
INK = "#1A1A1A"
MUTED = "#555555"
GRID = "#DDDDDD"
DIAG = "#E6E6E6"                    # heatmap diagonal (a sample against itself)
TARGET_COLOUR = "#7A3E9D"       # validated pair on white (CVD dE 18.2)
CONTROL_COLOUR = "#2E8B57"
SEQ_LIGHT, SEQ_DARK = "#F3EEF7", "#5B2A7A"     # one hue, light to dark


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Arial", "Liberation Sans", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


# -----------------------------------------------------------------------------
# input
# -----------------------------------------------------------------------------

def read_counts(path, exclude_rx):
    """deepTools multiBamSummary --outRawCounts table."""
    keys, rows = [], []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        header = [h.strip().lstrip("#").strip("'\"") for h in header]
        if len(header) < 5:
            die("%s: expected chr, start, end and at least two sample columns" % path)
        samples = header[3:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            if exclude_rx is not None and exclude_rx.search(f[0]):
                continue
            keys.append((f[0], int(float(f[1])), int(float(f[2]))))
            rows.append([float(x) if x not in ("nan", "NA", "") else 0.0 for x in f[3:]])
    if not rows:
        die("%s: no peak rows left (check --exclude-contigs)" % path)
    return samples, keys, np.asarray(rows, dtype=float)


def read_presence(path, samples):
    """merged_peaks_table.txt -> {(chr,start,end): set(sample)} with the
    peak-file column names mapped onto count-table sample names."""
    out = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        cols = {}
        for i, h in enumerate(header):
            if h in ("PeakID", "Chr", "Start", "End", "Length", "Total"):
                continue
            match = [s for s in samples if h == s or h.startswith(s + ".")]
            if len(match) == 1:
                cols[i] = match[0]
            elif len(match) > 1:
                cols[i] = max(match, key=len)
        if not cols:
            die("%s: none of its sample columns match the count table (%s ...)" % (path, ", ".join(samples[:3])))
        ic, i_s, ie = header.index("Chr"), header.index("Start"), header.index("End")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[(f[ic], int(f[i_s]), int(f[ie]))] = set(cols[i] for i in cols if f[i] == "1")
    return out, sorted(set(cols.values()))


def read_design(path, samples):
    """samplesheet -> group, role and control group per sample."""
    group, ctrl_of_group, is_ctrl_group, replicates = {}, {}, set(), []
    with open(path, newline="") as fh:
        text = fh.read().replace("\r", "")
    rd = csv.DictReader(text.splitlines())
    names = {k.strip().lower(): k for k in (rd.fieldnames or [])}
    for need in ("group", "replicate"):
        if need not in names:
            die("%s has no %s column" % (path, need))
    for rec in rd:
        g = (rec[names["group"]] or "").strip()
        r = (rec[names["replicate"]] or "").strip()
        if not g:
            continue
        replicates.append((g, r))
        c = (rec.get(names.get("control", ""), "") or "").strip()
        if c:
            ctrl_of_group[g] = c
    sample_groups = set(g for g, _ in replicates)
    is_ctrl_group = set(ctrl_of_group.values()) | set(g for g in sample_groups if g not in ctrl_of_group)
    for s in samples:
        for g, r in replicates:
            if re.fullmatch(re.escape(g) + r"_R" + re.escape(r) + r"(?:_T\d+)?", s):
                group[s] = g
                break
        if s not in group:
            group[s] = re.sub(r"_R\d+(?:_T\d+)?$", "", s)
    return group, ctrl_of_group, is_ctrl_group


# -----------------------------------------------------------------------------
# statistics
# -----------------------------------------------------------------------------

def rank_avg(x):
    """Average ranks, ties shared (counts have many ties at zero)."""
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    ranks = np.empty(len(x), dtype=float)
    boundaries = np.flatnonzero(np.r_[True, xs[1:] != xs[:-1], True])
    for a, b in zip(boundaries[:-1], boundaries[1:]):
        ranks[order[a:b]] = 0.5 * (a + b - 1) + 1.0
    return ranks


def spearman_matrix(m):
    """Columns are samples."""
    r = np.column_stack([rank_avg(m[:, j]) for j in range(m.shape[1])])
    r = r - r.mean(axis=0)
    sd = np.sqrt((r * r).sum(axis=0))
    sd[sd == 0] = np.nan
    return (r.T @ r) / np.outer(sd, sd)


def spearman(a, b):
    ra, rb = rank_avg(a), rank_avg(b)
    ra, rb = ra - ra.mean(), rb - rb.mean()
    den = math.sqrt(float((ra * ra).sum()) * float((rb * rb).sum()))
    return float("nan") if den == 0 else float((ra * rb).sum()) / den


def average_linkage(dist):
    """Returns (leaf order, merges) with merges = [(left, right, height, [leaves])]."""
    n = dist.shape[0]
    clusters = {i: [i] for i in range(n)}
    node = {i: ("leaf", i) for i in range(n)}
    nxt = n
    d = dist.astype(float).copy()
    while len(clusters) > 1:
        ids = sorted(clusters)
        best = None
        for ai in range(len(ids)):
            for bi in range(ai + 1, len(ids)):
                a, b = ids[ai], ids[bi]
                v = np.nanmean(d[np.ix_(clusters[a], clusters[b])])
                if v != v:
                    v = 2.0
                if best is None or v < best[0]:
                    best = (v, a, b)
        v, a, b = best
        node[nxt] = ("node", node[a], node[b], v)
        clusters[nxt] = clusters[a] + clusters[b]
        del clusters[a], clusters[b]
        nxt += 1
    root = node[nxt - 1] if n > 1 else node[0]

    def leaves(t):
        return [t[1]] if t[0] == "leaf" else leaves(t[1]) + leaves(t[2])
    return leaves(root), root


def draw_tree(ax, root, n):
    """Dendrogram above the heatmap; leaf k sits at x = k + 0.5 in leaf order."""
    pos = {}
    order = []

    def walk(t):
        if t[0] == "leaf":
            order.append(t[1])
            x = len(order) - 0.5
            return x, 0.0
        xl, hl = walk(t[1])
        xr, hr = walk(t[2])
        h = max(t[3], hl, hr)
        ax.plot([xl, xl, xr, xr], [hl, h, h, hr], color=MUTED, linewidth=1.5, solid_capstyle="butt")
        return 0.5 * (xl + xr), h
    _, top = walk(root)
    ax.set_xlim(0, n)
    ax.set_ylim(0, max(top, 1e-9) * 1.05)
    ax.axis("off")


# -----------------------------------------------------------------------------
# main
# -----------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# top-peak recovery and cross-replicate signal (1.1.0)
# -----------------------------------------------------------------------------

TOP_NS = [100, 250, 500, 1000, 2500, 5000, 10000, 25000]


def paired_control(sample, controls):
    """The pipeline calls each target replicate against ONE control replicate,
    matched by replicate number. Use the same pairing here, so that the control
    used to measure a replicate is not the one used to call peaks in another."""
    if not controls:
        return None
    m = re.search(r"_R(\d+)(?:_T\d+)?$", sample)
    r = int(m.group(1)) if m else 1
    for c in controls:
        mc = re.search(r"_R(\d+)(?:_T\d+)?$", c)
        if mc and int(mc.group(1)) == r:
            return c
    return controls[(r - 1) % len(controls)]


def top_and_cross(a, keys, cpm, idx, members, ctrl_of_group, ctrl_groups, presence, called, scale):
    """Two questions that overlap of whole peak lists cannot answer.
    1. Do the STRONGEST peaks of one replicate get called in the other?
    2. At peaks called in one replicate only, does the other replicate still
       carry signal over the control?
    Returns (recovery rows, cross rows) for the figures."""
    nk = len(keys)
    cv = {s: np.array([s in presence.get(k, ()) for k in keys], dtype=bool) for s in called}
    rec_rows, cross_rows = [], []
    fmt = lambda v, f="%.3f": "NA" if v != v else f % v
    with open(a.out_prefix + ".top_peak_recovery.tsv", "w") as out_r, \
         open(a.out_prefix + ".cross_replicate_signal.tsv", "w") as out_c:
        out_r.write("group\tranked_in\tchecked_in\tpeaks_called_in_ranked\ttop_n\tpct_also_called\tmerged_set_pct\n")
        out_c.write("group\tcalled_in\tmeasured_in\tn_shared\tn_one_replicate_only\tn_neither\t"
                    "enrichment_shared\tenrichment_one_only\tenrichment_neither\trecovered_fraction\t"
                    "pct_one_only_above_control\tpct_neither_above_control\t"
                    "signal_shared\tsignal_one_only\tsignal_neither\t"
                    "control_shared\tcontrol_one_only\tcontrol_neither\tnote\n")
        for g in sorted(members):
            if g in ctrl_groups:
                continue
            ms = [s for s in sorted(members[g]) if s in cv]
            if len(ms) < 2:
                continue
            cs = sorted(members.get(ctrl_of_group.get(g, ""), []))
            ctl = {s: paired_control(s, cs) for s in ms}
            lcs = {s: (np.log2(cpm[:, idx[ctl[s]]] + 1.0) if ctl[s] else np.zeros(nk)) for s in ms}
            sig = {s: np.log2(cpm[:, idx[s]] + 1.0) for s in ms}
            enr = {s: sig[s] - lcs[s] for s in ms}
            # rank score: difference to the paired control over its Poisson error, in count
            # equivalents. A plain ratio would put low-count loci with an empty control on top.
            zsc = {}
            for s in ms:
                t = cpm[:, idx[s]] * scale
                c = cpm[:, idx[ctl[s]]] * scale if ctl[s] else np.zeros(nk)
                zsc[s] = (t - c) / np.sqrt(t + c + 1.0)
            one_control = len(set(c for c in ctl.values() if c)) == 1
            any_g = np.zeros(nk, dtype=bool)
            for s in ms:
                any_g |= cv[s]
            neither = ~any_g
            for A in ms:
                for B in ms:
                    if A == B:
                        continue
                    cA, cB = cv[A], cv[B]
                    lc = lcs[B]
                    nA = int(cA.sum())
                    if nA == 0:
                        continue
                    # ---- 1. top-N recovery: rank A's own peaks by A's signal over its control, look them up in B
                    ia = np.where(cA)[0]
                    ia = ia[np.argsort(-zsc[A][ia], kind="stable")]
                    chance = 100.0 * cB.sum() / nk
                    ns = [x for x in TOP_NS if x < nA] + [nA]
                    for x in ns:
                        pct = 100.0 * cB[ia[:x]].mean()
                        out_r.write("%s\t%s\t%s\t%d\t%d\t%.1f\t%.1f\n" % (g, A, B, nA, x, pct, chance))
                        rec_rows.append((g, A, B, x, pct, chance, x == nA))
                    # ---- 2. cross-replicate signal: measured in B, sets defined without B's signal.
                    # Pooled over each set: per-peak values are too sparse for medians.
                    shared, only = cA & cB, cA & ~cB
                    tB = cpm[:, idx[B]]
                    cBc = cpm[:, idx[ctl[B]]] if ctl[B] else np.zeros(nk)
                    def pooled(m):
                        k = int(m.sum())
                        if k == 0:
                            return float("nan"), float("nan"), float("nan")
                        st, sc = float(tB[m].sum()), float(cBc[m].sum())
                        # half a count-equivalent per set keeps the ratio finite when a sum is zero
                        e = math.log((st + 0.5 / scale) / (sc + 0.5 / scale), 2) if ctl[B] else math.log(st / k + 1.0, 2)
                        return e, st / k, sc / k
                    (e_sh, m_sh, c_sh), (e_on, m_on, c_on), (e_ne, m_ne, c_ne) = pooled(shared), pooled(only), pooled(neither)
                    note = []
                    rf = float("nan")
                    if e_sh == e_sh and e_on == e_on and e_ne == e_ne:
                        if e_sh - e_ne >= 0.1:
                            rf = (e_on - e_ne) / (e_sh - e_ne)
                        else:
                            note.append("shared peaks are not above background in %s" % B)
                    ab = lambda m: 100.0 * float((tB[m] > cBc[m]).mean()) if m.any() else float("nan")
                    if not cs:
                        note.append("no control: enrichment is log2 mean CPM")
                    elif one_control:
                        note.append("one control replicate served for calling and for measuring: values are inflated")
                    elif c_on == c_on and c_ne == c_ne and c_ne > 0 and c_on < 0.67 * c_ne:
                        note.append("control is lower at one-replicate-only peaks than at background peaks; enrichment there is partly a low control")
                    if e_on == e_on and e_on <= 0.2 and ctl[B]:
                        note.append("%s is not above its control at the one-replicate-only peaks" % B)
                    if c_sh == c_sh and c_ne == c_ne and c_ne > 0 and c_sh > 3.0 * c_ne:
                        note.append("shared peaks have a high control (%.0f against %.0f CPM at background peaks): high-background regions" % (c_sh, c_ne))
                    if int(shared.sum()) < 50:
                        note.append("fewer than 50 shared peaks")
                    out_c.write("%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                        g, A, B, int(shared.sum()), int(only.sum()), int(neither.sum()),
                        fmt(e_sh), fmt(e_on), fmt(e_ne), fmt(rf, "%.2f"), fmt(ab(only), "%.1f"), fmt(ab(neither), "%.1f"),
                        fmt(m_sh, "%.2f"), fmt(m_on, "%.2f"), fmt(m_ne, "%.2f"),
                        fmt(c_sh, "%.2f"), fmt(c_on, "%.2f"), fmt(c_ne, "%.2f"), "; ".join(note) or "."))
                    cross_rows.append((g, A, B, e_sh if int(shared.sum()) >= 50 else float("nan"),
                                       e_on if int(only.sum()) >= 50 else float("nan"), e_ne, rf))
    return rec_rows, cross_rows


def plot_top_recovery(a, rec_rows):
    groups = sorted(set(r[0] for r in rec_rows))
    if not groups:
        return
    ncol = min(3, len(groups))
    nrow = int(math.ceil(len(groups) / float(ncol)))
    fig_w, fig_h = 1.0 + 4.4 * ncol, 1.9 + 3.3 * nrow + 1.5
    fig, axes = plt.subplots(nrow, ncol, figsize=(fig_w, fig_h), squeeze=False)
    for k, g in enumerate(groups):
        ax = axes[k // ncol][k % ncol]
        rows = [r for r in rec_rows if r[0] == g]
        pairs = sorted(set((r[1], r[2]) for r in rows))
        for A, B in pairs:
            pr = sorted([r for r in rows if r[1] == A and r[2] == B], key=lambda r: r[3])
            ax.plot([r[3] for r in pr], [r[4] for r in pr], color=TARGET_COLOUR, linewidth=2,
                    marker="o", markersize=5, alpha=0.85)
        chance = float(np.mean([r[5] for r in rows]))
        ax.axhline(chance, color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)))
        ax.set_xscale("log")
        xmax = max(r[3] for r in rows)
        ax.set_xlim(min(60, 0.7 * min(r[3] for r in rows)), max(150, xmax * 1.4))
        ticks = [t for t in (100, 1000, 10000, 100000) if t <= max(150, xmax * 1.4)]
        ax.set_xticks(ticks)
        ax.set_xticklabels([format(t, ",") for t in ticks])
        ax.minorticks_off()
        ax.set_ylim(0, 100)
        ax.set_title(g, fontsize=MIN_FONT, color=INK, loc="left")
        ax.yaxis.grid(True, color=GRID, linewidth=1)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color(MUTED)
        ax.spines["bottom"].set_color(MUTED)
        ax.tick_params(labelsize=MIN_FONT, colors=MUTED)
        if k // ncol == nrow - 1 or k + ncol >= len(groups):
            ax.set_xlabel("Strongest N peaks of one replicate", fontsize=MIN_FONT, color=INK)
        if k % ncol == 0:
            ax.set_ylabel("Also called in the other (%)", fontsize=MIN_FONT, color=INK)
    for k in range(len(groups), nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    fig.subplots_adjust(left=0.85 / fig_w, right=1 - 0.3 / fig_w, top=1 - 1.35 / fig_h, bottom=2.05 / fig_h,
                        wspace=0.28, hspace=0.62)
    fig.text(0.02, 1 - 0.22 / fig_h, "Do the strongest peaks replicate?", ha="left", va="top",
             fontsize=MIN_FONT + 4, fontweight="bold", color=INK)
    fig.text(0.02, 1 - 0.6 / fig_h,
             "Peaks of one replicate ranked by signal over its control; share of the top N also called in another replicate.",
             ha="left", va="top", fontsize=MIN_FONT, color=MUTED)
    from matplotlib.lines import Line2D
    fig.legend([Line2D([0], [0], color=TARGET_COLOUR, linewidth=2, marker="o", markersize=5),
                Line2D([0], [0], color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)))],
               ["one line per ordered replicate pair; last point = all peaks", "reference: share of ALL merged peaks called in the other replicate (overstates chance)"],
               loc="lower left", bbox_to_anchor=(0.02, 0.38 / fig_h), ncol=1, frameon=False, fontsize=MIN_FONT, labelcolor=INK)
    if a.credit:
        fig.text(0.98, 0.12 / fig_h, a.credit, ha="right", va="bottom", fontsize=MIN_FONT, color=MUTED)
    fig.savefig(a.out_prefix + ".top_peak_recovery.pdf")
    fig.savefig(a.out_prefix + ".top_peak_recovery.png", dpi=170)
    plt.close(fig)


def plot_cross_signal(a, cross_rows):
    groups = sorted(set(r[0] for r in cross_rows))
    if not groups:
        return
    lab_w = 0.11 * max(len(g) for g in groups) + 0.4
    fig_w, fig_h = lab_w + 7.4, 1.8 + 0.62 * len(groups) + 2.5
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([lab_w / fig_w, 2.45 / fig_h, 6.9 / fig_w, 0.62 * len(groups) / fig_h])
    sets = [("called in both replicates", 3, TARGET_COLOUR, "o"), ("called in one replicate only", 4, CONTROL_COLOUR, "s"),
            ("called in neither (peaks of other groups)", 5, "#8A8A8A", "D")]
    for y, g in enumerate(groups):
        rows = [r for r in cross_rows if r[0] == g]
        vals = []
        for _, c, _, _ in sets:
            vv = [r[c] for r in rows if r[c] == r[c]]
            vals.append(float(np.mean(vv)) if vv else float("nan"))
        fin = [v for v in vals if v == v]
        if fin:
            ax.plot([min(fin), max(fin)], [y, y], color=GRID, linewidth=3, zorder=1)
        for (name, c, colr, mk), v in zip(sets, vals):
            if v == v:
                ax.scatter([v], [y], s=110, color=colr, marker=mk, edgecolor="white", linewidth=2, zorder=3)
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels(groups, fontsize=MIN_FONT, color=INK)
    ax.set_ylim(len(groups) - 0.5, -0.5)
    ax.axvline(0, color=MUTED, linewidth=1)
    ax.set_xlabel("log2 (reads / control reads), pooled over the set, in the OTHER replicate", fontsize=MIN_FONT, color=INK)
    ax.xaxis.grid(True, color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(MUTED)
    ax.tick_params(axis="x", labelsize=MIN_FONT, colors=MUTED)
    ax.tick_params(axis="y", length=0)
    fig.text(0.02, 1 - 0.22 / fig_h, "Signal at peaks the other replicate did not call", ha="left", va="top",
             fontsize=MIN_FONT + 4, fontweight="bold", color=INK)
    fig.text(0.02, 1 - 0.6 / fig_h, "Green near purple: real peaks, under-called. Green near grey: not reproduced. Sets under 50 peaks not drawn.",
             ha="left", va="top", fontsize=MIN_FONT, color=MUTED)
    from matplotlib.lines import Line2D
    fig.legend([Line2D([0], [0], color=colr, marker=mk, markersize=10, linestyle="none", markeredgecolor="white")
                for _, _, colr, mk in sets], [s[0] for s in sets], loc="lower left",
               bbox_to_anchor=(0.02, 0.42 / fig_h), ncol=1, frameon=False, fontsize=MIN_FONT, labelcolor=INK)
    if a.credit:
        fig.text(0.98, 0.12 / fig_h, a.credit, ha="right", va="bottom", fontsize=MIN_FONT, color=MUTED)
    fig.savefig(a.out_prefix + ".cross_replicate_signal.pdf")
    fig.savefig(a.out_prefix + ".cross_replicate_signal.png", dpi=170)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True, help="multiBamSummary raw counts over the merged peaks")
    ap.add_argument("--presence", default=None, help="merged_peaks_table.txt (which sample called which peak)")
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--exclude-contigs", default=None, help="regular expression; peaks on matching contigs are left out")
    ap.add_argument("--out-prefix", default="peak_signal_qc")
    ap.add_argument("--title", default="Replicate agreement on signal at peaks")
    ap.add_argument("--credit", default="")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    rx = re.compile(a.exclude_contigs) if a.exclude_contigs else None
    samples, keys, counts = read_counts(a.counts, rx)
    group, ctrl_of_group, ctrl_groups = read_design(a.samplesheet, samples)
    n = len(samples)
    if n < 2:
        die("need at least two samples")
    lib = counts.sum(axis=0)
    if np.any(lib <= 0):
        die("no counts at the merged peaks for: " + ", ".join(s for s, l in zip(samples, lib) if l <= 0))
    cpm = counts / lib * 1e6
    logc = np.log2(cpm + 1.0)
    role = {s: ("control" if group[s] in ctrl_groups else "target") for s in samples}
    idx = {s: i for i, s in enumerate(samples)}
    members = {}
    for s in samples:
        members.setdefault(group[s], []).append(s)

    plt.rcParams["font.family"] = pick_font()
    plt.rcParams["font.size"] = MIN_FONT
    plt.rcParams["pdf.fonttype"] = 42

    # ---- 1. correlation heatmap with tree ------------------------------------------
    corr = spearman_matrix(counts)
    order, root = average_linkage(1.0 - corr)
    with open(a.out_prefix + ".correlation_matrix.tsv", "w") as out:
        out.write("sample\t" + "\t".join(samples[i] for i in order) + "\n")
        for i in order:
            out.write(samples[i] + "\t" + "\t".join("%.4f" % corr[i, j] for j in order) + "\n")

    cell = 0.62 if n <= 30 else 0.34
    show_numbers = n <= 30
    lab_w = 0.11 * max(len(s) for s in samples) + 0.4
    left, right, top, bottom, tree_h = lab_w, 1.5, 1.2, lab_w + 0.3, 1.1
    fig_w = max(9.5, left + n * cell + right)
    fig_h = top + tree_h + n * cell + bottom
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([left / fig_w, bottom / fig_h, n * cell / fig_w, n * cell / fig_h])
    tax = fig.add_axes([left / fig_w, (bottom + n * cell + 0.05) / fig_h, n * cell / fig_w, tree_h / fig_h])
    draw_tree(tax, root, n)
    cmap = LinearSegmentedColormap.from_list("seq", [SEQ_LIGHT, SEQ_DARK])
    sub = corr[np.ix_(order, order)]
    off = sub[~np.eye(n, dtype=bool)]
    # scale on the off-diagonal values only: the diagonal is 1 by definition
    lo = float(np.nanmin(off)) if off.size and np.isfinite(off).any() else 0.0
    hi = float(np.nanmax(off)) if off.size and np.isfinite(off).any() else 1.0
    vmin = math.floor(lo * 10 + 1e-9) / 10.0
    vmax = min(1.0, math.ceil(hi * 10 - 1e-9) / 10.0)
    if vmax - vmin < 0.2:
        vmin = max(-1.0, vmax - 0.2)
    for i in range(n):
        for j in range(n):
            v = sub[i, j]
            if i == j:
                ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=DIAG, edgecolor="white", linewidth=2))
                continue
            frac = 0.0 if v != v else (v - vmin) / max(vmax - vmin, 1e-9)
            frac = float(min(max(frac, 0.0), 1.0))     # float: cmap(1) would be index 1
            ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=cmap(frac),
                                       edgecolor="white", linewidth=2))
            if show_numbers and v == v:
                ax.text(j + 0.5, i + 0.5, "%.2f" % v, ha="center", va="center", fontsize=MIN_FONT,
                        color="white" if frac > 0.6 else INK)
    ax.set_xlim(0, n)
    ax.set_ylim(n, 0)
    ax.set_xticks([k + 0.5 for k in range(n)])
    ax.set_yticks([k + 0.5 for k in range(n)])
    labs = [samples[i] for i in order]
    ax.set_xticklabels(labs, rotation=90, fontsize=MIN_FONT, color=INK)
    ax.set_yticklabels(labs, fontsize=MIN_FONT, color=INK)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cax = fig.add_axes([(left + n * cell + 0.35) / fig_w, bottom / fig_h, 0.22 / fig_w, min(3.0, n * cell) / fig_h])
    sm = plt.cm.ScalarMappable(norm=plt.Normalize(vmin, vmax), cmap=cmap)
    cb = fig.colorbar(sm, cax=cax)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=MIN_FONT, length=3)
    cb.set_label("Spearman", fontsize=MIN_FONT, color=INK)
    fig.text(0.02, 1 - 0.25 / fig_h, a.title, ha="left", va="top", fontsize=MIN_FONT + 4,
             fontweight="bold", color=INK)
    fig.text(0.02, 1 - 0.62 / fig_h,
             "Spearman correlation of read counts at the %s merged peaks; grey = sample against itself\n"
             "Order and tree from average-linkage clustering; colour scale spans the comparisons shown" % format(len(keys), ","),
             ha="left", va="top", fontsize=MIN_FONT, color=MUTED)
    if a.credit:
        fig.text(0.02, 0.15 / fig_h, a.credit, ha="left", va="bottom", fontsize=MIN_FONT, color=MUTED)
    fig.savefig(a.out_prefix + ".correlation_heatmap.pdf")
    fig.savefig(a.out_prefix + ".correlation_heatmap.png", dpi=170)
    plt.close(fig)

    # ---- 2. PCA ------------------------------------------------------------------------
    x = logc - logc.mean(axis=1, keepdims=True)
    x = x[np.var(logc, axis=1) > 0]
    u, sv, vt = np.linalg.svd(x, full_matrices=False)
    var = sv ** 2
    pct = 100.0 * var / var.sum()
    pcs = vt.T * sv                     # sample scores
    with open(a.out_prefix + ".pca.tsv", "w") as out:
        out.write("sample\tgroup\trole\tPC1\tPC2\tPC3\n")
        for i, s in enumerate(samples):
            out.write("%s\t%s\t%s\t%s\n" % (s, group[s], role[s],
                      "\t".join("%.4f" % (pcs[i, k] if k < pcs.shape[1] else 0.0) for k in range(3))))
    fig = plt.figure(figsize=(10.5, 8.2))
    ax = fig.add_axes([0.11, 0.12, 0.72, 0.70])
    for g, ms in sorted(members.items()):
        ii = [idx[s] for s in ms]
        col = CONTROL_COLOUR if g in ctrl_groups else TARGET_COLOUR
        cx, cy = float(np.mean(pcs[ii, 0])), float(np.mean(pcs[ii, 1]))
        for i in ii:                    # spokes: replicate spread is the line length
            ax.plot([cx, pcs[i, 0]], [cy, pcs[i, 1]], color=col, linewidth=1.5, alpha=0.6, zorder=1)
        ax.scatter(pcs[ii, 0], pcs[ii, 1], s=90, color=col, edgecolor="white", linewidth=2, zorder=2,
                   marker="s" if g in ctrl_groups else "o")
        ax.annotate(g, (cx, cy), xytext=(8, 8), textcoords="offset points", fontsize=MIN_FONT, color=INK)
    ax.set_xlabel("PC1 (%.1f%% of variance)" % pct[0], fontsize=MIN_FONT, color=INK)
    ax.set_ylabel("PC2 (%.1f%% of variance)" % (pct[1] if len(pct) > 1 else 0.0), fontsize=MIN_FONT, color=INK)
    ax.grid(color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=MIN_FONT)
    from matplotlib.lines import Line2D
    ax.legend([Line2D([0], [0], marker="o", color="none", markerfacecolor=TARGET_COLOUR, markersize=10),
               Line2D([0], [0], marker="s", color="none", markerfacecolor=CONTROL_COLOUR, markersize=10)],
              ["target", "control"], loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False,
              fontsize=MIN_FONT, labelcolor=INK)
    fig.text(0.02, 0.975, a.title + " - PCA", ha="left", va="top", fontsize=MIN_FONT + 4,
             fontweight="bold", color=INK)
    fig.text(0.02, 0.928, "log2(CPM + 1) at the merged peaks. Replicates of a group are joined to "
             "their centre: short spokes = tight replicates.",
             ha="left", va="top", fontsize=MIN_FONT, color=MUTED)
    if a.credit:
        fig.text(0.02, 0.015, a.credit, ha="left", va="bottom", fontsize=MIN_FONT, color=MUTED)
    fig.savefig(a.out_prefix + ".pca.pdf")
    fig.savefig(a.out_prefix + ".pca.png", dpi=170)
    plt.close(fig)

    # ---- 3. per-group table --------------------------------------------------------------
    presence, called = (None, [])
    if a.presence:
        presence, called = read_presence(a.presence, samples)
    with open(a.out_prefix + ".replicate_summary.tsv", "w") as out:
        out.write("group\tcontrol_group\treplicates\tpeaks_in_group\tpeaks_in_all_replicates\t"
                  "pct_in_all_replicates\twithin_group_spearman\tvs_control_spearman\t"
                  "enrichment_spearman\twithin_group_spearman_all_peaks\t"
                  "enrichment_spearman_split_control\tnote\n")
        for g in sorted(members):
            if g in ctrl_groups:
                continue
            ms = sorted(members[g])
            cg = ctrl_of_group.get(g, "")
            cs = sorted(members.get(cg, []))
            note = []
            if presence is not None and any(s in called for s in ms):
                sel = np.array([bool(presence.get(k, set()) & set(ms)) for k in keys])
                allrep = np.array([set(ms) <= presence.get(k, set()) for k in keys])
                n_grp, n_all = int(sel.sum()), int((sel & allrep).sum())
            else:
                sel = np.ones(len(keys), dtype=bool)
                n_grp, n_all = len(keys), -1
                note.append("no peak calls found for this group; all merged peaks used")
            if n_grp < 50:
                note.append("fewer than 50 peaks: correlations not computed")
            fmt = lambda v: "NA" if v != v else "%.3f" % v
            within = vsctrl = enr = within_all = enr_split = float("nan")
            if len(ms) >= 2 and n_grp >= 50:
                sub = cpm[sel]
                pairs = [(i, j) for i in range(len(ms)) for j in range(i + 1, len(ms))]
                within = float(np.nanmean([spearman(sub[:, idx[ms[i]]], sub[:, idx[ms[j]]]) for i, j in pairs]))
                if cs:
                    vsctrl = float(np.nanmean([spearman(sub[:, idx[s]], sub[:, idx[c]]) for s in ms for c in cs]))
                    cmean = np.mean(sub[:, [idx[c] for c in cs]], axis=1)
                    e = {s: np.log2((sub[:, idx[s]] + 1.0) / (cmean + 1.0)) for s in ms}
                    enr = float(np.nanmean([spearman(e[ms[i]], e[ms[j]]) for i, j in pairs]))
                    if len(cs) >= 2:
                        es = []
                        for i, j in pairs:
                            ci, cj = cs[i % len(cs)], cs[j % len(cs)]
                            if ci == cj:
                                continue
                            ei = np.log2((sub[:, idx[ms[i]]] + 1.0) / (sub[:, idx[ci]] + 1.0))
                            ej = np.log2((sub[:, idx[ms[j]]] + 1.0) / (sub[:, idx[cj]] + 1.0))
                            es.append(spearman(ei, ej))
                        if es:
                            enr_split = float(np.nanmean(es))
                else:
                    note.append("no control samples in the count table")
            elif len(ms) < 2:
                note.append("single replicate")
            if len(ms) >= 2:
                within_all = float(np.nanmean([spearman(cpm[:, idx[ms[i]]], cpm[:, idx[ms[j]]])
                                               for i in range(len(ms)) for j in range(i + 1, len(ms))]))
            out.write("%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                g, cg or "NA", len(ms), n_grp, "NA" if n_all < 0 else n_all,
                "NA" if n_all < 0 or n_grp == 0 else "%.1f" % (100.0 * n_all / n_grp),
                fmt(within), fmt(vsctrl), fmt(enr), fmt(within_all), fmt(enr_split), "; ".join(note) or "."))
    with open(a.out_prefix + ".replicate_summary.tsv") as fh:
        sys.stderr.write(fh.read())

    # ---- 4. top-peak recovery and cross-replicate signal -----------------------------------
    if presence is not None and called:
        rec_rows, cross_rows = top_and_cross(a, keys, cpm, idx, members, ctrl_of_group, ctrl_groups, presence, called,
                                             float(np.median(lib)) / 1e6)
        if rec_rows:
            plot_top_recovery(a, rec_rows)
            plot_cross_signal(a, cross_rows)
        for nm in ("top_peak_recovery", "cross_replicate_signal"):
            with open(a.out_prefix + "." + nm + ".tsv") as fh:
                sys.stderr.write("\n" + nm + "\n" + fh.read())
    else:
        sys.stderr.write("no peak calls given (--presence): top-peak recovery and cross-replicate signal skipped\n")
    sys.stderr.write("wrote %s.{correlation_heatmap,pca}.{pdf,png}, .correlation_matrix.tsv, .pca.tsv, "
                     ".replicate_summary.tsv (%d samples, %d peaks)\n" % (a.out_prefix, n, len(keys)))


if __name__ == "__main__":
    main()
