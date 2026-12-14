#!/usr/bin/env python3
# =============================================================================
# splice_site_profile.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-12-14
#
# Average signal across exon-intron junctions of internal exons, per base:
# the intron upstream of the 3' splice site into the exon, and the exon into
# the intron downstream of the 5' splice site. Modelled on Figure 1D of
# Glaich, Leader, Lev Maor and Ast, Nucleic Acids Res 2019
# (doi:10.1093/nar/gkz338), which shows 500 bp of intron and 75 bp of exon at
# each junction.
#
# What it does
#   1. Internal exons from the GTF: first and last exon of every transcript
#      dropped; overlapping exons on one strand collapsed to the one annotated
#      in the most transcripts (ties: the longer one). Optional biotype filter,
#      contig exclusion, minimum exon length and minimum flanking intron length.
#   2. For every sample, the mean bigWig value at each position relative to
#      the 3' splice site and to the 5' splice site, read in transcript
#      direction (minus-strand exons are reversed).
#   3. For every target group: each replicate MINUS its paired control
#      replicate (same replicate number), then the mean over replicates.
#
# Differences from the paper, on purpose
#   * Every internal exon is used. The exon counts printed on the paper's panel
#     are exons selected for carrying the signal (k-means clusters of the same
#     signal that is then plotted). Selecting exons by the signal and plotting
#     that signal makes a peak at the selected position partly by construction,
#     so no such selection is made here.
#   * The reference profile (the paper's nucleosome occupancy came from
#     separate MNase-seq data) is optional: a group of this run, for example a
#     histone H3 sample, or an external bigWig. It is drawn as its own row
#     under the target, on the same x axis, not on a second y axis.
#   * No read shifting: the pipeline's bigWig files are fragment coverage from
#     paired-end reads.
#
# Output (in --outdir)
#   <group>.splice_site_profile.png / .pdf
#   splice_site_profile.tsv        every sample and every group, per position
#   internal_exons.bed             the exons used
#   README.txt
#
# Only standard ASCII characters are used in this file.
# =============================================================================

import argparse
import csv
import gzip
import os
import re
import sys

VERSION = "1.0.0"
MIN_FONT = 12
INK = "#1A1A1A"
MUTED = "#555555"
TARGET_COLOUR = "#7A3E9D"
CONTROL_COLOUR = "#8A8A8A"
REFERENCE_COLOUR = "#2E8B57"


def warn(msg):
    sys.stderr.write("WARNING: " + msg + "\n")


def safe(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


def read_design(path):
    groups, ctrl = {}, {}
    with open(path, newline="") as fh:
        text = fh.read().replace("\r", "")
    rd = csv.DictReader(text.splitlines())
    names = {k.strip().lower(): k for k in (rd.fieldnames or [])}
    if "group" not in names or "replicate" not in names:
        sys.exit("ERROR: the samplesheet needs a group and a replicate column")
    for rec in rd:
        g = (rec[names["group"]] or "").strip()
        r = (rec[names["replicate"]] or "").strip()
        if not g:
            continue
        s = "%s_R%s" % (g, r)
        if s not in groups.setdefault(g, []):
            groups[g].append(s)
        c = (rec.get(names.get("control", ""), "") or "").strip()
        if c:
            ctrl[g] = c
    return groups, ctrl


def match_bigwigs(paths, samples):
    out = {}
    for p in paths:
        b = os.path.basename(p)
        hit = [s for s in samples if b.startswith(s + ".") or b.startswith(s + "_")]
        if hit:
            s = max(hit, key=len)
            if s not in out or len(b) < len(os.path.basename(out[s])):
                out[s] = p
    return out


def paired_control(sample, controls):
    if not controls:
        return None
    m = re.search(r"_R(\d+)$", sample)
    r = int(m.group(1)) if m else 1
    for c in controls:
        mc = re.search(r"_R(\d+)$", c)
        if mc and int(mc.group(1)) == r:
            return c
    return controls[(r - 1) % len(controls)]


def internal_exons(gtf, a, exclude_rx):
    """-> list of (chrom, start, end, strand, n_transcripts, up_intron, down_intron); 1-based closed.
    up/down are in transcript direction: the intron before the 3'ss and after the 5'ss."""
    rx = re.compile(r'(\S+)\s+"([^"]*)"')
    tx = {}
    opener = gzip.open if str(gtf).endswith(".gz") else open
    n_biotype_seen = 0
    with opener(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "exon" or f[6] not in "+-":
                continue
            if exclude_rx is not None and exclude_rx.search(f[0]):
                continue
            attr = dict(rx.findall(f[8]))
            tid = attr.get("transcript_id")
            if not tid:
                continue
            bt = attr.get("gene_biotype") or attr.get("gene_type")
            if bt:
                n_biotype_seen += 1
                if a.biotype and bt != a.biotype:
                    continue
            tx.setdefault((f[0], f[6], tid), []).append((int(f[3]), int(f[4])))
    if a.biotype and n_biotype_seen == 0:
        warn("the GTF has no gene_biotype / gene_type attribute; the biotype filter was not applied")
    count, flank = {}, {}
    for (c, strand, _), ex in tx.items():
        ex = sorted(set(ex))
        if len(ex) < 3:
            continue
        for i in range(1, len(ex) - 1):
            s, e = ex[i]
            left = s - ex[i - 1][1] - 1                   # intron on the lower-coordinate side
            right = ex[i + 1][0] - e - 1
            up, down = (left, right) if strand == "+" else (right, left)
            key = (c, s, e, strand)
            count[key] = count.get(key, 0) + 1
            old = flank.get(key)
            flank[key] = (up, down) if old is None else (min(old[0], up), min(old[1], down))
    # collapse overlapping exons on one strand to the most annotated one
    by = {}
    for (c, s, e, strand), n in count.items():
        by.setdefault((c, strand), []).append((s, e, n))
    out, n_all = [], len(count)
    for (c, strand), lst in by.items():
        lst.sort()
        cluster, cend = [], -1
        for s, e, n in lst + [(10 ** 15, 10 ** 15, 0)]:
            if cluster and s > cend:
                bs, be, bn = max(cluster, key=lambda x: (x[2], x[1] - x[0]))
                up, down = flank[(c, bs, be, strand)]
                out.append((c, bs, be, strand, bn, up, down))
                cluster = []
            cluster.append((s, e, n))
            cend = max(cend, e) if len(cluster) > 1 else e
    n_collapsed = len(out)
    out = [x for x in out if (x[2] - x[1] + 1) >= a.min_exon and x[5] >= a.min_intron and x[6] >= a.min_intron]
    out.sort()
    return out, n_all, n_collapsed


def profile(bw, exons, a, np):
    """Mean per-base signal around the 3'ss and the 5'ss, in transcript direction."""
    w3 = a.intron_bp + a.exon_bp            # 3'ss: intron_bp of intron, then exon_bp of exon
    acc3, acc5 = np.zeros(w3), np.zeros(w3)
    n3 = n5 = 0
    chroms = bw.chroms()
    for (c, s, e, strand, _, _, _) in exons:
        size = chroms.get(c)
        if size is None:
            continue
        # 0-based half-open windows on the genome
        if strand == "+":
            a3, b3 = s - 1 - a.intron_bp, s - 1 + a.exon_bp       # acceptor at exon start
            a5, b5 = e - a.exon_bp, e + a.intron_bp               # donor at exon end
        else:
            a3, b3 = e - a.exon_bp, e + a.intron_bp               # acceptor at the higher coordinate
            a5, b5 = s - 1 - a.intron_bp, s - 1 + a.exon_bp
        for which, (x0, x1) in (("3", (a3, b3)), ("5", (a5, b5))):
            if x0 < 0 or x1 > size:
                continue
            v = np.nan_to_num(np.asarray(bw.values(c, x0, x1), dtype=float))
            if strand == "-":
                v = v[::-1]
            if which == "3":
                acc3 += v
                n3 += 1
            else:
                acc5 += v
                n5 += 1
    return acc3 / max(n3, 1), acc5 / max(n5, 1), n3, n5


def smooth(v, k, np):
    if k <= 1:
        return v
    k = k if k % 2 else k + 1
    pad = np.pad(v, k // 2, mode="edge")
    return np.convolve(pad, np.ones(k) / k, mode="valid")


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Arial", "Liberation Sans", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


def draw(base, group, mean3, mean5, reps, ref, n3, n5, a, np, plt, sub_label):
    """reps: [(sample, p3, p5)] thin lines; ref: (label, p3, p5) or None."""
    x3 = np.arange(-a.intron_bp, a.exon_bp)
    x5 = np.arange(-a.exon_bp, a.intron_bp)
    rows = 2 if ref else 1
    fig, axes = plt.subplots(rows, 2, figsize=(10.5, 4.6 + (2.4 if ref else 0)), sharey="row",
                             gridspec_kw=dict(wspace=0.06, hspace=0.22,
                                              height_ratios=[2, 1] if ref else [1]), squeeze=False)
    for j, (x, m, key, ss) in enumerate(((x3, mean3, 1, "3'ss"), (x5, mean5, 2, "5'ss"))):
        ax = axes[0][j]
        for (s, p3, p5) in reps:
            ax.plot(x, smooth(p3 if j == 0 else p5, a.smooth, np), color=TARGET_COLOUR, lw=0.8, alpha=0.35)
        ax.plot(x, smooth(m, a.smooth, np), color=TARGET_COLOUR, lw=2.2)
        ax.axhline(0, color=MUTED, lw=0.8)
        for r in range(rows):
            b = axes[r][j]
            b.axvline(0, color=INK, lw=1.0, ls=(0, (3, 3)))
            b.axvspan(0 if j == 0 else -a.exon_bp, a.exon_bp if j == 0 else 0, color="#EFEFEF", lw=0, zorder=0)
            for side in ("top", "right"):
                b.spines[side].set_visible(False)
            if j == 1:
                b.spines["left"].set_visible(False)
                b.tick_params(axis="y", length=0)
            b.set_xlim(x[0], x[-1])
            b.margins(y=0.08)
        ax.set_title("%s  (%s exons)" % (ss, "{:,}".format(n3 if j == 0 else n5)), loc="left",
                     fontsize=MIN_FONT, color=INK)
        if ref:
            b = axes[1][j]
            b.plot(x, smooth(ref[key], a.smooth, np), color=REFERENCE_COLOUR, lw=2.0)
            ax.set_xticklabels([])
        axes[rows - 1][j].set_xlabel("Position relative to the %s (bp); grey = exon" % ss)
    axes[0][0].set_ylabel(sub_label)
    if ref:
        axes[1][0].set_ylabel(ref[0])
    fig.suptitle("%s at exon-intron junctions of internal exons" % group, x=0.01, ha="left",
                 fontsize=MIN_FONT + 2, color=INK)
    note = "Thick line: mean of %d replicate%s; thin lines: each replicate." % (len(reps), "" if len(reps) == 1 else "s")
    if a.smooth > 1:
        note += " Running mean over %d bp." % a.smooth
    fig.text(0.01, 0.005, note + " " + a.credit, ha="left", va="bottom", color=MUTED)
    fig.subplots_adjust(left=0.09, right=0.985, top=0.86, bottom=0.17 if not ref else 0.13)
    fig.savefig(base + ".png", dpi=150)
    fig.savefig(base + ".pdf")
    plt.close(fig)


README = """splice_site_profile
===================
Made by splice_site_profile.py %(version)s (Katharina E. Hayer, co-created with Claude).

Average signal per base across the exon-intron junctions of internal exons:
%(intron)d bp of intron and %(exon)d bp of exon at the 3' splice site and at the
5' splice site, read in transcript direction. Layout after Figure 1D of Glaich
et al., Nucleic Acids Res 2019 (doi:10.1093/nar/gkz338).

<group>.splice_site_profile.png / .pdf   one figure per target group
splice_site_profile.tsv                  every sample and group, per position
internal_exons.bed                       the exons used

How the curves are made
-----------------------
Signal: %(norm)s.
Each target replicate has its paired control replicate (same replicate number)
subtracted per position; the thick line is the mean over replicates and the
thin lines are the replicates. A group without a control is drawn as it is.

Reading the figure
------------------
1. A bump at a splice site that is also in the control antibody is not
   antibody-specific; the subtraction removes it only as far as the two
   libraries are scaled alike. Look at the control columns in the table.
2. Exons are GC-rich and nucleosome-rich compared with introns, so many
   chromatin signals rise over exons. A rise that follows a histone H3
   reference is nucleosome occupancy, not specific binding at the junction.
3. Every internal exon is averaged. No exon was selected for carrying signal,
   because selecting by the plotted signal creates a peak by construction.
4. The replicate lines show how far the shape is reproducible. A feature that
   only one replicate has should not be interpreted.

This run
--------
%(summary)s
"""


def main():
    ap = argparse.ArgumentParser(description="Signal across exon-intron junctions of internal exons.")
    ap.add_argument("--bigwigs", nargs="*", default=[])
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--outdir", default="splice_site_profile")
    ap.add_argument("--intron-bp", type=int, default=500)
    ap.add_argument("--exon-bp", type=int, default=75)
    ap.add_argument("--min-exon", type=int, default=None, help="shortest exon kept [default: --exon-bp]")
    ap.add_argument("--min-intron", type=int, default=0, help="shortest flanking intron kept")
    ap.add_argument("--biotype", default="protein_coding", help="gene biotype kept; empty for all")
    ap.add_argument("--exclude-contigs", default=None, help="regular expression of contigs to leave out")
    ap.add_argument("--max-exons", type=int, default=0, help="random subsample of exons; 0 = all")
    ap.add_argument("--smooth", type=int, default=1, help="running mean in bp; 1 = none")
    ap.add_argument("--reference", default=None,
                    help="a group of this run (e.g. a histone H3 group) or a bigWig file, drawn as a second row")
    ap.add_argument("--norm-label", default="as in the pipeline's bigWig files")
    ap.add_argument("--credit", default="co-created with Claude")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    if a.min_exon is None:
        a.min_exon = a.exon_bp

    os.makedirs(a.outdir, exist_ok=True)
    summary = []

    def finish():
        with open(os.path.join(a.outdir, "README.txt"), "w") as fh:
            fh.write(README % dict(version=VERSION, intron=a.intron_bp, exon=a.exon_bp, norm=a.norm_label,
                                   summary="\n".join(summary) or "nothing drawn"))
        sys.stdout.write("\n".join(summary) + "\n")

    try:
        import numpy as np
        import pyBigWig
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as err:
        summary.append("No profile: %s" % err)
        return finish()

    groups, ctrl = read_design(a.samplesheet)
    samples = [s for g in groups.values() for s in g]
    bw = match_bigwigs([p for p in a.bigwigs if os.path.isfile(p)], samples)
    if not bw:
        summary.append("No profile: no bigWig file name starts with a sample name.")
        return finish()

    rx = re.compile(a.exclude_contigs) if a.exclude_contigs else None
    exons, n_all, n_collapsed = internal_exons(a.gtf, a, rx)
    if not exons:
        summary.append("No profile: no internal exon passed the filters.")
        return finish()
    summary.append("Internal exons: %s annotated, %s after collapsing overlaps, %s used (exon >= %d bp, "
                   "flanking introns >= %d bp%s)." % (
                       "{:,}".format(n_all), "{:,}".format(n_collapsed), "{:,}".format(len(exons)), a.min_exon,
                       a.min_intron, ", biotype %s" % a.biotype if a.biotype else ""))
    if a.max_exons and len(exons) > a.max_exons:
        rng = np.random.default_rng(1)
        exons = [exons[i] for i in sorted(rng.choice(len(exons), a.max_exons, replace=False))]
        summary.append("Random subsample of %s exons (seed 1)." % "{:,}".format(len(exons)))
    with open(os.path.join(a.outdir, "internal_exons.bed"), "w") as out:
        for (c, s, e, strand, n, up, down) in exons:
            out.write("%s\t%d\t%d\tn_transcripts=%d;up_intron=%d;down_intron=%d\t0\t%s\n" % (c, s - 1, e, n, up, down, strand))

    prof = {}
    for s in samples:
        if s in bw:
            h = pyBigWig.open(bw[s])
            prof[s] = profile(h, exons, a, np)
            h.close()
    ref = None
    if a.reference:
        if a.reference in groups:
            rs = [s for s in groups[a.reference] if s in prof]
            if rs:
                ref = ("%s\n(mean signal)" % a.reference, np.mean([prof[s][0] for s in rs], axis=0),
                       np.mean([prof[s][1] for s in rs], axis=0))
        elif os.path.isfile(a.reference):
            h = pyBigWig.open(a.reference)
            p = profile(h, exons, a, np)
            h.close()
            ref = ("Reference\n(mean signal)", p[0], p[1])
        if ref is None:
            summary.append("Reference '%s' is neither a group with bigWig files nor a file; no reference row." % a.reference)

    plt.rcParams.update({"font.family": pick_font(), "font.size": MIN_FONT, "pdf.fonttype": 42})
    control_groups = set(ctrl.values())
    x3 = list(range(-a.intron_bp, a.exon_bp))
    x5 = list(range(-a.exon_bp, a.intron_bp))
    table = {}                                            # column -> (p3, p5)
    for s in prof:
        table[s] = (prof[s][0], prof[s][1])
    for g, members in groups.items():
        if g in control_groups and g not in ctrl:
            continue
        if a.reference and g == a.reference:
            continue
        ms = [s for s in members if s in prof]
        if not ms:
            continue
        cs = [s for s in groups.get(ctrl.get(g, ""), []) if s in prof]
        reps = []
        for s in ms:
            c = paired_control(s, cs)
            p3 = prof[s][0] - (prof[c][0] if c else 0.0)
            p5 = prof[s][1] - (prof[c][1] if c else 0.0)
            reps.append((s, p3, p5))
        m3 = np.mean([r[1] for r in reps], axis=0)
        m5 = np.mean([r[2] for r in reps], axis=0)
        table[g + ("_minus_control" if cs else "_mean")] = (m3, m5)
        label = "%s minus %s\n(mean signal difference)" % (g, ctrl[g]) if cs else "%s\n(mean signal)" % g
        draw(os.path.join(a.outdir, safe(g) + ".splice_site_profile"), g, m3, m5, reps, ref,
             prof[ms[0]][2], prof[ms[0]][3], a, np, plt, label)
        summary.append("%s: %d replicate%s%s; %s exons at the 3'ss, %s at the 5'ss" % (
            g, len(ms), "" if len(ms) == 1 else "s", ", control %s subtracted" % ctrl[g] if cs else ", no control",
            "{:,}".format(prof[ms[0]][2]), "{:,}".format(prof[ms[0]][3])))
    cols = list(table)
    with open(os.path.join(a.outdir, "splice_site_profile.tsv"), "w") as out:
        out.write("site\tposition\t" + "\t".join(cols) + "\n")
        for which, xs, k in (("3ss", x3, 0), ("5ss", x5, 1)):
            for i, x in enumerate(xs):
                out.write("%s\t%d\t%s\n" % (which, x, "\t".join("%.5g" % table[c][k][i] for c in cols)))
    finish()


if __name__ == "__main__":
    main()
