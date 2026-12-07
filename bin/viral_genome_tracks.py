#!/usr/bin/env python3
# =============================================================================
# viral_genome_tracks.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-12-07
#
# Whole-genome signal tracks for the viral contigs of a run (for example Ad5 or
# HSV17_NR). For every viral contig and every target group it draws one figure:
# a row per replicate of the group, a row per replicate of its control
# antibody, and the genes of the contig underneath.
#
# Input : the pipeline's per-sample bigWig files (the same ones the peak caller
#         and IGV session use, so they carry the run's normalisation), the
#         samplesheet and the GTF.
# Output: <contig>.<group>.png            one figure per target group
#         <contig>.tracks.pdf             the same figures, one per page
#         <contig>.binned_signal.tsv      the plotted values for every sample
#         README.txt
#
# Reading the figures
#   * All rows of ONE figure share one y axis, so a target replicate can be
#     compared with its control antibody directly. Scales differ BETWEEN
#     figures; the top value is printed on the first row.
#   * Values are the mean bigWig signal per bin.
#   * A control antibody that follows the target along the genome means the
#     signal is mostly accessible or abundant viral DNA, not antibody-specific
#     binding.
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
PLUS_COLOUR = "#2E8B57"
MINUS_COLOUR = "#255C99"
LABEL_KEYS = ("gene_name", "gene", "Name", "locus_tag", "gene_id", "ID")


def warn(msg):
    sys.stderr.write("WARNING: " + msg + "\n")


def safe(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


def read_design(path):
    """samplesheet -> ordered {group: [sample]}, {group: control group}."""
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
    """The plain per-sample file: shortest name starting with the sample name."""
    out = {}
    for p in paths:
        b = os.path.basename(p)
        hit = [s for s in samples if b.startswith(s + ".") or b.startswith(s + "_")]
        if hit:
            s = max(hit, key=len)
            if s not in out or len(b) < len(os.path.basename(out[s])):
                out[s] = p
    return out


def read_genes(path, contigs):
    """{contig: [(start, end, strand, label)]} from gene lines, else from exons."""
    genes, from_gene = {}, set()
    rx = re.compile(r'(\S+)\s+"([^"]*)"')
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in contigs or f[2] not in ("gene", "exon"):
                continue
            attr = dict(rx.findall(f[8]))
            if not attr:                                  # GFF3 style key=value
                attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            gid = attr.get("gene_id") or attr.get("ID") or attr.get("Parent")
            if not gid:
                continue
            label = next((attr[k] for k in LABEL_KEYS if attr.get(k)), gid)
            key = (f[0], gid)
            s, e = int(f[3]), int(f[4])
            if f[2] == "gene":
                genes[key] = [s, e, f[6], label]
                from_gene.add(key)
            elif key not in from_gene:
                g = genes.setdefault(key, [s, e, f[6], label])
                g[0], g[1] = min(g[0], s), max(g[1], e)
    out = {}
    for (c, _), g in genes.items():
        out.setdefault(c, []).append(tuple(g))
    for c in out:
        out[c].sort()
    return out


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Arial", "Liberation Sans", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


def draw(fig_path, pdf, contig, length, group, lanes, values, genes, a, np, plt):
    """lanes: [(sample, colour)]; values: {sample: array of bins}."""
    lab_w = 0.105 * max(len(s) for s, _ in lanes) + 0.95
    plot_w = 9.0
    fig_w = lab_w + plot_w + 0.3
    lane_h, gene_h, top, bottom = 0.62, 1.5, 0.95, 0.8
    fig_h = top + lane_h * len(lanes) + gene_h + bottom
    fig = plt.figure(figsize=(fig_w, fig_h))
    ymax = max(float(values[s].max()) for s, _ in lanes)
    ymax = ymax if ymax > 0 else 1.0
    x = np.linspace(0, length, len(values[lanes[0][0]]))
    left, width = lab_w / fig_w, plot_w / fig_w
    for j, (s, col) in enumerate(lanes):
        y0 = (bottom + gene_h + lane_h * (len(lanes) - 1 - j)) / fig_h
        ax = fig.add_axes([left, y0, width, 0.82 * lane_h / fig_h])
        ax.fill_between(x, 0, values[s], step="mid", color=col, lw=0)
        ax.set_xlim(0, length)
        ax.set_ylim(0, ymax * 1.05)
        ax.set_xticks([])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(MUTED)
        ax.set_yticks([0, ymax] if j == 0 else [])
        if j == 0:
            ax.set_yticklabels(["0", "%.3g" % ymax])
        ax.text(-0.075, 0.5, s, transform=ax.transAxes, ha="right", va="center", color=col)
    # genes: plus strand above the line, minus strand below, names where they fit
    gax = fig.add_axes([left, bottom / fig_h, width, 0.92 * gene_h / fig_h])
    gax.axhline(0, color=MUTED, lw=0.8)
    char_bp = length * 0.105 / plot_w                      # bp covered by one character
    ends = {}
    for (s, e, strand, label) in genes:
        up = strand != "-"
        col = PLUS_COLOUR if up else MINUS_COLOUR
        y = 0.55 if up else -0.55
        gax.fill_between([s, e], y - 0.28, y + 0.28, color=col, lw=0, alpha=0.85)
        need = len(label) * char_bp
        for level in (1, 2, 3):
            key = (up, level)
            start = (s + e) / 2.0 - need / 2.0
            if start > ends.get(key, -1e18) and start >= 0 and start + need <= length:
                ends[key] = start + need + 0.5 * char_bp
                gax.text((s + e) / 2.0, (0.55 + 0.72 * level) * (1 if up else -1), label,
                         ha="center", va="center", color=INK, fontsize=MIN_FONT)
                break
    gax.set_xlim(0, length)
    gax.set_ylim(-3.2, 3.2)
    gax.set_yticks([0.55, -0.55])
    gax.set_yticklabels(["+ strand", "- strand"])
    gax.tick_params(axis="y", length=0)
    for side in ("top", "right", "left"):
        gax.spines[side].set_visible(False)
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    gax.xaxis.set_major_locator(MaxNLocator(nbins=8, integer=True))
    gax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "{:,}".format(int(round(v)))))
    gax.set_xlabel("%s position (bp)" % contig)
    fig.text(0.02, 1 - 0.30 / fig_h, "%s across %s (%s bp)" % (group, contig, "{:,}".format(length)),
             ha="left", va="center", color=INK, fontsize=MIN_FONT + 2)
    fig.text(0.02, 1 - 0.62 / fig_h,
             "%s. Mean per %s bp bin; one scale for all rows of this figure." % (
                 a.norm_label, "{:,}".format(int(round(length / float(len(x)))))),
             ha="left", va="center", color=MUTED)
    fig.text(0.02, 0.14 / fig_h, a.credit, ha="left", va="center", color=MUTED)
    fig.savefig(fig_path, dpi=130)
    pdf.savefig(fig)
    plt.close(fig)


README = """viral_genome_tracks
===================
Made by viral_genome_tracks.py %(version)s (Katharina E. Hayer, co-created with Claude).

Whole-genome signal on each viral contig, one figure per target group:
the group's replicates, the replicates of its control antibody, and the genes.

<contig>.<group>.png          the figure
<contig>.tracks.pdf           all groups, one per page
<contig>.binned_signal.tsv    the plotted values (mean bigWig signal per bin) for every sample

Signal: %(norm)s.

How to read them
----------------
1. All rows of one figure share one y axis. Scales differ between figures; the
   top value is printed on the first row.
2. Compare each target row with the control antibody rows below it. Where the
   control follows the target along the genome, the signal reflects how much
   viral DNA is present or accessible, not where the antibody binds.
3. Viral DNA can be a large and variable share of a library. A difference in
   height between two conditions can come from a different amount of viral
   DNA; the tracks alone cannot separate that from a difference in binding.

This run
--------
%(summary)s
"""


def main():
    ap = argparse.ArgumentParser(description="Whole-genome signal tracks for viral contigs.")
    ap.add_argument("--bigwigs", nargs="*", default=[])
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--contigs", required=True, help="comma-separated viral contig names")
    ap.add_argument("--outdir", default="viral_genome_tracks")
    ap.add_argument("--bins", type=int, default=1200)
    ap.add_argument("--max-length", type=int, default=2000000, help="contigs longer than this are skipped")
    ap.add_argument("--norm-label", default="Signal as in the pipeline's bigWig files")
    ap.add_argument("--credit", default="co-created with Claude")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    summary = []

    def finish():
        with open(os.path.join(a.outdir, "README.txt"), "w") as fh:
            fh.write(README % dict(version=VERSION, norm=a.norm_label, summary="\n".join(summary) or "nothing drawn"))
        sys.stdout.write("\n".join(summary) + "\n")

    try:
        import numpy as np
        import pyBigWig
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError as err:
        summary.append("No tracks: %s" % err)
        return finish()

    groups, ctrl = read_design(a.samplesheet)
    samples = [s for g in groups.values() for s in g]
    bw = match_bigwigs([p for p in a.bigwigs if os.path.isfile(p)], samples)
    if not bw:
        summary.append("No tracks: no bigWig file name starts with a sample name.")
        return finish()
    wanted = [c.strip() for c in a.contigs.split(",") if c.strip()]
    handles = {s: pyBigWig.open(p) for s, p in bw.items()}
    chroms = next(iter(handles.values())).chroms()
    genes = read_genes(a.gtf, set(wanted))
    control_groups = set(ctrl.values())
    plt.rcParams.update({"font.family": pick_font(), "font.size": MIN_FONT, "pdf.fonttype": 42})

    for contig in wanted:
        length = chroms.get(contig)
        if length is None:
            summary.append("%s: not in the bigWig files, skipped" % contig)
            continue
        if length > a.max_length:
            summary.append("%s: %d bp is longer than --max-length, skipped" % (contig, length))
            continue
        nb = min(a.bins, length)
        values = {}
        for s, h in handles.items():
            v = h.stats(contig, 0, length, nBins=nb, type="mean") if contig in h.chroms() else [0] * nb
            values[s] = np.array([x if x is not None else 0.0 for x in v], dtype=float)
        with open(os.path.join(a.outdir, "%s.binned_signal.tsv" % safe(contig)), "w") as out:
            order = [s for s in samples if s in values]
            out.write("contig\tbin_start\tbin_end\t" + "\t".join(order) + "\n")
            edges = np.linspace(0, length, nb + 1)
            for i in range(nb):
                out.write("%s\t%d\t%d\t%s\n" % (contig, int(edges[i]), int(edges[i + 1]),
                                                "\t".join("%.4g" % values[s][i] for s in order)))
        if float(max(v.max() for v in values.values())) <= 0:
            summary.append("%s: no signal in any sample" % contig)
            continue
        n = 0
        with PdfPages(os.path.join(a.outdir, "%s.tracks.pdf" % safe(contig))) as pdf:
            for g, members in groups.items():
                if g in control_groups and g not in ctrl:
                    continue                                 # control antibodies are drawn under their targets
                lanes = [(s, TARGET_COLOUR) for s in members if s in values]
                lanes += [(s, CONTROL_COLOUR) for s in groups.get(ctrl.get(g, ""), []) if s in values]
                if not any(col == TARGET_COLOUR for _, col in lanes):
                    continue
                draw(os.path.join(a.outdir, "%s.%s.png" % (safe(contig), safe(g))), pdf, contig, length, g,
                     lanes, values, genes.get(contig, []), a, np, plt)
                n += 1
        summary.append("%s (%s bp): %d group figures, %d genes drawn" % (
            contig, "{:,}".format(length), n, len(genes.get(contig, []))))
    for h in handles.values():
        h.close()
    finish()


if __name__ == "__main__":
    main()
