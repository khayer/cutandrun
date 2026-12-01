#!/usr/bin/env python3
# =============================================================================
# plot_repeat_enrichment.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-12-01
#
# One figure over all peak sets from the *.repeat_enrichment.tsv files that
# repeat_overlap.py writes: repeat classes and families as rows, peak sets as
# columns, each cell the target/background ratio.
#
# Colour is the log2 ratio on a diverging scale with a neutral midpoint
# (green = more than background, purple = less), clipped at 2-fold either way.
# The ratio itself is printed in every cell, so the figure never depends on
# colour alone. p and q values are deliberately NOT drawn: with tens of
# thousands of peaks a 1.05-fold difference is "significant" and marking it
# would point the eye at the wrong cells.
#
# Also writes the combined long table the figure is drawn from.
#
# Needs matplotlib only (no pandas).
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
from matplotlib.colors import LinearSegmentedColormap, Normalize

VERSION = "1.0.0"

MIN_FONT = 12                 # house rule: nothing smaller than 12 pt
PURPLE = "#9B6FB5"            # less than background
NEUTRAL = "#EFEFEF"           # no difference
GREEN = "#58A866"             # more than background
INK = "#1A1A1A"
MUTED = "#555555"
NA_FILL = "#FFFFFF"


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def set_name(path):
    base = os.path.basename(path)
    return re.sub(r"\.repeat_enrichment\.tsv$", "", base)


def to_float(text):
    if text in ("NA", "", "nan"):
        return float("nan")
    if text == "inf":
        return float("inf")
    return float(text)


def read_table(path):
    rows = []
    with open(path) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            rows.append({
                "level": rec["level"],
                "repeat": rec["repeat"],
                "n_target": int(rec["n_target"]),
                "pct_target": float(rec["pct_target"]),
                "n_background": rec["n_background"],
                "pct_background": to_float(rec["pct_background"]),
                "ratio": to_float(rec["ratio"]),
                "p_enrich": rec["p_enrich"],
                "q_enrich": rec["q_enrich"],
                "removed": rec["removed"],
            })
    return rows


def n_targets(tsv_path, rows):
    """(N, exact). Exact from the sibling .repeat_overlap.log when it is there,
    otherwise estimated from the best-populated row."""
    log = re.sub(r"\.repeat_enrichment\.tsv$", ".repeat_overlap.log", tsv_path)
    if os.path.exists(log):
        with open(log) as fh:
            for line in fh:
                key, _, val = line.partition(":")
                if key.strip() == "target windows":
                    try:
                        return int(val.strip()), True
                    except ValueError:
                        break
    best = max(rows, key=lambda r: r["n_target"]) if rows else None
    if best is None or best["pct_target"] <= 0:
        return 0, False
    return int(round(100.0 * best["n_target"] / best["pct_target"])), False


def median(values):
    vals = sorted(v for v in values if v == v)
    if not vals:
        return float("nan")
    mid = len(vals) // 2
    return vals[mid] if len(vals) % 2 else 0.5 * (vals[mid - 1] + vals[mid])


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Arial", "Liberation Sans", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tables", nargs="+", help="*.repeat_enrichment.tsv, one per peak set")
    ap.add_argument("--out-prefix", default="repeat_enrichment")
    ap.add_argument("--levels", default="class,family",
                    help="comma list of class, family, name")
    ap.add_argument("--min-pct", type=float, default=0.5,
                    help="keep a repeat if it reaches this percent of windows in the "
                         "background or in any peak set")
    ap.add_argument("--match", default=None,
                    help="regular expression; keep only repeats whose label matches, "
                         "e.g. '^(LINE|SINE)'")
    ap.add_argument("--max-fold", type=float, default=2.0,
                    help="colour scale is clipped at this fold change either way")
    ap.add_argument("--title", default="Repeat content of peak sets against the HOMER background")
    ap.add_argument("--credit", default="",
                    help="optional line printed under the figure")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    levels = [x.strip() for x in a.levels.split(",") if x.strip()]
    for lv in levels:
        if lv not in ("class", "family", "name"):
            die("unknown level %r" % lv)
    if a.max_fold <= 1:
        die("--max-fold must be above 1")
    rx = re.compile(a.match) if a.match else None

    # ---- read ------------------------------------------------------------------
    sets = []
    data = {}
    counts = {}
    for path in a.tables:
        name = set_name(path)
        if name in data:
            die("two tables for the peak set %r" % name)
        rows = read_table(path)
        if not rows:
            sys.stderr.write("WARNING: %s has no rows, skipped\n" % path)
            continue
        sets.append(name)
        data[name] = {(r["level"], r["repeat"]): r for r in rows}
        counts[name] = n_targets(path, rows)
    if not sets:
        die("no usable tables")
    # merged_peaks last, everything else alphabetical
    sets.sort(key=lambda s: (s == "merged_peaks", s))

    has_bg = any(r["pct_background"] == r["pct_background"]
                 for s in sets for r in data[s].values())
    if not has_bg:
        # Not an error: in HOMER genomic background mode there is no background
        # file, so there is no ratio. Say so and leave without a figure.
        sys.stderr.write("NOTE: none of the tables has a background column (HOMER genomic "
                         "background mode); there is no ratio to plot. No figure written.\n")
        return

    # ---- combined long table -----------------------------------------------------
    with open(a.out_prefix + ".all_sets.tsv", "w") as out:
        out.write("peak_set\tlevel\trepeat\tn_target\tpct_target\tn_background\t"
                  "pct_background\tratio\tp_enrich\tq_enrich\tremoved\n")
        for s in sets:
            for (lv, lab), r in sorted(data[s].items()):
                ratio = r["ratio"]
                out.write("%s\t%s\t%s\t%d\t%.3f\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                    s, lv, lab, r["n_target"], r["pct_target"], r["n_background"],
                    "NA" if r["pct_background"] != r["pct_background"] else "%.3f" % r["pct_background"],
                    "NA" if ratio != ratio else ("inf" if ratio == float("inf") else "%.3f" % ratio),
                    r["p_enrich"], r["q_enrich"], r["removed"]))

    # ---- choose rows -------------------------------------------------------------
    row_keys = []
    for lv in levels:
        labs = set(lab for s in sets for (l, lab) in data[s] if l == lv)
        keep = []
        for lab in labs:
            if rx and not rx.search(lab):
                continue
            bg = median([data[s][(lv, lab)]["pct_background"] for s in sets if (lv, lab) in data[s]])
            top = max(data[s][(lv, lab)]["pct_target"] for s in sets if (lv, lab) in data[s])
            if (bg == bg and bg >= a.min_pct) or top >= a.min_pct:
                keep.append((lab, bg))
        keep.sort(key=lambda x: (-(x[1] if x[1] == x[1] else -1), x[0]))
        row_keys.append((lv, keep))
    n_rows = sum(len(k) for _, k in row_keys)
    if n_rows == 0:
        die("no repeat passed --min-pct %g%s" % (a.min_pct, " and --match" if rx else ""))

    # ---- figure ------------------------------------------------------------------
    plt.rcParams["font.family"] = pick_font()
    plt.rcParams["font.size"] = MIN_FONT
    plt.rcParams["pdf.fonttype"] = 42

    n_cols = len(sets)
    cell_w, cell_h = 1.25, 0.52
    gap = 0.45                              # blank band between levels, in rows
    n_gaps = sum(1 for _, k in row_keys if k) - 1
    left, right, top_in, bottom = 2.6, 2.3, 2.5, 1.9
    # never narrower than the title, subtitle and footnote need
    fig_w = max(11.5, left + n_cols * cell_w + right)
    grid_h = (n_rows + n_gaps * gap) * cell_h
    fig_h = top_in + grid_h + bottom
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([left / fig_w, bottom / fig_h, n_cols * cell_w / fig_w, grid_h / fig_h])

    cmap = LinearSegmentedColormap.from_list("prg", [PURPLE, NEUTRAL, GREEN])
    lim = math.log2(a.max_fold)
    norm = Normalize(vmin=-lim, vmax=lim)

    y = 0.0
    yticks, ylabels, removed_any = [], [], False
    level_title = {"class": "Class", "family": "Family", "name": "Name"}
    for lv, keep in row_keys:
        if not keep:
            continue
        ax.text(-0.06, y - 0.08, level_title[lv], ha="right", va="bottom",
                transform=ax.get_yaxis_transform(), fontsize=MIN_FONT, color=MUTED,
                fontweight="bold")
        for lab, bg in keep:
            removed = any(data[s].get((lv, lab), {}).get("removed") == "yes" for s in sets)
            removed_any = removed_any or removed
            for j, s in enumerate(sets):
                r = data[s].get((lv, lab))
                ratio = r["ratio"] if r else float("nan")
                if ratio != ratio:
                    fill, text = NA_FILL, "NA"
                elif ratio == float("inf"):
                    fill, text = cmap(1.0), "inf"
                elif ratio <= 0:
                    fill, text = cmap(0.0), "0"
                else:
                    fill, text = cmap(norm(math.log2(ratio))), "%.2f" % ratio
                # 2 px surface gap between cells comes from the white edge
                ax.add_patch(plt.Rectangle((j, y), 1, 1, facecolor=fill,
                                           edgecolor="white", linewidth=2))
                ax.text(j + 0.5, y + 0.5, text, ha="center", va="center",
                        fontsize=MIN_FONT, color=INK if text != "NA" else MUTED)
            ax.text(n_cols + 0.15, y + 0.5,
                    "NA" if bg != bg else "%.1f%%" % bg,
                    ha="left", va="center", fontsize=MIN_FONT, color=MUTED)
            yticks.append(y + 0.5)
            ylabels.append(lab + (" *" if removed else ""))
            y += 1.0
        y += gap
    total_h = y - gap

    ax.set_xlim(0, n_cols)
    ax.set_ylim(total_h, 0)
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=MIN_FONT, color=INK)
    ax.set_xticks([j + 0.5 for j in range(n_cols)])
    xl = []
    for s in sets:
        n, exact = counts[s]
        xl.append("%s\nn %s %s" % (s, "=" if exact else "about", format(n, ",")))
    ax.xaxis.tick_top()
    ax.set_xticklabels(xl, rotation=45, ha="left", va="bottom", fontsize=MIN_FONT, color=INK)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.text(n_cols + 0.15, -0.25, "in background", ha="left", va="bottom",
            fontsize=MIN_FONT, color=MUTED)

    fig.text(0.02, 1 - 0.30 / fig_h, a.title, ha="left", va="top",
             fontsize=MIN_FONT + 4, fontweight="bold", color=INK)
    fig.text(0.02, 1 - 0.68 / fig_h,
             "Each cell: percent of peak windows overlapping the repeat, divided by the "
             "same percent in the background",
             ha="left", va="top", fontsize=MIN_FONT, color=MUTED)

    # colour bar, bottom left, ticks in fold change
    cax = fig.add_axes([left / fig_w, 1.20 / fig_h, min(3.4, n_cols * cell_w) / fig_w, 0.20 / fig_h])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="both")
    # ticks at round fold changes, mirrored: 0.5, 0.67, 1, 1.5, 2 for max-fold 2
    mid = 1.0 + (a.max_fold - 1.0) / 2.0
    folds = [1.0 / a.max_fold, 1.0 / mid, 1.0, mid, a.max_fold]
    cb.set_ticks([math.log2(f) for f in folds])
    cb.set_ticklabels([("%.2f" % f).rstrip("0").rstrip(".") for f in folds])
    cb.ax.tick_params(labelsize=MIN_FONT, length=3)
    cb.outline.set_visible(False)
    cb.set_label("ratio to background (purple = less, green = more)",
                 fontsize=MIN_FONT, color=INK)

    notes = []
    if removed_any:
        notes.append("* removed from peaks and background before the HOMER rerun")
    if a.credit:
        notes.append(a.credit)
    if notes:
        # own line under the colour bar label, so the two can never collide
        fig.text(0.02, 0.18 / fig_h, "    ".join(notes), ha="left", va="bottom",
                 fontsize=MIN_FONT, color=MUTED)

    fig.savefig(a.out_prefix + ".heatmap.pdf")
    fig.savefig(a.out_prefix + ".heatmap.png", dpi=200)
    sys.stderr.write("wrote %s.heatmap.pdf, .png and %s.all_sets.tsv (%d repeats x %d peak sets)\n"
                     % (a.out_prefix, a.out_prefix, n_rows, n_cols))


if __name__ == "__main__":
    main()
