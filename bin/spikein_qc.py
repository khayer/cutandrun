#!/usr/bin/env python3
# =============================================================================
# spikein_qc.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-12-02
#
# Quality control of the spike-in across all samples of a run. It reports and
# warns; it changes nothing.
#
# Why: spike-in normalisation rescales a whole library by ONE number, so an
# unreliable spike-in count moves every peak. Patel et al. 2024, "The Wild West
# of spike-in normalization" (Nat Biotechnol 42:1343), ask for (1) the spike-in
# to sample ratio to be checked in every sample and kept constant, (2) enough
# spike-in reads, (3) replicates that expose unexpected variation, and
# (4) stringent alignment (one merged genome, primary alignments, MAPQ > 10).
# CUT&RUN with a DNA spike-in has no input sample, so (1) is checked on the
# libraries themselves: replicates of one group should agree.
#
# Input : per-sample tables from SPIKEIN_COUNT (*.spikein_counts.tsv) and,
#         optionally, from NUCLEOSOME_SPIKEIN_COUNT (*.nucleosome_spikein.tsv).
# Output: <prefix>.samples.tsv   one row per sample
#         <prefix>.groups.tsv    spread within each group, with a flag
#         <prefix>.warnings.txt  one line per finding, or "none"
#         <prefix>.pdf / .png    figure (skipped if matplotlib is missing)
#
# Reading the numbers
#   spikein_per_1000_target   spike-in pairs per 1,000 target pairs. With the
#                             same spike-in amount and the same cell number, a
#                             lower value means more DNA came out of the reaction.
#   fold_range                largest / smallest of that value among the
#                             replicates of a group. A spike-in scale factor
#                             cannot resolve effects smaller than this.
#   scale_change_pct          how much a library's scale factor, relative to the
#                             other libraries, would move if the filtered count
#                             (MAPQ filter, pairs also aligned to the target
#                             removed) replaced the raw count the pipeline uses.
#
# Standard library plus matplotlib for the figure. ASCII only.
# =============================================================================
import argparse, math, re, sys

VERSION = "1.0.0"
INK, MUTED, GRID = "#1A1A1A", "#555555", "#DDDDDD"
C_TARGET, C_CONTROL = "#7A3E9D", "#2E8B57"      # validated pair on white
MIN_FONT = 12


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def read_counts(paths):
    rows = []
    for p in paths:
        with open(p) as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < len(hdr) or not f[0]:
                    continue
                d = dict(zip(hdr, f))
                for k in ("spikein_pairs", "spikein_pairs_mapq", "cross_mapped_pairs", "spikein_pairs_clean",
                          "target_pairs", "target_pairs_mapq", "min_mapq"):
                    d[k] = int(float(d.get(k, 0) or 0))
                rows.append(d)
    return rows


def read_nucleosome(paths):
    out, names = {}, []
    for p in paths:
        with open(p) as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 4 or not f[0]:
                    continue
                out.setdefault(f[0], {})[f[1]] = (int(float(f[2])), int(float(f[3])))
                if f[1] not in names:
                    names.append(f[1])
    return out, names


def gmean(v):
    v = [x for x in v if x > 0]
    return math.exp(sum(math.log(x) for x in v) / len(v)) if v else float("nan")


def fnum(x, fmt="%.3f"):
    return "NA" if x != x else fmt % x


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Lato", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


def main():
    ap = argparse.ArgumentParser(description="Spike-in quality control across the samples of a run.")
    ap.add_argument("--counts", nargs="+", required=True, help="*.spikein_counts.tsv")
    ap.add_argument("--nucleosome", nargs="*", default=[], help="*.nucleosome_spikein.tsv (optional)")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--max-fold", type=float, default=2.0, help="warn when replicates of a group differ by more than this [2.0]")
    ap.add_argument("--min-pairs", type=int, default=1000, help="warn when a sample has fewer spike-in pairs [1000]")
    ap.add_argument("--max-scale-change", type=float, default=5.0, help="warn when the filtered count would move a relative scale factor by more than this percent [5]")
    ap.add_argument("--normalisation-c", type=float, default=10000.0, help="constant of the pipeline scale factor [10000]")
    ap.add_argument("--title", default="Spike-in quality control")
    ap.add_argument("--credit", default="Katharina E. Hayer, co-created with Claude")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    rows = read_counts(a.counts)
    if not rows:
        die("no samples in --counts")
    nuc, nuc_names = read_nucleosome(a.nucleosome) if a.nucleosome else ({}, [])
    rows.sort(key=lambda d: (d["group"], d["sample"]))
    warnings = []

    nan = float("nan")
    for d in rows:
        raw, clean, tgt, tgtq = d["spikein_pairs"], d["spikein_pairs_clean"], d["target_pairs"], d["target_pairs_mapq"]
        d["per1000"] = 1000.0 * raw / tgt if tgt > 0 else nan
        d["per1000_clean"] = 1000.0 * clean / tgtq if tgtq > 0 else nan
        d["pct_lost"] = 100.0 * (raw - clean) / raw if raw > 0 else nan
        d["pct_cross"] = 100.0 * d["cross_mapped_pairs"] / raw if raw > 0 else nan
        d["sf_raw"] = a.normalisation_c / raw if raw > 0 else nan
        d["sf_clean"] = a.normalisation_c / clean if clean > 0 else nan
        if raw < a.min_pairs:
            warnings.append("%s: only %d spike-in pairs (fewer than %d); its scale factor is unreliable" % (d["sample"], raw, a.min_pairs))
    g_raw = gmean([d["sf_raw"] for d in rows if d["sf_raw"] == d["sf_raw"]])
    g_clean = gmean([d["sf_clean"] for d in rows if d["sf_clean"] == d["sf_clean"]])
    for d in rows:
        if d["sf_raw"] == d["sf_raw"] and d["sf_clean"] == d["sf_clean"] and g_raw > 0 and g_clean > 0:
            d["scale_change_pct"] = 100.0 * ((d["sf_clean"] / g_clean) / (d["sf_raw"] / g_raw) - 1.0)
        else:
            d["scale_change_pct"] = nan
        if d["scale_change_pct"] == d["scale_change_pct"] and abs(d["scale_change_pct"]) > a.max_scale_change:
            warnings.append("%s: the filtered spike-in count would move its relative scale factor by %+.1f%% "
                            "(%.1f%% of spike-in pairs fail the filter, %.2f%% also align to the target)"
                            % (d["sample"], d["scale_change_pct"], d["pct_lost"], d["pct_cross"]))

    # ---- samples table
    with open(a.out_prefix + ".samples.tsv", "w") as out:
        hdr = ["sample", "group", "role", "target_pairs", "spikein_pairs", "spikein_pairs_mapq", "cross_mapped_pairs",
               "spikein_pairs_clean", "pct_spikein_failing_filter", "pct_cross_mapped", "spikein_per_1000_target",
               "spikein_clean_per_1000_target", "scale_factor_raw", "scale_factor_clean", "scale_change_pct"]
        for nm in nuc_names:
            hdr += ["nucleosome_%s_reads" % nm, "nucleosome_%s_per_spikein_pair" % nm]
        out.write("\t".join(hdr) + "\n")
        for d in rows:
            f = [d["sample"], d["group"], d["role"], str(d["target_pairs"]), str(d["spikein_pairs"]), str(d["spikein_pairs_mapq"]),
                 str(d["cross_mapped_pairs"]), str(d["spikein_pairs_clean"]), fnum(d["pct_lost"], "%.2f"), fnum(d["pct_cross"], "%.3f"),
                 fnum(d["per1000"]), fnum(d["per1000_clean"]), fnum(d["sf_raw"], "%.5f"), fnum(d["sf_clean"], "%.5f"),
                 fnum(d["scale_change_pct"], "%.2f")]
            for nm in nuc_names:
                r = nuc.get(d["sample"], {}).get(nm)
                if r is None:
                    f += ["NA", "NA"]
                else:
                    f += [str(r[0]), fnum(float(r[0]) / d["spikein_pairs"] if d["spikein_pairs"] > 0 else nan, "%.4f")]
            out.write("\t".join(f) + "\n")

    # ---- groups table
    groups = {}
    for d in rows:
        groups.setdefault(d["group"], []).append(d)
    flagged = set()
    with open(a.out_prefix + ".groups.tsv", "w") as out:
        out.write("\t".join(["group", "role", "replicates", "spikein_per_1000_target_min", "spikein_per_1000_target_max",
                             "fold_range", "fold_range_clean", "geometric_mean", "flag"]) + "\n")
        for g in sorted(groups):
            ds = groups[g]
            v = [d["per1000"] for d in ds if d["per1000"] == d["per1000"] and d["per1000"] > 0]
            vc = [d["per1000_clean"] for d in ds if d["per1000_clean"] == d["per1000_clean"] and d["per1000_clean"] > 0]
            fold = max(v) / min(v) if len(v) > 1 else nan
            foldc = max(vc) / min(vc) if len(vc) > 1 else nan
            if len(ds) < 2:
                flag = "single replicate, spread unknown"
                warnings.append("%s: single replicate; the spread of its spike-in ratio cannot be judged" % g)
            elif fold == fold and fold > a.max_fold:
                flag = "CHECK: replicates differ %.2f-fold" % fold
                flagged.add(g)
                warnings.append("%s: spike-in to target ratio differs %.2f-fold between replicates (limit %.1f). "
                                "A spike-in scale factor cannot resolve effects smaller than this for this group."
                                % (g, fold, a.max_fold))
            else:
                flag = "ok"
            out.write("\t".join([g, ds[0]["role"], str(len(ds)), fnum(min(v) if v else nan), fnum(max(v) if v else nan),
                                 fnum(fold, "%.2f"), fnum(foldc, "%.2f"), fnum(gmean(v)), flag]) + "\n")

    with open(a.out_prefix + ".warnings.txt", "w") as out:
        out.write("spikein_qc.py %s   max-fold %.1f   min MAPQ %s\n" % (VERSION, a.max_fold, rows[0]["min_mapq"]))
        out.write("\n".join(warnings) + "\n" if warnings else "none\n")
    for w in warnings:
        sys.stderr.write("WARNING: " + w + "\n")

    # ---- figure
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
    except Exception as e:                                   # tables are the product; the figure is optional
        sys.stderr.write("figure skipped (matplotlib not available: %s)\n" % e)
        print("wrote %s.{samples,groups}.tsv and .warnings.txt (%d samples, %d warnings)" % (a.out_prefix, len(rows), len(warnings)))
        return
    plt.rcParams["font.family"] = pick_font()
    plt.rcParams["font.size"] = MIN_FONT
    plt.rcParams["pdf.fonttype"] = 42
    ypos, y, prev = [], 0.0, None
    for d in rows:
        if prev is not None and d["group"] != prev:
            y += 0.6
        ypos.append(y)
        y += 1.0
        prev = d["group"]
    labels = [d["sample"] + (" *" if d["group"] in flagged else "") for d in rows]
    lab_w = 0.105 * max(len(s) for s in labels) + 0.3
    fig_w = lab_w + 5.2 * 2 + 0.6
    fig_h = 1.7 + 0.42 * (ypos[-1] + 1) + 1.2
    fig, axes = plt.subplots(1, 2, figsize=(fig_w, fig_h), sharey=True)
    cols = [C_CONTROL if d["role"] == "control" else C_TARGET for d in rows]
    panels = [([0.0 if d["per1000"] != d["per1000"] else d["per1000"] for d in rows], "Spike-in pairs per 1,000 target pairs", "%.1f"),
              ([0.0 if d["pct_lost"] != d["pct_lost"] else d["pct_lost"] for d in rows], "Spike-in pairs failing the filter (%)", "%.1f")]
    for ax, (vals, xlabel, fmt) in zip(axes, panels):
        ax.barh(ypos, vals, height=0.72, color=cols, edgecolor="white", linewidth=1)
        vmax = max(vals) if max(vals) > 0 else 1.0
        for yy, v in zip(ypos, vals):
            ax.text(v + 0.015 * vmax, yy, fmt % v, va="center", ha="left", fontsize=MIN_FONT, color=INK)
        ax.set_xlim(0, vmax * 1.17)
        ax.set_xlabel(xlabel, fontsize=MIN_FONT, color=INK)
        ax.xaxis.grid(True, color=GRID, linewidth=1)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(MUTED)
        ax.tick_params(axis="x", labelsize=MIN_FONT, colors=MUTED, length=3)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels(labels, fontsize=MIN_FONT, color=INK)
    axes[0].invert_yaxis()
    fig.subplots_adjust(left=lab_w / fig_w, right=1 - 0.35 / fig_w, top=1 - 1.25 / fig_h, bottom=1.35 / fig_h, wspace=0.12)
    fig.text(0.02, 1 - 0.22 / fig_h, a.title, ha="left", va="top", fontsize=MIN_FONT + 4, fontweight="bold", color=INK)
    fig.text(0.02, 1 - 0.58 / fig_h,
             "Left: lower means more sample DNA per spike-in. Right: pairs below MAPQ %s or also aligned to the target."
             % rows[0]["min_mapq"], ha="left", va="top", fontsize=MIN_FONT, color=MUTED)
    fig.legend([Patch(facecolor=C_TARGET), Patch(facecolor=C_CONTROL)], ["target", "control"],
               loc="lower right", bbox_to_anchor=(1 - 0.3 / fig_w, 0.1 / fig_h), ncol=2, frameon=False,
               fontsize=MIN_FONT, labelcolor=INK)
    foot = ("* replicates of this group differ more than %.1f-fold.   " % a.max_fold) if flagged else ""
    fig.text(0.02, 0.45 / fig_h, foot + "%d warning(s), see %s.warnings.txt" % (len(warnings), re.sub(r"^.*/", "", a.out_prefix)),
             ha="left", va="bottom", fontsize=MIN_FONT, color=MUTED)
    if a.credit:
        fig.text(0.02, 0.12 / fig_h, a.credit, ha="left", va="bottom", fontsize=MIN_FONT, color=MUTED)
    fig.savefig(a.out_prefix + ".png", dpi=200)
    fig.savefig(a.out_prefix + ".pdf")
    print("wrote %s.{samples,groups}.tsv, .warnings.txt, .pdf, .png (%d samples, %d warnings)" % (a.out_prefix, len(rows), len(warnings)))


if __name__ == "__main__":
    main()
