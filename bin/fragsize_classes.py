#!/usr/bin/env python3
# =============================================================================
# fragsize_classes.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.1
# Date:    2026-12-18
#
# Fragment-size CLASSES per genome, and how much of each class a library
# carries on the virus relative to its own control.
#
# Reads the per-sample tables FRAGSIZE_BY_GENOME_COUNT already writes, so it
# costs no second pass over the BAMs.
#
# Two numbers, and the difference between them matters:
#
#   composition   what share of a genome's fragments fall in a size class,
#                 within one library. Digestion, size selection and batch all
#                 move this between libraries, so compare host with virus
#                 INSIDE a library before comparing libraries with each other.
#
#   index         (viral fragments of the class / host fragments) in the
#                 target, over the same ratio in its paired control. Reported
#                 twice: idx_total divides by ALL host fragments, idx_sameclass
#                 by host fragments of the same class. They can disagree, and
#                 when they do it is the host denominator that moved, not the
#                 viral numerator - in one of this lab's runs idx_sameclass read
#                 1.28-1.61 at 1-120 bp while idx_total read 0.88-0.98 for the
#                 same libraries, because the control's host fragments were
#                 short and the target's were not. Read idx_total first.
#
# The null is control against control: every pair of replicates within one
# control group, through the same formula. An index is only readable against
# that spread, and with two control pairs the spread is poorly estimated - the
# figure says so.
#
# Output (in --outdir)
#   fragsize_classes.composition.tsv   per sample, genome and class
#   fragsize_classes.index.tsv         per target biological replicate, plus null rows
#   fragsize_classes.png / .pdf        composition and index, with the null band
#   README.txt
#
# Needs matplotlib.
# =============================================================================

import argparse
import csv
import os
import re
import sys

VERSION = "1.0.1"
MIN_FONT = 12
INK = "#1A1A1A"
MUTED = "#555555"
GREY = "#8A8A8A"
PALETTE = ["#7A3E9D", "#2E8B57", "#1F6FB4", "#C25E00", "#9B1B5A", "#4A7A1F"]


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def parse_classes(text):
    out = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        m = re.fullmatch(r"(\d+)\s*-\s*(\d+)", part)
        if not m:
            die("class %r is not in the form low-high" % part)
        lo, hi = int(m.group(1)), int(m.group(2))
        if lo > hi:
            die("class %r has low above high" % part)
        out.append((lo, hi))
    if not out:
        die("no size class given")
    ordered = sorted(out)
    if any(current[0] <= previous[1] for previous, current in zip(ordered, ordered[1:])):
        die("size classes overlap")
    return out


def class_of(length, classes):
    for lo, hi in classes:
        if lo <= length <= hi:
            return (lo, hi)
    return None


def label(cl):
    return "%d-%d" % cl


def read_lenhist(paths, classes, keep_dups):
    """-> counts[(sample, genome, class)] = n, plus meta per sample."""
    counts, meta, genomes = {}, {}, set()
    for path in paths:
        with open(path) as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for rec in rd:
                try:
                    length = int(rec["length"])
                    nd = int(rec["n_nondup"])
                    dup = int(rec.get("n_dup") or 0)
                except (KeyError, TypeError, ValueError):
                    continue
                n = nd + dup if keep_dups else nd
                if n <= 0:
                    continue
                s, g = rec["sample"], rec["genome"]
                meta[s] = (rec.get("group") or "", rec.get("role") or "")
                genomes.add(g)
                cl = class_of(length, classes)
                if cl:
                    counts[(s, g, cl)] = counts.get((s, g, cl), 0) + n
                counts[(s, g, "all")] = counts.get((s, g, "all"), 0) + n
    return counts, meta, genomes


def read_control_map(path):
    """samplesheet -> control group per group."""
    ctrl_of_group = {}
    with open(path, newline="") as fh:
        text = fh.read().replace("\r", "")
    rd = csv.DictReader(text.splitlines())
    names = {k.strip().lower(): k for k in (rd.fieldnames or [])}
    if "group" not in names:
        die("%s has no group column" % path)
    for rec in rd:
        g = (rec[names["group"]] or "").strip()
        if not g:
            continue
        c = (rec.get(names.get("control", ""), "") or "").strip()
        if c:
            ctrl_of_group[g] = c
    return ctrl_of_group


def replicate_of(sample):
    m = re.search(r"_R(\d+)(?:_T\d+)?$", sample)
    return int(m.group(1)) if m else 1


def by_replicate(samples):
    out = {}
    for sample in samples:
        out.setdefault(replicate_of(sample), []).append(sample)
    return {rep: sorted(members) for rep, members in out.items()}


def ratio(num, den):
    return (num / float(den)) if den else None


def count_for(counts, samples, genome, size_class):
    return sum(counts.get((sample, genome, size_class), 0) for sample in samples)


def index_pair(counts, t, c, genome, cl, host):
    """(viral class / host) in t over the same in c, for both denominators.

    t and c may each be a list of technical libraries from one biological
    replicate.
    """
    t = [t] if isinstance(t, str) else t
    c = [c] if isinstance(c, str) else c
    out = {}
    for key, hk in (("idx_total", "all"), ("idx_sameclass", cl)):
        a = ratio(count_for(counts, t, genome, cl), count_for(counts, t, host, hk))
        b = ratio(count_for(counts, c, genome, cl), count_for(counts, c, host, hk))
        out[key] = ratio(a, b) if (a is not None and b) else None
    return out


def draw(path, comp, idx, classes, genomes, host, groups, a):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.stderr.write("NOTE: matplotlib missing, no figure\n")
        return False
    viral = [g for g in genomes if g != host]
    ncol = 1 + len(viral)
    xs = list(range(len(classes)))
    labels = [label(c) for c in classes]
    colour = {}
    for i, g in enumerate(sorted(groups)):
        colour[g] = GREY if groups[g] == "control" else PALETTE[i % len(PALETTE)]

    nrow = 2 if viral else 1
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.9 * ncol + 1.2, 3.5 * nrow + 1.5),
                             squeeze=False)
    # ---- row 1: composition inside each library ----
    for j, genome in enumerate([host] + viral):
        ax = axes[0][j]
        for s, g, role in sorted(comp.keys()):
            vals = [comp[(s, g, role)].get((genome, c)) for c in classes]
            if any(v is None for v in vals):
                continue
            ax.plot(xs, vals, marker="o", markersize=5, linewidth=1.6,
                    color=colour.get(g, GREY), alpha=0.9 if role != "control" else 0.75,
                    linestyle="-" if role != "control" else "--")
        ax.set_title("%s" % genome, loc="left", fontsize=MIN_FONT, color=INK)
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, fontsize=MIN_FONT, color=INK)
        ax.tick_params(labelsize=MIN_FONT, colors=INK)
        ax.set_ylim(0, 100)
        if j == 0:
            ax.set_ylabel("Percent of that genome's\nfragments", fontsize=MIN_FONT, color=INK)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    # ---- row 2: index against the paired control ----
    if viral:
        axes[1][0].axis("off")
        handles = []
        for g in sorted(groups):
            handles.append(plt.Line2D([0], [0], color=colour[g], linewidth=2.4,
                                      linestyle="--" if groups[g] == "control" else "-",
                                      label=g))
        axes[1][0].legend(handles=handles, loc="upper left", fontsize=MIN_FONT,
                          frameon=False, title="Groups (dashed = control)",
                          title_fontsize=MIN_FONT)
        for j, genome in enumerate(viral):
            ax = axes[1][j + 1]
            nulls = [r for r in idx if r["class_of_row"] == "null" and r["genome"] == genome]
            for i, c in enumerate(classes):
                vals = [r[a.index_key] for r in nulls
                        if r["size_class"] == label(c) and r[a.index_key] is not None]
                if not vals:
                    continue
                lo, hi = min(vals), max(vals)
                if hi - lo > 1e-9:
                    ax.fill_between([i - 0.42, i + 0.42], lo, hi,
                                    color=GREY, alpha=0.22, linewidth=0)
                else:
                    # one null pair only: a band of zero height would be invisible,
                    # and the single value is exactly what the reader must not
                    # mistake for a range.
                    ax.plot([i - 0.42, i + 0.42], [lo, lo], color=GREY,
                            linewidth=2.0, alpha=0.75, solid_capstyle="butt")
            ax.axhline(1.0, color=GREY, linewidth=1.0, linestyle=":")
            for r in idx:
                if r["class_of_row"] == "null" or r["genome"] != genome:
                    continue
                v = r[a.index_key]
                if v is None:
                    continue
                i = labels.index(r["size_class"])
                ax.plot([i], [v], marker="o", markersize=7, color=colour.get(r["group"], GREY),
                        alpha=0.85, linestyle="none")
            ax.set_xticks(xs)
            ax.set_xticklabels(labels, fontsize=MIN_FONT, color=INK)
            ax.set_xlim(-0.6, len(classes) - 0.4)
            ax.tick_params(labelsize=MIN_FONT, colors=INK)
            ax.set_title("%s, level against the paired control" % genome, loc="left",
                         fontsize=MIN_FONT, color=INK)
            ax.set_xlabel("Fragment size class (bp)", fontsize=MIN_FONT, color=INK)
            if j == 0:
                ax.set_ylabel("%s\n(1 = same as its control)" % a.index_key,
                              fontsize=MIN_FONT, color=INK)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
    fig.text(0.008, 1 - 0.30 / (3.5 * nrow + 1.5), a.title, ha="left", va="center",
             fontsize=MIN_FONT + 3, color=INK)
    H = 3.5 * nrow + 1.5
    foot1 = "Grey: control against control, the spread an antibody has to clear."
    foot2 = ("Shares inside one library are comparable; heights between libraries are not. "
             + a.credit)
    fig.text(0.008, 0.46 / H, foot1, fontsize=MIN_FONT, color=MUTED, va="center")
    fig.text(0.008, 0.20 / H, foot2, fontsize=MIN_FONT, color=MUTED, va="center")
    fig.subplots_adjust(left=0.10, right=0.975, top=1 - 0.78 / H,
                        bottom=0.86 / H, hspace=0.46, wspace=0.30)
    fig.savefig(path, dpi=170)
    fig.savefig(path.replace(".png", ".pdf"))
    plt.close(fig)
    return True


def write_readme(a, notes, host, viral, drawn, fig_attempted=True):
    with open(os.path.join(a.outdir, "README.txt"), "w") as fh:
        fh.write("Fragment size by class\nfragsize_classes.py %s, %s\n\n" % (VERSION, a.credit))
        fh.write("Classes (bp): %s. Duplicates: %s.\n" % (a.classes, a.dups))
        fh.write("Host genome: %s. Viral: %s.\n\n" % (host, ", ".join(viral) or "none"))
        fh.write("composition.tsv  what share of a genome's fragments fall in each class, within one\n"
                 "                 library. Compare host with virus INSIDE a library first; digestion\n"
                 "                 and size selection move these between libraries.\n")
        fh.write("index.tsv        (viral fragments of the class / host fragments) in a target over the\n"
                 "                 same ratio in its paired control. idx_total divides by all host\n"
                 "                 fragments, idx_sameclass by host fragments of the same class. When\n"
                 "                 the two disagree it is the host denominator that moved. Read\n"
                 "                 idx_total first.\n")
        fh.write("                 class_of_row = null is control against control: the spread an\n"
                 "                 antibody has to clear before it can be called high or low.\n\n")
        if fig_attempted and not drawn and viral:
            fh.write("NOTE: no figure (matplotlib missing).\n")
        for n in notes:
            fh.write("NOTE: %s\n" % n)


def main():
    ap = argparse.ArgumentParser(description="Fragment-size classes per genome, and the level against the paired control.")
    ap.add_argument("--lenhist", nargs="+", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--classes", default="1-120,121-270,271-700")
    ap.add_argument("--host-label", default="host",
                    help="the genome column value for the host; FRAGSIZE_BY_GENOME_COUNT writes 'host'")
    ap.add_argument("--dups", choices=["remove", "keep"], default="remove")
    ap.add_argument("--index-key", choices=["idx_total", "idx_sameclass"], default="idx_total")
    ap.add_argument("--min-fragments", type=int, default=200,
                    help="a sample with fewer fragments on a genome is left out for that genome")
    ap.add_argument("--title", default="Fragment size by class, host and virus")
    ap.add_argument("--credit", default="co-created with Claude")
    ap.add_argument("--out-prefix", default="fragsize_classes")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    classes = parse_classes(a.classes)
    counts, meta, genomes = read_lenhist(a.lenhist, classes, a.dups == "keep")
    if not counts:
        die("no usable rows in the lenhist tables")
    host = a.host_label
    if host not in genomes and "host" in genomes:
        # FRAGSIZE_BY_GENOME_COUNT writes the literal 'host' in the genome column.
        notes_early = ["Asked for host genome %r, which is not in the tables; used 'host'." % host]
        host = "host"
    else:
        notes_early = []
    ctrl_of_group = read_control_map(a.samplesheet)

    notes = list(notes_early)
    # ---- composition -------------------------------------------------------
    comp, rows = {}, []
    for s in sorted(meta):
        g, role = meta[s]
        comp[(s, g, role)] = {}
        for genome in sorted(genomes):
            total = counts.get((s, genome, "all"), 0)
            if total < a.min_fragments:
                continue
            for c in classes:
                n = counts.get((s, genome, c), 0)
                pct = 100.0 * n / total
                comp[(s, g, role)][(genome, c)] = pct
                rows.append({"sample": s, "group": g, "role": role, "genome": genome,
                             "size_class": label(c), "fragments": n,
                             "fragments_on_genome": total, "pct_of_genome": "%.2f" % pct})
    with open(os.path.join(a.outdir, a.out_prefix + ".composition.tsv"), "w") as fh:
        cols = ["sample", "group", "role", "genome", "size_class", "fragments",
                "fragments_on_genome", "pct_of_genome"]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # ---- index against the paired control ----------------------------------
    # The composition table needs no host genome, so a missing one costs the
    # index and nothing else. This step must not stop a run that has already
    # done the expensive work.
    if host not in genomes:
        notes.append("No host genome in the tables (saw %s), so no index was computed; the "
                     "composition table does not need one." % ", ".join(sorted(genomes)))
        write_readme(a, notes, host, sorted(genomes), drawn=False, fig_attempted=False)
        sys.stderr.write("NOTE: no host genome in the tables; wrote the composition table only\n")
        return

    by_group = {}
    for s, (g, role) in meta.items():
        by_group.setdefault(g, []).append(s)
    for g in by_group:
        by_group[g].sort(key=replicate_of)
    groups = {g: ("control" if all(meta[s][1] == "control" for s in by_group[g]) else "target")
              for g in by_group}
    reps_by_group = {g: by_replicate(members) for g, members in by_group.items()}
    viral = [g for g in sorted(genomes) if g != host]

    idx = []
    for g in sorted(by_group):
        if groups[g] == "control":
            continue
        cg = ctrl_of_group.get(g)
        if not cg or cg not in by_group:
            notes.append("%s has no control group in the run, so no index was computed for it." % g)
            continue
        creps = reps_by_group[cg]
        crep_ids = sorted(creps)
        for r, target_libraries in sorted(reps_by_group[g].items()):
            cr = r if r in creps else crep_ids[(r - 1) % len(crep_ids)]
            control_libraries = creps[cr]
            for genome in viral:
                if (count_for(counts, target_libraries, genome, "all") < a.min_fragments
                        or count_for(counts, control_libraries, genome, "all") < a.min_fragments):
                    notes.append("%s_R%d vs %s_R%d: index omitted for %s because a biological replicate "
                                 "has fewer than %d fragments." % (g, r, cg, cr, genome, a.min_fragments))
                    continue
                for cl in classes:
                    vals = index_pair(counts, target_libraries, control_libraries, genome, cl, host)
                    idx.append({"class_of_row": "target", "sample": "%s_R%d" % (g, r), "group": g,
                                "sample_libraries": ",".join(target_libraries),
                                "control_sample": "%s_R%d" % (cg, cr),
                                "control_libraries": ",".join(control_libraries),
                                "genome": genome, "size_class": label(cl),
                                **vals})
    for cg in sorted(by_group):
        if groups[cg] != "control":
            continue
        creps = reps_by_group[cg]
        rep_ids = sorted(creps)
        for i, first in enumerate(rep_ids):
            for second in rep_ids[i + 1:]:
                for genome in viral:
                    if (count_for(counts, creps[first], genome, "all") < a.min_fragments
                            or count_for(counts, creps[second], genome, "all") < a.min_fragments):
                        notes.append("%s_R%d vs %s_R%d null omitted for %s because a biological replicate "
                                     "has fewer than %d fragments." % (
                                         cg, first, cg, second, genome, a.min_fragments))
                        continue
                    for cl in classes:
                        vals = index_pair(counts, creps[first], creps[second], genome, cl, host)
                        idx.append({"class_of_row": "null", "sample": "%s_R%d" % (cg, first), "group": cg,
                                    "sample_libraries": ",".join(creps[first]),
                                    "control_sample": "%s_R%d" % (cg, second),
                                    "control_libraries": ",".join(creps[second]), "genome": genome,
                                    "size_class": label(cl), **vals})
    n_null = len(set((r["sample"], r["control_sample"]) for r in idx if r["class_of_row"] == "null"))
    if n_null == 0:
        notes.append("No control group has two replicates, so there is no control-against-control "
                     "spread. An index cannot be read as high or low without one.")
    elif n_null < 3:
        notes.append("The null rests on %d control pair(s), so its spread is poorly estimated."
                     % n_null)

    with open(os.path.join(a.outdir, a.out_prefix + ".index.tsv"), "w") as fh:
        cols = ["class_of_row", "sample", "sample_libraries", "group", "control_sample",
                "control_libraries", "genome", "size_class",
                "idx_total", "idx_sameclass"]
        fh.write("\t".join(cols) + "\n")
        for r in idx:
            fh.write("\t".join("" if r.get(c) is None else
                               ("%.4f" % r[c] if isinstance(r.get(c), float) else str(r.get(c)))
                               for c in cols) + "\n")

    drawn = False
    if viral:
        drawn = draw(os.path.join(a.outdir, a.out_prefix + ".png"), comp, idx, classes,
                     genomes, host, groups, a)
    else:
        notes.append("No viral genome in the tables, so only the composition table was written.")

    write_readme(a, notes, host, viral, drawn)
    sys.stderr.write("wrote %s (%d samples, %d index rows, %d null pair(s))\n"
                     % (a.outdir, len(meta), len(idx), n_null))


if __name__ == "__main__":
    main()
