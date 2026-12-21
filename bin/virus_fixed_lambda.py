#!/usr/bin/env python3
# =============================================================================
# virus_fixed_lambda.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.1.0
# Date:    2026-12-20
#
# 1.1.0  --frag-min / --frag-max. Schwartz et al (EMBO J 2023,
#        doi:10.15252/embj.2023114162) separate two different nucleoprotein
#        species on ONE viral genome purely by insert length - 139 bp and
#        below for pVII, 137 to 157 bp for nucleosomes. This pipeline measured
#        fragment classes thoroughly (fragsize_classes.py) and then ran every
#        viral analysis on the unfiltered BAM, so the measurement and the
#        calling never met. With these flags the whole real/null/swapped trio
#        can be run once per fragment class. Output filenames do not encode
#        the fragment range, so use a separate --outdir for each class.
#
# Peak calling on ONE viral contig with the genome size set to that contig,
# WITH the two comparisons that have to be run beside it:
#
#   real      target replicates against their paired control
#   null      control against control (replicate pairs of one control group)
#   swapped   the control used as target and the target as control
#
# Why the nulls are not optional, and why they are not a flag here.
# A combined run sets MACS2's genome-wide lambda from the host genome, so on a
# 36 kb contig at very high coverage the background model is meaningless and
# regions get called. Re-calling with -g <contig length> makes the numbers look
# recovered: on this lab's Ad5 data peaks went from 13 to 110. They were not
# recovered. Two IgG replicates against each other gave MORE regions (23) than
# any real comparison in the experiment (15-21), and 14 of 18 "reproducible"
# target regions were also called by IgG against IgG. Replicate agreement does
# not rescue it either: a coverage artefact of library chemistry or of genome
# replication repeats across replicates exactly as faithfully as a binding site
# does. So this step reports a target region only after subtracting everything
# the nulls call, and prints the null counts beside the real ones whatever the
# outcome. A positive result is only informative if the instrument could have
# returned a negative.
#
# Settings follow Dremel and DeLuca 2019 for small viral genomes:
# --nomodel --nolambda --call-summits -q 0.01 --keep-dup 1.
#
# ON --nolambda, AND HOW THIS DIFFERS FROM virus_only_peaks.sh. MACS2's local
# lambda windows default to 1 kb and 10 kb. On Ad5 the 10 kb window is 27.8% of
# the whole contig, so "local" background is most of the genome. There are two
# ways out and this script takes the second:
#   virus_only_peaks.sh 1.5.0  keeps local lambda and shrinks the windows to
#                              --slocal gsize/50 --llocal gsize/10
#   here                       --nolambda, which drops local lambda entirely,
#                              leaving the global background from -g <contig>
# --nolambda is the cleaner answer because it removes the window rather than
# resizing it, but the two are different background models and comparing them
# was the point of that script's peaks_default / peaks_tight pair. Pass
# --slocal and --llocal to get that comparison back: either one switches
# --nolambda off, because MACS2 IGNORES both when --nolambda is set.
#
# ALSO DIFFERENT: duplicates. virus_only_peaks.sh defaults to --keep-dup all,
# matching the main pipeline MACS2 call; this script and the module default to
# --keep-dup 1. Section 3 of ad5_peak_calling_limit.md tested both and the
# region counts did not move (control-vs-control 23 either way), so no result
# turns on it - but output from the two routes is not byte-identical and the
# standalone virus_only_Ad5/ tree was produced with "all".
#
# Input BAMs must be the duplicate-MARKED ones for every sample, controls
# included. The pipeline dedups controls only (dedup_target_reads = false), so
# mixing markdup targets with dedup controls compares a library with its
# duplicates against one without - an asymmetry measured at 53% on one Ad5
# library, which inverts the comparison before any peak is called.
#
# Output (in --outdir)
#   <contig>.summary.tsv          one row per target group, nulls beside it
#   <contig>.comparisons.tsv      every MACS2 call with its region count
#   <contig>.specific.<group>.bed regions left after the nulls are subtracted
#   <contig>.reproducible.<group>.bed pooled regions called in every replicate,
#                                  before null subtraction
#   <contig>.all_reps.<group>.bed those of them that survive null subtraction
#                                  (so NOT the input for an overlap test against
#                                  the nulls - it would return zero by
#                                  construction; use .reproducible.<group>.bed)
#   <contig>.null_union.bed       every region any null call returned
#   <contig>.peak_controls.png    region counts, real against null
#   README.txt                    the verdict in words
#
# Needs samtools and macs2 on PATH, and matplotlib for the figure.
# =============================================================================

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys

VERSION = "1.2.0"
MIN_FONT = 12
PURPLE = "#7A3E9D"
GREEN = "#2E8B57"
GREY = "#8A8A8A"
MUTED = "#555555"
INK = "#1A1A1A"


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True, **kw)


def sample_of(path):
    """BAM path -> sample name, stripping the pipeline's suffixes."""
    b = os.path.basename(path)
    for suf in (".markdup.sorted.bam", ".target.markdup.sorted.bam", ".sorted.bam", ".bam"):
        if b.endswith(suf):
            b = b[: -len(suf)]
            break
    return b


def read_design(path, samples):
    """samplesheet -> group per sample, control group per group, role per sample."""
    group, ctrl_of_group, replicates = {}, {}, []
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
    for s in samples:
        for g, r in replicates:
            if re.fullmatch(re.escape(g) + r"_R" + re.escape(r) + r"(?:_T\d+)?", s):
                group[s] = g
                break
        if s not in group:
            group[s] = re.sub(r"_R\d+(?:_T\d+)?$", "", s)
    return group, ctrl_of_group


def read_sample_table(path, samples):
    """The pipeline's own table: sample, group, is_control, control_group.
    Authoritative, because it comes from the checked samplesheet rather than
    from a file name."""
    group, ctrl_of_group, controls = {}, {}, set()
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for rec in rd:
            s = (rec.get("sample") or "").strip()
            g = (rec.get("group") or "").strip()
            if not s or not g:
                continue
            group[s] = g
            if (rec.get("is_control") or "").strip() in ("1", "true", "True"):
                controls.add(g)
            c = (rec.get("control_group") or "").strip()
            if c:
                ctrl_of_group[g] = c
    for s in samples:
        if s not in group:
            group[s] = re.sub(r"_R\d+(?:_T\d+)?$", "", s)

    # check_samplesheet.py appends the replicate to the control column, so a
    # target group with three replicates carries THREE control_group values -
    # GFP_Ad5_1, _2, _3 - and none of them is a group name. Matching those
    # against group names directly finds nothing, every group then looks like
    # it has no control, and the run reports "No target group had a control
    # group on this contig" from a samplesheet that named one for each. That
    # is exactly what 1.0.0 did on jack_GFPvs33K_293_FLAG.
    #
    # viral_window_db.R resolves the same three shapes (named group,
    # <group>_<replicate>, and a sample name). Keep the two in step: if the
    # rule changes in one, change it in the other.
    known_groups = set(group.values())

    def to_group(v):
        if not v:
            return None
        if v in known_groups:
            return v
        stripped = re.sub(r"_\d+$", "", v)          # <group>_<replicate>
        if stripped in known_groups:
            return stripped
        if v in group:                              # a sample name
            return group[v]
        return None

    resolved = {}
    for g, c in ctrl_of_group.items():
        r = to_group(c)
        if r is None:
            sys.stderr.write("control group %r for %r does not resolve to any "
                             "group; %s will not be called\n" % (c, g, g))
            continue
        if r == g:
            sys.stderr.write("control group %r for %r resolves to the group "
                             "itself; %s will not be called\n" % (c, g, g))
            continue
        if r != c:
            sys.stderr.write("control for %s: %r -> group %r\n" % (g, c, r))
        resolved[g] = r
    ctrl_of_group = resolved

    return group, ctrl_of_group, controls


def replicate_of(sample):
    m = re.search(r"_R(\d+)(?:_T\d+)?$", sample)
    return int(m.group(1)) if m else 1


def by_replicate(samples):
    """Group technical libraries by their biological replicate number."""
    out = {}
    for sample in samples:
        out.setdefault(replicate_of(sample), []).append(sample)
    return {rep: sorted(members) for rep, members in out.items()}


def contig_length(bam, contig, samtools):
    out = run([samtools, "view", "-H", bam]).stdout
    for line in out.splitlines():
        if not line.startswith("@SQ"):
            continue
        f = dict(p.split(":", 1) for p in line.split("\t")[1:] if ":" in p)
        if f.get("SN") == contig:
            return int(f["LN"])
    return None


def subset(bam, contig, out_bam, a, samtools):
    """Keep proper pairs on one contig, optionally within a fragment-size band.
    No realignment: these reads already won competitive assignment against the
    whole combined reference."""
    cmd = [samtools, "view", "-b", "-f", "2", "-F", "2304"]
    if a.min_mapq:
        cmd += ["-q", str(a.min_mapq)]
    if a.frag_min or a.frag_max:
        # abs(tlen) so both mates of a pair are kept or dropped together;
        # dropping one mate would break the -f 2 proper-pair requirement
        # downstream and silently halve the input to MACS2.
        lo = a.frag_min or 0
        hi = a.frag_max or 10 ** 9
        cmd += ["-e", "abs(tlen) >= %d && abs(tlen) <= %d" % (lo, hi)]
    cmd += [bam, contig]
    with open(out_bam, "wb") as fh:
        p = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, universal_newlines=True)
    if p.returncode != 0:
        die("samtools view failed on %s: %s" % (bam, p.stderr.strip()[:300]))
    run([samtools, "index", out_bam])
    n = int(run([samtools, "view", "-c", "-f", "64", out_bam]).stdout.strip() or 0)
    return n


def macs2(name, treat, ctrl, glen, a, workdir):
    """Run MACS2 once and return its called regions."""
    cmd = [a.macs2, "callpeak", "-t"] + treat
    if ctrl:
        cmd += ["-c"] + ctrl
    cmd += ["-f", a.format, "-g", str(glen), "-n", name, "--outdir", workdir,
            "-q", str(a.qvalue), "--keep-dup", str(a.keep_dup), "--nomodel"]
    # MACS2 ignores --slocal/--llocal when --nolambda is set, so asking for a
    # local window has to turn --nolambda off rather than sit beside it.
    if a.slocal or a.llocal:
        if a.slocal:
            cmd += ["--slocal", str(a.slocal)]
        if a.llocal:
            cmd += ["--llocal", str(a.llocal)]
    else:
        cmd.append("--nolambda")
    if a.call_summits:
        cmd.append("--call-summits")
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    peaks = os.path.join(workdir, name + "_peaks.narrowPeak")
    if p.returncode != 0:
        detail = p.stderr.strip().splitlines()[-1][:200] if p.stderr.strip() else "no message"
        die("MACS2 failed for %s (exit %d): %s" % (name, p.returncode, detail))
    return read_bed(peaks)


def read_bed(path):
    out = []
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out.append((f[0], int(f[1]), int(f[2])))
    return merge(out)


def merge(regions):
    """Sort and merge overlapping regions; the peak sets here are tiny."""
    if not regions:
        return []
    regions = sorted(regions)
    out = [list(regions[0])]
    for c, s, e in regions[1:]:
        if c == out[-1][0] and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return [tuple(r) for r in out]


def overlaps(region, others, slop=0):
    c, s, e = region
    for oc, os_, oe in others:
        if oc == c and s - slop < oe and os_ < e + slop:
            return True
    return False


def write_bed(path, regions, name):
    with open(path, "w") as fh:
        for i, (c, s, e) in enumerate(regions, 1):
            fh.write("%s\t%d\t%d\t%s_%d\t0\t.\n" % (c, s, e, name, i))


def draw(path, rows, contig, a):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.stderr.write("NOTE: matplotlib missing, no figure\n")
        return False
    tag = {"real": "real", "null_control": "null", "null_swapped": "swap"}
    color = {"real": PURPLE, "null_control": GREY, "null_swapped": GREEN}
    labels = ["%-4s  %s" % (tag[r["class"]], r["comparison"]) for r in rows]
    counts = [r["n_regions"] for r in rows]
    colors = [color[r["class"]] for r in rows]
    top = max(counts + [1])
    h = 0.34 * len(rows) + 2.3
    fig, ax = plt.subplots(figsize=(10.0, h))
    y = list(range(len(rows)))[::-1]
    ax.barh(y, counts, color=colors, height=0.66)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=MIN_FONT, color=INK, fontfamily="monospace")
    ax.set_xlabel("Regions called on %s" % contig, fontsize=MIN_FONT, color=INK)
    ax.tick_params(axis="x", labelsize=MIN_FONT, colors=INK)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(GREY)
    for yy, c in zip(y, counts):
        ax.text(c + top * 0.015, yy, str(c), va="center", fontsize=MIN_FONT, color=INK)
    ax.set_xlim(0, top * 1.12)
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    fig.text(0.012, 1 - 0.30 / h, "%s: what each comparison calls" % contig, ha="left",
             va="center", fontsize=MIN_FONT + 3, color=INK)
    fig.text(0.012, 1 - 0.62 / h, "null and swap are the comparisons that should return nothing; "
             "a real bar is readable only if they are near zero",
             fontsize=MIN_FONT, color=MUTED, va="center")
    fig.text(0.012, 0.20 / h, a.credit, fontsize=MIN_FONT, color=GREY, va="center")
    fig.subplots_adjust(left=0.34, right=0.985, top=1 - 0.88 / h, bottom=0.92 / h)
    fig.savefig(path, dpi=170)
    fig.savefig(path.replace(".png", ".pdf"))
    plt.close(fig)
    return True


def main():
    ap = argparse.ArgumentParser(description="Fixed-lambda peak calling on one viral contig, with its nulls.")
    ap.add_argument("--bams", nargs="+", required=True, help="duplicate-MARKED BAMs, indexed")
    ap.add_argument("--samplesheet", help="nf-core samplesheet CSV")
    ap.add_argument("--sample-table", dest="sample_table",
                    help="TSV: sample, group, is_control, control_group (preferred; the pipeline writes it)")
    ap.add_argument("--pre-subset", action="store_true",
                    help="the BAMs are already restricted to the contig; samtools is not called")
    ap.add_argument("--genome-size", type=int, default=None,
                    help="contig length for MACS2 -g; read from the BAM header when not given")
    ap.add_argument("--counts", default=None,
                    help="required with --pre-subset; TSV: sample <TAB> proper read pairs on the contig")
    ap.add_argument("--contig", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--qvalue", default="0.01")
    ap.add_argument("--keep-dup", default="1")
    ap.add_argument("--slocal", type=int, default=0,
                    help="MACS2 --slocal in bp. Setting either this or --llocal "
                         "turns --nolambda OFF, because MACS2 ignores both when "
                         "--nolambda is set. 0 leaves --nolambda in place. On a "
                         "small contig a sensible pair is gsize/50 and gsize/10.")
    ap.add_argument("--llocal", type=int, default=0,
                    help="MACS2 --llocal in bp. See --slocal.")
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--frag-min", type=int, default=0,
                    help="keep only pairs with abs(tlen) >= this, before any "
                         "calling. 0 disables. Use with --frag-max to run the "
                         "whole trio on one fragment class.")
    ap.add_argument("--frag-max", type=int, default=0,
                    help="keep only pairs with abs(tlen) <= this. 0 disables.")
    ap.add_argument("--min-fragments", type=int, default=200,
                    help="a sample with fewer proper read pairs on the contig is left out")
    ap.add_argument("--format", default="BAMPE")
    ap.add_argument("--no-call-summits", dest="call_summits", action="store_false")
    ap.add_argument("--slop", type=int, default=0, help="bp of tolerance when matching a region to a null")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--macs2", default="macs2")
    ap.add_argument("--credit", default="co-created with Claude")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    work = os.path.join(a.outdir, "_work")
    os.makedirs(work, exist_ok=True)
    summary_notes = []

    needed = [a.macs2] if a.pre_subset else [a.samtools, a.macs2]
    for tool in needed:
        if not shutil.which(tool):
            die("%s not on PATH" % tool)

    if not a.samplesheet and not a.sample_table:
        die("give --sample-table or --samplesheet")
    samples = [sample_of(b) for b in a.bams]
    if a.sample_table:
        group, ctrl_of_group, _ = read_sample_table(a.sample_table, samples)
    else:
        group, ctrl_of_group = read_design(a.samplesheet, samples)
    glen = a.genome_size or contig_length(a.bams[0], a.contig, a.samtools)
    if glen is None:
        write_readme(a, [], [], ["The contig %s is not in the BAM header. Nothing was called."
                                 % a.contig])
        sys.stderr.write("NOTE: contig %s absent from the BAM header; nothing to do\n" % a.contig)
        return

    # ---- subset every BAM to the contig -------------------------------------
    all_sub, nfrag = {}, {}
    precounts = {}
    if a.pre_subset and not a.counts:
        die("--pre-subset needs --counts to apply the per-replicate fragment threshold")
    if a.counts and not os.path.isfile(a.counts):
        die("counts file does not exist: %s" % a.counts)
    if a.counts:
        with open(a.counts) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[1].strip().isdigit():
                    precounts[f[0].strip()] = int(f[1])
    if a.pre_subset:
        missing_counts = [s for s in samples if s not in precounts]
        if missing_counts:
            die("counts file has no proper-pair count for: %s" % ", ".join(missing_counts))
    for bam, s in zip(a.bams, samples):
        if a.pre_subset:
            nfrag[s] = precounts[s]
            out_bam = bam
        else:
            out_bam = os.path.join(work, s + ".bam")
            nfrag[s] = subset(bam, a.contig, out_bam, a, a.samtools)
        all_sub[s] = out_bam

    all_by_group = {}
    for s in all_sub:
        all_by_group.setdefault(group[s], []).append(s)
    by_group = {}
    for g, members in all_by_group.items():
        by_group[g] = []
        for rep, rep_members in by_replicate(members).items():
            total = sum(nfrag[s] for s in rep_members)
            if total < a.min_fragments:
                summary_notes.append(
                    "%s replicate %d left out: %d proper read pairs on %s (minimum %d); libraries: %s."
                    % (g, rep, total, a.contig, a.min_fragments, ", ".join(rep_members))
                )
                continue
            by_group[g].extend(rep_members)
    by_group = {g: members for g, members in by_group.items() if members}
    if not by_group:
        write_readme(a, [], [], summary_notes + [
            "No biological replicate has %d proper read pairs on %s, so no comparison was made."
            % (a.min_fragments, a.contig)])
        sys.stderr.write("NOTE: no biological replicate has enough proper read pairs on %s\n" % a.contig)
        return

    sub = {s: all_sub[s] for members in by_group.values() for s in members}
    for g in by_group:
        by_group[g].sort(key=replicate_of)
    reps_by_group = {g: by_replicate(members) for g, members in by_group.items()}
    control_groups = sorted(set(ctrl_of_group.values()) & set(by_group))
    target_groups = [g for g in sorted(by_group) if g not in control_groups]

    rows, regions_of = [], {}

    def call(name, cls, treat_s, ctrl_s):
        treat = [sub[s] for s in treat_s]
        ctrl = [sub[s] for s in ctrl_s]
        reg = macs2(re.sub(r"[^A-Za-z0-9_.-]", "_", name), treat, ctrl, glen, a, work)
        regions_of[name] = reg
        rows.append({"comparison": name, "class": cls, "n_regions": len(reg),
                     "treatment": ",".join(treat_s), "control": ",".join(ctrl_s)})
        return reg

    # ---- the nulls, first ---------------------------------------------------
    null_regions = []
    for c in control_groups:
        reps = reps_by_group[c]
        rep_ids = sorted(reps)
        for i, first in enumerate(rep_ids):
            for second in rep_ids[i + 1:]:
                null_regions += call("%s R%d vs R%d" % (c, first, second),
                                     "null_control", reps[first], reps[second])
    for g in target_groups:
        c = ctrl_of_group.get(g)
        if not c or c not in by_group:
            continue
        null_regions += call("%s vs %s (swapped)" % (c, g), "null_swapped", by_group[c], by_group[g])
    null_union = merge(null_regions)

    # ---- the real comparisons ----------------------------------------------
    for g in target_groups:
        c = ctrl_of_group.get(g)
        if not c or c not in by_group:
            summary_notes.append("%s has no control group in the run, so it was not called." % g)
            continue
        call("%s vs %s (pooled)" % (g, c), "real", by_group[g], by_group[c])
        target_reps = reps_by_group[g]
        control_reps = reps_by_group[c]
        control_rep_ids = sorted(control_reps)
        for rep, target_members in sorted(target_reps.items()):
            paired_rep = rep if rep in control_reps else control_rep_ids[(rep - 1) % len(control_rep_ids)]
            call("%s R%d vs %s R%d" % (g, rep, c, paired_rep), "real",
                 target_members, control_reps[paired_rep])

    # ---- subtract the nulls -------------------------------------------------
    summary = []
    for g in target_groups:
        pooled_name = next((r["comparison"] for r in rows
                            if r["class"] == "real" and r["comparison"].startswith(g + " vs ")
                            and r["comparison"].endswith("(pooled)")), None)
        if pooled_name is None:
            continue
        pooled = regions_of[pooled_name]
        specific = [r for r in pooled if not overlaps(r, null_union, a.slop)]
        rep_names = [r["comparison"] for r in rows
                     if r["class"] == "real" and re.match(re.escape(g) + r" R\d+ vs ", r["comparison"])]
        if rep_names:
            reproducible = [r for r in pooled
                            if all(overlaps(r, regions_of[n], a.slop) for n in rep_names)]
        else:
            reproducible = []
        all_reps = [r for r in reproducible if not overlaps(r, null_union, a.slop)]
        write_bed(os.path.join(a.outdir, "%s.specific.%s.bed" % (a.contig, g)), specific, g + "_specific")
        write_bed(os.path.join(a.outdir, "%s.reproducible.%s.bed" % (a.contig, g)),
                  reproducible, g + "_reproducible")
        write_bed(os.path.join(a.outdir, "%s.all_reps.%s.bed" % (a.contig, g)), all_reps, g + "_all_reps")
        summary.append({"group": g, "control": ctrl_of_group.get(g, ""),
                        "n_replicates": len(rep_names),
                        "fragments_on_contig": sum(nfrag[s] for s in by_group[g]),
                        "n_real_pooled": len(pooled),
                        "n_also_called_by_a_null": len(pooled) - len(specific),
                        "n_specific": len(specific),
                        "n_specific_all_replicates": len(all_reps)})

    write_bed(os.path.join(a.outdir, "%s.null_union.bed" % a.contig), null_union, "null")
    with open(os.path.join(a.outdir, "%s.comparisons.tsv" % a.contig), "w") as fh:
        fh.write("comparison\tclass\tn_regions\ttreatment\tcontrol\n")
        for r in rows:
            fh.write("%s\t%s\t%d\t%s\t%s\n" % (r["comparison"], r["class"], r["n_regions"],
                                               r["treatment"], r["control"]))
    cols = ["group", "control", "n_replicates", "fragments_on_contig", "n_real_pooled",
            "n_also_called_by_a_null", "n_specific", "n_specific_all_replicates"]
    with open(os.path.join(a.outdir, "%s.summary.tsv" % a.contig), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in summary:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    if rows:
        draw(os.path.join(a.outdir, "%s.peak_controls.png" % a.contig), rows, a.contig, a)
    write_readme(a, rows, summary, summary_notes, glen)
    shutil.rmtree(work, ignore_errors=True)
    sys.stderr.write("wrote %s for %s (%d comparisons, %d null regions)\n"
                     % (a.outdir, a.contig, len(rows), len(null_union)))


def verdict(rows, summary):
    """What the nulls allow this run to say."""
    nulls = [r["n_regions"] for r in rows if r["class"] != "real"]
    reals = [r["n_regions"] for r in rows if r["class"] == "real"]
    if not reals:
        return "No target group had a control group on this contig, so nothing was called."
    missing_nulls = []
    for r in summary:
        control, group = r["control"], r["group"]
        has_control_null = any(
            row["class"] == "null_control" and row["comparison"].startswith(control + " R")
            for row in rows
        )
        has_swapped_null = any(
            row["class"] == "null_swapped"
            and row["comparison"] == "%s vs %s (swapped)" % (control, group)
            for row in rows
        )
        if not has_control_null or not has_swapped_null:
            missing = []
            if not has_control_null:
                missing.append("control-against-control")
            if not has_swapped_null:
                missing.append("swapped")
            missing_nulls.append("%s (%s)" % (group, " and ".join(missing)))
    if missing_nulls:
        return ("NOT INTERPRETABLE AS OCCUPANCY. The required null comparison(s) could not be built for %s. "
                "Do not threshold this contig into peaks; use windowed counts with replicate dispersion "
                "instead (run_viral_window_db)." % ", ".join(missing_nulls))
    worst = max(nulls) if nulls else 0
    best = max(reals)
    surviving = sum(r["n_specific_all_replicates"] for r in summary)
    if not nulls:
        return ("No null comparison could be built: no control group has two replicates and no "
                "swap was possible. These region counts are NOT interpretable as occupancy - the "
                "comparison that should return nothing was never run.")
    if worst >= best:
        return ("NOT INTERPRETABLE AS OCCUPANCY. A null comparison called %d regions against the "
                "best real comparison's %d. The same positions are returned whatever is compared "
                "with whatever, which is what coverage structure on a small genome at high depth "
                "looks like. Do not threshold this contig into peaks; use windowed counts with "
                "replicate dispersion instead (run_viral_window_db)." % (worst, best))
    if surviving == 0:
        where = ("The nulls returned nothing" if worst == 0
                 else "The nulls called up to %d regions" % worst)
        return ("Nothing survives. %s, and no target region is both outside them and present in "
                "every replicate. This is a negative result with a demonstrated null, not a "
                "failed run." % where)
    return ("%d region(s) are outside every null and present in every replicate, against a worst "
            "null of %d. Read them as candidates to check at the bench, not as called peaks: the "
            "null is estimated from few comparisons and a coverage artefact repeats across "
            "replicates as faithfully as a binding site does." % (surviving, worst))


def write_readme(a, rows, summary, notes, glen=None):
    with open(os.path.join(a.outdir, "README.txt"), "w") as fh:
        fh.write("Fixed-lambda peak calling on %s\n" % a.contig)
        fh.write("virus_fixed_lambda.py %s, %s\n\n" % (VERSION, a.credit))
        if glen:
            fh.write("Genome size given to MACS2: %d bp (the contig, not the whole reference).\n" % glen)
        lambda_args = []
        if a.slocal:
            lambda_args.extend(["--slocal", str(a.slocal)])
        if a.llocal:
            lambda_args.extend(["--llocal", str(a.llocal)])
        lambda_desc = " ".join(lambda_args) if lambda_args else "--nolambda"
        fh.write("MACS2 callpeak -f %s --nomodel %s%s -q %s --keep-dup %s\n\n"
                 % (a.format, lambda_desc,
                    " --call-summits" if a.call_summits else "",
                    a.qvalue, a.keep_dup))
        fh.write("VERDICT\n  %s\n\n" % verdict(rows, summary))
        fh.write("What was run\n")
        fh.write("  real      each target group against its control group, pooled and per replicate\n")
        fh.write("  null      each control group's replicates against each other\n")
        fh.write("  swapped   the control used as target and the target as control\n")
        fh.write("  A region is reported only if it is outside EVERY null region.\n\n")
        if summary:
            fh.write("Per group (full table in %s.summary.tsv)\n" % a.contig)
            for r in summary:
                fh.write("  %-22s pooled %4d, also in a null %4d, specific %4d, in every replicate %4d\n"
                         % (r["group"], r["n_real_pooled"], r["n_also_called_by_a_null"],
                            r["n_specific"], r["n_specific_all_replicates"]))
            fh.write("\n")
        for n in notes:
            fh.write("NOTE: %s\n" % n)
        fh.write("\nWhy the nulls are here: on this lab's Ad5 data a virus-only re-call raised the\n"
                 "region count 8.5-fold and two IgG replicates against each other then returned more\n"
                 "regions than any real comparison, with 14 of 18 reproducible target regions also\n"
                 "called by IgG against IgG. See docs/VIRUS_FIXED_LAMBDA.md.\n")


if __name__ == "__main__":
    main()
