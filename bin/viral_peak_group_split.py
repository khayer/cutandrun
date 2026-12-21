#!/usr/bin/env python3
# =============================================================================
# viral_peak_group_split.py
# Authors: Katharina E. Hayer, co-created with Claude (Opus 5)
# Version: 1.4.0
# Date:    2026-12-20
#
# Breaks the virus_fixed_lambda negative controls out PER TARGET GROUP.
#
# WHY. ad5_peak_calling_limit.md establishes that MACS2 calls on Ad5 do not
# report occupancy, and the decisive figure is that 14 of 18 reproducible
# ALFA_33K_24hpi peaks are also called by IgG against IgG - 78%. That figure
# is 33K at 24 hpi. The swapped row in the same table pools six pairs and is
# not broken out, and the control-versus-control comparison at 14 hpi returns
# ZERO peaks. So E1A_ALFA_14hpi is UNTESTED, not cleared: nothing in that
# table is about E1A specifically. This script produces the per-group numbers.
#
# THE TRAP THIS SCRIPT EXISTS TO AVOID. An earlier pass reported "5 of 18
# reproducible peaks are clean, 28%" as if it meant something. It did not: the
# union of the negative-control peaks covers 19,037 bp, 53% of the 35,938 bp
# contig, so 4.5 of 18 peaks land clean BY CHANCE. Observed 5 against expected
# 4.5 is no information at all. Every overlap number here is therefore
# reported beside the fraction of the contig the negative set occupies and the
# count expected at that occupancy, with an exact binomial tail. A bare
# overlap count from this kind of comparison should not be quoted.
#
# Widths were checked and are NOT the explanation: negatives median 468 bp,
# reproducible median 480 bp.
#
# 1.2.0 ADDS A PERMUTATION NULL, because the binomial baseline in 1.0.0/1.1.0
# is only valid for the "any overlap" column. For 50% RECIPROCAL overlap the
# chance rate is not the occupancy: two intervals of similar width W need their
# starts within about W of each other, so the effective landing zone is set by
# the widths as well as by the occupancy, and no closed form covers it. The
# first run on real data made that gap obvious - 33K scored 12 of 18 on any
# overlap (p = 0.005, clearly above chance) and 2 of 18 on 50% reciprocal, with
# nothing to compare the 2 against. The two columns can point in OPPOSITE
# directions, and without a baseline on both, only one of them can be read.
#
# The null shuffles the target peaks, preserving their widths and keeping them
# non-overlapping among themselves, and recomputes BOTH columns. The binomial
# column is kept beside it as a cross-check; where they disagree, the
# permutation is the one to believe.
#
# 1.3.0 THE VERDICT NOW COMES FROM THE PERMUTATION. In 1.2.0 the printed
# verdict was still computed from the binomial, so the first real run printed
# "CONTAMINATED - more overlap than chance (p = 0.00522)" directly underneath
# a permutation line reading 12 observed against 12.0 expected. The binomial
# was wrong and the verdict repeated it.
#
# WHAT "NO EXCESS OVERLAP" DOES NOT MEAN. It does not mean the peaks are real.
# Whether a peak set reports occupancy is settled by the COUNTS - two IgG
# replicates at 24 hpi give 23 peaks where real target-versus-control
# comparisons give 15 to 21 - and that argument needs no overlap analysis at
# all. This script measures whether the SAME REGIONS are being called, which
# is a different and weaker question.
#
# Usage:
#   viral_peak_group_split.py --contig-length 35938 \
#       --repro E1A_ALFA_14hpi=repro_E1A.bed \
#       --repro ALFA_33K_24hpi=repro_33K.bed \
#       --neg ctrl14=cvc_14hpi.bed --neg ctrl24=cvc_24hpi.bed \
#       --neg swap_E1A=swapped_E1A.bed --neg swap_33K=swapped_33K.bed \
#       --pair E1A_ALFA_14hpi=ctrl14,swap_E1A \
#       --pair ALFA_33K_24hpi=ctrl24,swap_33K \
#       --out group_split
#
#   viral_peak_group_split.py --list DIR      # show BED files and peak counts
#
# A --neg value may be SEVERAL comma-separated files, which are pooled into one
# negative set. That is what the per-replicate swap files need: swap_<group>_R1,
# _R2 and _R3 share one target BAM, so they cannot be reproducibility-filtered
# against each other the way the real replicates can. Their UNION is the honest
# negative set - any region the caller produces when target and control are
# exchanged, in any replicate.
#
# SYMMETRY WARNING. Compare like with like. Passing one group's
# .reproducible.clean.bed against another group's .reproducible.bed sets a
# FILTERED count beside an UNFILTERED one, which is how an earlier pass
# produced an "effectively 100%" empirical FDR that was not real. Use the same
# file type for every group.
# =============================================================================
import argparse
import glob
import math
import os
import random
import sys


VERSION = "1.4.0"


def die(m):
    sys.exit("ERROR: " + m)


def read_bed(path):
    """(chrom, start, end) for every data line. narrowPeak and headerless BED."""
    iv = []
    if not os.path.exists(path):
        die("no such file: %s" % path)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#":
                continue
            if line.startswith(("track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                iv.append((f[0], int(f[1]), int(f[2])))
            except ValueError:
                continue          # a header row
    return iv


def merge(iv):
    out = []
    for c, s, e in sorted(iv):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1] = (c, out[-1][1], max(out[-1][2], e))
        else:
            out.append((c, s, e))
    return out


def covered(iv):
    return sum(e - s for _, s, e in merge(iv))


def overlaps(a, b, reciprocal=0.0):
    """How many intervals of a touch b. reciprocal>0 requires that fraction of
    BOTH intervals to overlap, which is the stricter and more honest test."""
    bm = merge(b)
    n = 0
    for c, s, e in a:
        la = e - s
        for cc, bs, be in bm:
            if cc != c or be <= s or bs >= e:
                continue
            ov = min(e, be) - max(s, bs)
            if reciprocal <= 0:
                n += 1
                break
            if ov >= reciprocal * la and ov >= reciprocal * (be - bs):
                n += 1
                break
    return n


def shuffle_peaks(iv, contig_len, rng, tries=200):
    """Random placement preserving widths, non-overlapping among themselves.
    Self-overlap in a null manufactures apparent clustering - the same defect
    that had to be fixed in peak_size_distance.py 1.3.0."""
    widths = sorted((e - s for _, s, e in iv), reverse=True)
    chrom = iv[0][0] if iv else "chr"
    placed = []
    for w in widths:
        for _ in range(tries):
            s = rng.randrange(0, max(1, contig_len - w))
            e = s + w
            if all(e <= ps or s >= pe for ps, pe in placed):
                placed.append((s, e))
                break
        else:
            return None            # could not place: occupancy too high
    return [(chrom, s, e) for s, e in placed]


def permutation_null(tgt, neg, contig_len, reciprocal, iters, rng):
    """Mean and empirical p for BOTH overlap columns, under random placement."""
    if not tgt or not neg:
        return None
    k_any = overlaps(tgt, neg, 0.0)
    k_rec = overlaps(tgt, neg, reciprocal)
    na, nr, fails = [], [], 0
    for _ in range(iters):
        sh = shuffle_peaks(tgt, contig_len, rng)
        if sh is None:
            fails += 1
            continue
        na.append(overlaps(sh, neg, 0.0))
        nr.append(overlaps(sh, neg, reciprocal))
    if not na:
        return None
    na, nr = sorted(na), sorted(nr)
    n = len(na)
    return dict(
        n_iter=n, fails=fails,
        exp_any=sum(na) / float(n), exp_rec=sum(nr) / float(n),
        p_any_hi=(1.0 + sum(1 for x in na if x >= k_any)) / (1.0 + n),
        p_any_lo=(1.0 + sum(1 for x in na if x <= k_any)) / (1.0 + n),
        p_rec_hi=(1.0 + sum(1 for x in nr if x >= k_rec)) / (1.0 + n),
        p_rec_lo=(1.0 + sum(1 for x in nr if x <= k_rec)) / (1.0 + n))


def binom_tail(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p), exact."""
    if n == 0:
        return float("nan")
    p = min(max(p, 0.0), 1.0)
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i)
               for i in range(k, n + 1))


def kv(pairs, what):
    d = {}
    for item in pairs:
        if "=" not in item:
            die("--%s needs LABEL=VALUE, got %r" % (what, item))
        k, v = item.split("=", 1)
        d[k] = v
    return d


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", metavar="DIR",
                    help="list BED files under DIR with their peak counts, "
                         "then exit. Run this first to get the real labels.")
    ap.add_argument("--repro", action="append", default=[],
                    metavar="GROUP=BED")
    ap.add_argument("--neg", action="append", default=[], metavar="LABEL=BED")
    ap.add_argument("--pair", action="append", default=[],
                    metavar="GROUP=LABEL[,LABEL]")
    ap.add_argument("--contig-length", type=int, default=0)
    ap.add_argument("--reciprocal", type=float, default=0.5)
    ap.add_argument("--iterations", type=int, default=2000,
                    help="permutation iterations for the chance baseline")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--version", action="version", version=VERSION)
    ap.add_argument("--out", default="group_split")
    a = ap.parse_args()

    if a.list:
        hits = sorted(glob.glob(os.path.join(a.list, "**", "*.bed"),
                                recursive=True)
                      + glob.glob(os.path.join(a.list, "**", "*.narrowPeak"),
                                  recursive=True))
        if not hits:
            die("no .bed or .narrowPeak under %s" % a.list)
        print("%-9s %s" % ("peaks", "file"))
        for h in hits:
            print("%-9d %s" % (len(read_bed(h)), h))
        return

    if not a.repro or not a.neg or not a.pair:
        die("need --repro, --neg and --pair (or --list to see what is there)")
    if a.contig_length <= 0:
        die("--contig-length is required: the chance baseline depends on it")

    repro = {k: read_bed(v) for k, v in kv(a.repro, "repro").items()}
    neg, neg_src = {}, {}
    for k, v in kv(a.neg, "neg").items():
        files = [x for x in v.split(",") if x]
        iv = []
        for f in files:
            iv.extend(read_bed(f))
        neg[k] = iv
        neg_src[k] = files

    # like-for-like check: mixing .clean.bed with .reproducible.bed compares a
    # filtered count against an unfiltered one
    kinds = {("clean" if ".clean." in v else "plain")
             for v in kv(a.repro, "repro").values()}
    if len(kinds) > 1:
        die("the --repro files are not the same kind: one is a .clean.bed and "
            "another is not. A filtered set beside an unfiltered one is not a "
            "comparison. Use the same file type for every group.")
    pair = {k: [x for x in v.split(",") if x]
            for k, v in kv(a.pair, "pair").items()}

    for g, labels in pair.items():
        if g not in repro:
            die("--pair names group %r, which has no --repro" % g)
        for lab in labels:
            if lab not in neg:
                die("--pair names negative %r, which has no --neg" % lab)

    rng = random.Random(a.seed)
    rows = []
    settled = {}
    print("\ncontig length %d bp   reciprocal threshold %.2f\n"
          % (a.contig_length, a.reciprocal))
    for g in sorted(pair):
        tgt = repro[g]
        print("=" * 78)
        print("%s   %d reproducible peaks   median width %d bp"
              % (g, len(tgt),
                 sorted(e - s for _, s, e in tgt)[len(tgt) // 2] if tgt else 0))
        print("=" * 78)
        for lab in pair[g]:
            nv = neg[lab]
            occ = covered(nv) / float(a.contig_length)
            k_any = overlaps(tgt, nv, 0.0)
            k_rec = overlaps(tgt, nv, a.reciprocal)
            exp = occ * len(tgt)
            p_any = binom_tail(k_any, len(tgt), occ)
            perm = permutation_null(tgt, nv, a.contig_length, a.reciprocal,
                                    a.iterations, rng)
            if len(nv) == 0:
                verdict = ("the negative set is EMPTY, so this test cannot "
                           "contaminate any peak. It also cannot clear them: "
                           "see the swapped comparison")
            elif perm is None:
                verdict = ("NO PERMUTATION BASELINE - the binomial alone "
                           "treats peaks as points and understates chance. "
                           "Do not read the columns above")
            elif perm["p_any_hi"] < 0.05:
                verdict = ("CONTAMINATED - more overlap than random placement "
                           "gives (permutation p = %.3g)" % perm["p_any_hi"])
            elif perm["p_rec_lo"] < 0.05:
                verdict = ("peaks AVOID the negative set at %.0f%% reciprocal "
                           "(permutation p = %.3g). Not contamination"
                           % (100 * a.reciprocal, perm["p_rec_lo"]))
            else:
                verdict = ("NO EXCESS OVERLAP - observed %d against %.1f "
                           "expected under random placement. The two sets are "
                           "independently scattered, NOT the same regions. "
                           "This says nothing about whether the peaks are "
                           "real: that is settled by the peak COUNTS, not by "
                           "overlap" % (k_any, perm["exp_any"]))
            if occ > 0.4:
                verdict += ("  [LOW POWER: the negative set covers %.0f%% of "
                            "the contig]" % (100 * occ))
            src = neg_src.get(lab, [])
            pooled = (" (union of %d files)" % len(src)) if len(src) > 1 else ""
            print("  negative set %-14s %4d peaks, %5.1f%% of the contig%s"
                  % (lab, len(nv), 100 * occ, pooled))
            print("    overlap any        : %3d of %-3d   binomial expects "
                  "%.1f (P>=k %.3g)" % (k_any, len(tgt), exp, p_any))
            if perm:
                print("                         permutation expects %.1f  "
                      "P(>=k) = %.3g   P(<=k) = %.3g"
                      % (perm["exp_any"], perm["p_any_hi"], perm["p_any_lo"]))
            print("    overlap %.0f%% recipr. : %3d of %-3d"
                  % (100 * a.reciprocal, k_rec, len(tgt)))
            if perm:
                print("                         permutation expects %.1f  "
                      "P(>=k) = %.3g   P(<=k) = %.3g"
                      % (perm["exp_rec"], perm["p_rec_hi"], perm["p_rec_lo"]))
                if perm["fails"]:
                    print("                         WARNING: %d of %d shuffles "
                          "could not place the peaks; occupancy is near "
                          "saturation and this null is optimistic"
                          % (perm["fails"], a.iterations))
                if perm["p_rec_lo"] < 0.05 and k_rec < perm["exp_rec"]:
                    print("    -> NOTE: reciprocal overlap is BELOW chance. The "
                          "peaks touch the")
                    print("       negative set but are not the SAME peaks. That "
                          "argues against")
                    print("       'the same regions whatever is compared', "
                          "whatever the any-overlap")
                    print("       column says. Report both columns or neither.")
            print("    -> %s" % verdict)
            useful = bool(perm and len(nv) and occ <= 0.4
                          and (perm["p_any_hi"] < 0.05 or perm["p_rec_lo"] < 0.05))
            settled.setdefault(g, []).append(useful)
            rows.append((g, len(tgt), lab, len(nv), occ, k_any, k_rec, exp,
                         p_any,
                         perm["exp_any"] if perm else float("nan"),
                         perm["p_any_hi"] if perm else float("nan"),
                         perm["exp_rec"] if perm else float("nan"),
                         perm["p_rec_hi"] if perm else float("nan"),
                         perm["p_rec_lo"] if perm else float("nan")))
        if g in settled and not any(settled[g]):
            print("  >> NOTHING IN THIS GROUP'S NEGATIVE SETS SETTLES IT. An empty")
            print("     set cannot clear or condemn; a set covering a large share of")
            print("     the contig has no power. Do not record this as an analysis")
            print("     still to run - at this occupancy an overlap test on a small")
            print("     contig cannot answer the question in either direction.")
        print()

    with open(a.out + ".tsv", "w") as fh:
        fh.write("group\tn_reproducible\tnegative_set\tn_negative"
                 "\tnegative_occupancy\toverlap_any\toverlap_reciprocal"
                 "\tbinom_expected\tbinom_p\tperm_expected_any\tperm_p_any_hi"
                 "\tperm_expected_recip\tperm_p_recip_hi\tperm_p_recip_lo\n")
        for r in rows:
            fh.write("%s\t%d\t%s\t%d\t%.4f\t%d\t%d\t%.2f\t%.4g"
                     "\t%.2f\t%.4g\t%.2f\t%.4g\t%.4g\n" % r)
    print("Wrote %s.tsv" % a.out)
    print("\nREAD THIS AS: an overlap count on its own says nothing here. "
          "Compare\nit with the expected column. A negative set covering more "
          "than about 40%\nof the contig cannot clear or condemn anything.")
    print("An EMPTY negative set does not clear a group either. The test that "
          "can\nis the SWAPPED comparison for that group: control as target, "
          "target as\ncontrol. A directional signal must not survive it - but "
          "read the\nper-group line above before chasing it, because a swapped "
          "set that covers\nmuch of the contig has no power either, and then "
          "there is nothing left\nto run.")


if __name__ == "__main__":
    main()
