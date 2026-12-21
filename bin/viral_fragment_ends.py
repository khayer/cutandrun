#!/usr/bin/env python3
# =============================================================================
# viral_fragment_ends.py
# Authors: Katharina E. Hayer, co-created with Claude (Opus 5)
# Version: 1.1.0
# Date:    2026-12-21
#
# Where did the nuclease CUT, and are the same sites used by the target and by
# the control? The fragment-end control that Baumgartl et al ran with
# protein-free DNA (EMBO Reports 2025, doi:10.1038/s44319-025-00598-z), pointed
# at our own IgG instead.
#
# WHY. Every periodicity statistic and every regular pattern this pipeline can
# produce on a viral contig is computed from fragments, and a fragment is two
# cuts. If MNase prefers a discrete set of sites - which it does, because it has
# strong sequence preference - then those fragments carry a regular structure
# that has nothing to do with what was bound. On a V-plot it shows up as a
# diamond lattice (viral_vplot.py 1.4.0 derives why). In an autocorrelation it
# shows up as a period. Neither is evidence of a positioned particle.
#
# The test is simple to state: if the target and a no-antibody control cut at
# the SAME places, the pattern is the enzyme and the sequence.
#
# WHY A PLAIN CORRELATION WOULD NOT DO. Two tracks at different depths
# correlate worse than two tracks at the same depth, however identical the
# underlying sites, because Poisson noise attenuates the correlation. On the
# GFP-vs-33K run the target has roughly eight times the control's pairs, so a
# low target-against-control correlation would be expected even if the sites
# were identical. Comparing it with zero would be meaningless.
#
# So each sample is first split at random into two halves and correlated with
# itself. The Spearman-Brown correction turns that split-half correlation into
# an estimate of the full-depth ceiling. The target-against-control correlation
# is then divided by the geometric mean of the two ceilings. The result is the
# disattenuated correlation, and it is the number to read:
#
#   near 1.0   the two samples cut in the same places. A regular pattern built
#              from these fragments is the enzyme, not the biology.
#   near 0.0   the two samples cut in different places, which is what a real
#              difference in occupancy looks like.
#
# The corrected full-depth ceilings are reported too, and should be looked at:
# if a ceiling is small the sample has too little depth in the window for the
# test to say anything, and the disattenuated value is reported as NA rather
# than a large and meaningless ratio.
#
# A HIGH CEILING IS NOT ENOUGH ON ITS OWN (1.1.0). A sample whose cuts land on
# a handful of positions in a narrow stretch correlates with itself almost
# perfectly - both halves hit the same few spikes - and its ceiling comes back
# near 1.0 while it says nothing whatever about the window. In testing, 51
# fragments covering 5 positions over 600 bp returned a split-half r of 0.96
# (full-depth ceiling 0.98). So a sample must also clear --min-cuts and
# --min-sites before any comparison it is in gets a number, and --match-depth
# auto takes its depth from the samples that clear them, so one thin library
# cannot thin every other down to itself.
#
# TOP-SITE OVERLAP is reported beside it as a rank-based cross-check that does
# not assume the counts are comparable: of the target's K busiest 1 bp
# positions, how many are among the control's K busiest, against the
# hypergeometric expectation.
#
# AUTOCORRELATION of the end track gives the spacing of the cut sites directly.
# If that spacing matches a period found in coverage, the coverage period is
# the cut sites.
#
# Usage:
#   viral_fragment_ends.py --bam a.bam b.bam ... --contig Ad5 \
#       --contig-length 35938 --out ends [--region 0:1000] [--min-mapq 20] \
#       [--drop-dups] [--max-size 600] [--match-depth auto|N] [--seed 0] \
#       [--max-lag 400] [--top-k 200] [--ends both|left|right]
# =============================================================================
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, MUTED, GREY = "#1E1B2E", "#4F4866", "#8F88A3"
VERSION = "1.1.0"


def die(msg):
    sys.exit("ERROR: " + msg)


def _keep(tlen, max_size):
    return 0 < tlen <= max_size


def _collect(it, min_mapq, max_size, drop_dups):
    lefts, rights = [], []
    for r in it:
        if not r.is_proper_pair or r.is_secondary or r.is_supplementary:
            continue
        if drop_dups and r.is_duplicate:
            continue
        if min_mapq and r.mapping_quality < min_mapq:
            continue
        tlen = r.template_length
        if not _keep(tlen, max_size):
            continue
        lefts.append(r.reference_start)
        rights.append(r.reference_start + tlen)
    return np.array(lefts, np.int64), np.array(rights, np.int64)


def frags_pysam(bam, contig, min_mapq, max_size, drop_dups):
    """(left_end, right_end) for every proper pair, via pysam."""
    import pysam
    with pysam.AlignmentFile(bam, "rb") as fh:
        if contig not in fh.references:
            return np.array([], np.int64), np.array([], np.int64)
        try:
            it = fh.fetch(contig)
        except ValueError:
            it = None
        if it is not None:
            return _collect(it, min_mapq, max_size, drop_dups)
    # Keep the temporary index out of the input BAM's directory; staged
    # Nextflow inputs may be symlinks to another process's outputs.
    with tempfile.TemporaryDirectory() as tmp:
        index = os.path.join(tmp, "input.bam.bai")
        pysam.index("-o", index, bam)
        with pysam.AlignmentFile(bam, "rb", index_filename=index) as fh:
            return _collect(fh.fetch(contig), min_mapq, max_size, drop_dups)


def frags(bam, contig, min_mapq, max_size, samtools, drop_dups):
    if shutil.which(samtools) is None:
        try:
            return frags_pysam(bam, contig, min_mapq, max_size, drop_dups)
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
    lefts, rights = [], []
    for line in proc.stdout:
        f = line.split("\t", 9)
        if len(f) < 9:
            continue
        try:
            pos, tlen = int(f[3]) - 1, int(f[8])
        except ValueError:
            continue
        if not _keep(tlen, max_size):
            continue
        lefts.append(pos)
        rights.append(pos + tlen)
    proc.stdout.close()
    err = proc.stderr.read()
    proc.wait()
    if proc.returncode not in (0, None):
        die("samtools exited %s on %s: %s" % (proc.returncode, bam, err[:200]))
    return np.array(lefts, np.int64), np.array(rights, np.int64)


def track(lefts, rights, lo, hi, which):
    """1 bp histogram of cut positions in [lo, hi)."""
    parts = []
    if which in ("both", "left"):
        parts.append(lefts)
    if which in ("both", "right"):
        parts.append(rights)
    e = np.concatenate(parts) if parts else np.array([], np.int64)
    e = e[(e >= lo) & (e < hi)]
    return np.bincount(e - lo, minlength=hi - lo).astype(np.float64)


def pearson(a, b):
    if a.std() == 0 or b.std() == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def split_half(lefts, rights, lo, hi, which, rng, reps=5):
    """Estimate full-depth reliability from random split-half correlations."""
    n = len(lefts)
    if n < 20:
        return float("nan")
    vals = []
    for _ in range(reps):
        m = rng.random(n) < 0.5
        a = track(lefts[m], rights[m], lo, hi, which)
        b = track(lefts[~m], rights[~m], lo, hi, which)
        vals.append(pearson(a, b))
    v = [x for x in vals if np.isfinite(x)]
    if not v:
        return float("nan")
    half_r = float(np.mean(v))
    if half_r <= -1.0:
        return float("nan")
    return 2.0 * half_r / (1.0 + half_r)


def autocorr(x, max_lag):
    """Normalised ACF of the detrended track."""
    if len(x) < 3:
        return np.full(max_lag + 1, np.nan)
    w = min(501, max(51, (len(x) // 20) | 1))
    if w > len(x):
        w = len(x) if len(x) % 2 else len(x) - 1
    kern = np.ones(w) / w
    trend = np.convolve(x, kern, mode="same")
    y = x - trend
    y = y - y.mean()
    if y.std() == 0:
        return np.full(max_lag + 1, np.nan)
    f = np.fft.rfft(y, n=2 * len(y))
    ac = np.fft.irfft(f * np.conj(f))[:max_lag + 1].real
    return ac / ac[0] if ac[0] != 0 else np.full(max_lag + 1, np.nan)


def top_overlap(a, b, k):
    """Shared positions among each track's k busiest, and the chance expectation."""
    n = len(a)
    ta_pos = np.flatnonzero(a)
    tb_pos = np.flatnonzero(b)
    k = min(k, len(ta_pos), len(tb_pos))
    if k == 0:
        return 0, 0.0, 0
    ta = set(ta_pos[np.argsort(a[ta_pos])[-k:]].tolist())
    tb = set(tb_pos[np.argsort(b[tb_pos])[-k:]].tolist())
    return len(ta & tb), k * k / float(n), k


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", nargs="+", required=True)
    ap.add_argument("--contig", required=True)
    ap.add_argument("--contig-length", type=int, required=True)
    ap.add_argument("--out", default="fragment_ends")
    ap.add_argument("--region", default="", help="start:end in bp")
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--max-size", type=int, default=600)
    ap.add_argument("--drop-dups", action="store_true",
                    help="drop flag 1024. On a saturated viral contig a "
                         "duplicate stack piles many pairs on ONE cut site, "
                         "which is exactly what this tool measures, so run it "
                         "both ways.")
    ap.add_argument("--ends", default="both", choices=["both", "left", "right"])
    ap.add_argument("--match-depth", default="auto",
                    help="'auto' (default, smallest sample), an integer, or "
                         "'off'. Depth matching is ON by default here because "
                         "the whole point is a comparison between samples.")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-lag", type=int, default=400)
    ap.add_argument("--top-k", type=int, default=200)
    ap.add_argument("--min-ceiling", type=float, default=0.05,
                    help="below this full-depth ceiling a sample has too little "
                         "depth in the window and its comparisons are NA")
    ap.add_argument("--min-cuts", type=int, default=500,
                    help="a sample needs this many cuts in the window")
    ap.add_argument("--min-sites", type=int, default=50,
                    help="and this many DISTINCT positions carrying one. A "
                         "sample concentrated on a few spikes correlates with "
                         "itself near 1.0 and still says nothing.")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--version", action="version", version=VERSION)
    ap.add_argument("--credit", default="Katharina E. Hayer, co-created with Claude")
    a = ap.parse_args()

    if a.contig_length <= 0 or a.max_size <= 0 or a.max_lag <= 0 or a.top_k <= 0:
        ap.error("--contig-length, --max-size, --max-lag and --top-k must be positive")

    lo, hi = 0, a.contig_length
    if a.region:
        try:
            lo, hi = (int(x) for x in a.region.split(":"))
        except ValueError:
            die("--region must be start:end")
        if not 0 <= lo < hi <= a.contig_length:
            die("--region outside the contig")
    span = hi - lo
    if a.max_lag >= span:
        ap.error("--max-lag must be smaller than the selected window length")
    if span < 10 * a.max_lag:
        sys.stderr.write(
            "NOTE: the window is %d bp and --max-lag is %d; an autocorrelation "
            "at the longer lags will be unstable. Widen the region or lower "
            "--max-lag.\n" % (span, a.max_lag))

    target_n = None
    if a.match_depth.lower() != "off":
        if a.match_depth.lower() == "auto":
            target_n = "auto"
        else:
            try:
                target_n = int(a.match_depth)
            except ValueError:
                die("--match-depth must be 'auto', 'off', or an integer")
            if target_n < 20:
                die("--match-depth below 20 fragments cannot carry the test")

    labels, data = [], []
    for bam in a.bam:
        L, R = frags(bam, a.contig, a.min_mapq, a.max_size, a.samtools, a.drop_dups)
        # a fragment counts for this window if EITHER cut falls inside it
        keep = ((L >= lo) & (L < hi)) | ((R >= lo) & (R < hi))
        labels.append(os.path.basename(bam).replace(".bam", ""))
        data.append((L[keep], R[keep]))

    counts = [len(L) for L, _ in data]

    # which samples carry the window at full depth. auto takes its depth from
    # these, so one thin library cannot thin every other down to itself
    full = [track(L, R, lo, hi, a.ends) for L, R in data]
    carries = [bool(t.sum() >= a.min_cuts and (t > 0).sum() >= a.min_sites)
               for t in full]
    if target_n is not None:
        ok = [c for c, g in zip(counts, carries) if g]
        if not ok:
            die("no sample meets --min-cuts and --min-sites for depth matching")
        if target_n == "auto":
            target_n = min(ok)
        elif target_n > min(ok):
            die("--match-depth %d exceeds the smallest sample carrying the "
                "window (%d fragments); use 'auto' or a smaller value"
                % (target_n, min(ok)))

    rng = np.random.default_rng(a.seed)
    used, tracks, ceils, good = [], [], [], []
    for (L, R), c in zip(data, counts):
        if target_n is not None and c > target_n:
            idx = rng.choice(c, size=target_n, replace=False)
            L, R = L[idx], R[idx]
        t = track(L, R, lo, hi, a.ends)
        used.append(len(L))
        tracks.append(t)
        ceils.append(split_half(L, R, lo, hi, a.ends, rng))
        good.append(bool(t.sum() >= a.min_cuts and (t > 0).sum() >= a.min_sites))

    n = len(labels)
    with open(a.out + ".samples.tsv", "w") as fh:
        fh.write("sample\tfragments_in_window\tfragments_used\tcuts_counted\t"
                 "positions_with_a_cut\tfull_depth_ceiling\tcarries_window\n")
        for i in range(n):
            fh.write("%s\t%d\t%d\t%d\t%d\t%s\t%s\n"
                     % (labels[i], counts[i], used[i], int(tracks[i].sum()),
                        int((tracks[i] > 0).sum()),
                        "NA" if not np.isfinite(ceils[i]) else "%.4f" % ceils[i],
                        "yes" if good[i] else "no"))

    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            r = pearson(tracks[i], tracks[j])
            ci, cj = ceils[i], ceils[j]
            if (good[i] and good[j] and np.isfinite(ci) and np.isfinite(cj)
                    and ci >= a.min_ceiling and cj >= a.min_ceiling):
                dis = r / np.sqrt(ci * cj)
            else:
                dis = float("nan")
            shared, exp, k = top_overlap(tracks[i], tracks[j], a.top_k)
            rows.append((labels[i], labels[j], r, ci, cj, dis, shared, exp, k))

    with open(a.out + ".pairs.tsv", "w") as fh:
        fh.write("sample_a\tsample_b\tpearson\tfull_depth_ceiling_a\t"
                 "full_depth_ceiling_b\t"
                 "disattenuated\ttop_sites_shared\ttop_sites_expected\t"
                 "top_sites_used\tverdict\n")
        for (la, lb, r, ci, cj, dis, shared, exp, k) in rows:
            if not np.isfinite(dis):
                verdict = "TOO LITTLE DATA IN THE WINDOW - no call"
            elif dis >= 0.8:
                verdict = "SAME CUT SITES - pattern is the enzyme"
            elif dis >= 0.4:
                verdict = "PARTLY SHARED - inspect"
            else:
                verdict = "DIFFERENT CUT SITES"
            fh.write("%s\t%s\t%.4f\t%s\t%s\t%s\t%d\t%.1f\t%d\t%s\n"
                     % (la, lb, r,
                        "NA" if not np.isfinite(ci) else "%.4f" % ci,
                        "NA" if not np.isfinite(cj) else "%.4f" % cj,
                        "NA" if not np.isfinite(dis) else "%.4f" % dis,
                        shared, exp, k, verdict))

    # ---- figure: end-track autocorrelation, and the disattenuated matrix
    lags = np.arange(a.max_lag + 1)
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.0, 4.6),
        gridspec_kw={"width_ratios": [1.5, 1.0]})
    cmap = plt.get_cmap("viridis")
    for i in range(n):
        if not good[i]:
            continue
        ax1.plot(lags[1:], autocorr(tracks[i], a.max_lag)[1:], lw=1.1,
                 color=cmap(i / max(1, n - 1)), label=labels[i][:28])
    ax1.axhline(0, lw=0.6, color=GREY)
    ax1.set_xlabel("lag (bp)", fontsize=8, color=INK)
    ax1.set_ylabel("autocorrelation of the cut-site track", fontsize=8, color=INK)
    ax1.set_title("Spacing of the cuts themselves", fontsize=9, color=INK, loc="left")
    ax1.tick_params(labelsize=7, colors=MUTED)
    ax1.legend(fontsize=6, frameon=False, ncol=2)

    M = np.full((n, n), np.nan)
    for (la, lb, r, ci, cj, dis, shared, exp, k) in rows:
        i, j = labels.index(la), labels.index(lb)
        M[i, j] = M[j, i] = dis
    for i in range(n):
        # a sample that does not carry the window gets no diagonal either:
        # drawing 1.0 there would imply a result it has not earned
        M[i, i] = 1.0 if good[i] else np.nan
    im = ax2.imshow(M, vmin=0, vmax=1, cmap="magma")
    ax2.set_xticks(range(n)); ax2.set_yticks(range(n))
    ax2.set_xticklabels([l[:18] for l in labels], rotation=90, fontsize=6)
    ax2.set_yticklabels([l[:18] for l in labels], fontsize=6)
    ax2.set_title("Disattenuated correlation of cut sites", fontsize=9,
                  color=INK, loc="left")
    cb = fig.colorbar(im, ax=ax2, pad=0.02)
    cb.ax.tick_params(labelsize=6, colors=MUTED)

    bits = ["%s %d:%d" % (a.contig, lo, hi),
            "duplicates removed" if a.drop_dups else "duplicates KEPT",
            "%s ends" % a.ends]
    if target_n is not None:
        bits.append("thinned to %d fragments" % target_n)
    fig.suptitle("Fragment-end control: do these samples cut in the same "
                 "places?  [%s]" % "; ".join(bits),
                 fontsize=11, color=INK, x=0.012, ha="left")
    fig.text(0.012, 0.005,
             "Near 1.0 means the two samples cut in the same places, so a "
             "regular pattern built from these fragments is the enzyme and the "
             "sequence, not the biology. Correlations are divided by each "
             "sample's own estimated full-depth ceiling, because depth alone "
             "lowers a raw correlation.   " + a.credit,
             fontsize=6.5, color=GREY, wrap=True)
    fig.tight_layout(rect=[0, 0.04, 1, 0.94])
    for ext in ("png", "pdf"):
        fig.savefig("%s.%s" % (a.out, ext), dpi=160)

    print("Wrote %s.samples.tsv, %s.pairs.tsv, %s.png and %s.pdf"
          % (a.out, a.out, a.out, a.out))
    print("window %s:%d-%d  %s  %s ends%s"
          % (a.contig, lo, hi,
             "duplicates removed" if a.drop_dups else "duplicates kept", a.ends,
             "  thinned to %d fragments" % target_n if target_n is not None else ""))
    for i in range(n):
        print("  %-40s %7d fragments  %6d cuts on %5d positions  "
              "ceiling %s%s"
              % (labels[i], used[i], int(tracks[i].sum()),
                 int((tracks[i] > 0).sum()),
                 "NA" if not np.isfinite(ceils[i]) else "%.3f" % ceils[i],
                 "" if good[i] else "   <- does not carry the window"))
    print()
    for (la, lb, r, ci, cj, dis, shared, exp, k) in rows:
        print("  %-26s vs %-26s r=%.3f  disatt=%s  top%d shared %d (chance %.1f)"
              % (la[:26], lb[:26], r,
                 "NA   " if not np.isfinite(dis) else "%.3f" % dis,
                 k, shared, exp))


if __name__ == "__main__":
    main()
