#!/usr/bin/env python3
# =============================================================================
# repeat_overlap.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-11-30
#
# Asks one question of a peak set that is about to be (or has been) given to
# HOMER: are the motifs it reports coming from one repeat family?
#
# A de novo motif that sits inside an interspersed repeat is found many times
# over, once per conserved stretch of the repeat consensus, and reads like
# several independent motifs. This script
#
#   1. resizes peaks and background to the windows HOMER actually scans
#      (centre +/- size/2, or the peak as given),
#   2. counts, per repeat class / family / name, how many target windows and
#      how many background windows overlap it,
#   3. reports the ratio and a one-sided hypergeometric p value with a
#      Benjamini-Hochberg q value,
#   4. optionally writes the peak set AND the background with the flagged
#      repeats removed, so HOMER can be rerun on both.
#
# The background is filtered by the same rule as the targets on purpose:
# removing a repeat from the targets alone would make every sequence feature
# of that repeat look depleted, which is a new artefact, not a control.
#
# Read the ratio, not the p value. With tens of thousands of targets and
# millions of background windows a 1.1-fold difference reaches p < 1e-50.
#
# Standard library only, so it runs in a bare python container.
# =============================================================================

import argparse
import gzip
import math
import os
import re
import sys
from array import array
from bisect import bisect_left
from collections import defaultdict

VERSION = "1.0.0"


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


# -----------------------------------------------------------------------------
# Repeat annotation
# -----------------------------------------------------------------------------

def split_bed_name(name):
    """BED name -> (repName, repClass, repFamily).

    Understands 'AluSx#SINE/Alu' and 'AluSx|SINE|Alu'. A bare name carries no
    class or family, so the name stands in for the family and the class is NA.
    """
    if "#" in name:
        rep, rest = name.split("#", 1)
        if "/" in rest:
            cls, fam = rest.split("/", 1)
        else:
            cls, fam = rest, rest
        return rep, cls, fam
    if name.count("|") == 2:
        rep, cls, fam = name.split("|")
        return rep, cls, fam
    return name, "NA", name


def parse_repeat_line(line):
    """Return (chrom, start, end, repName, repClass, repFamily) or None.

    Three formats are recognised per line:
      UCSC rmsk.txt        17 tab columns, 0-based start
      RepeatMasker .out    whitespace columns, 1-based start, class/family
      BED4+                name parsed by split_bed_name
    """
    if not line.strip():
        return None
    tabs = line.rstrip("\n").split("\t")
    if (len(tabs) >= 13 and tabs[9] in ("+", "-")
            and tabs[6].isdigit() and tabs[7].isdigit()):
        return (tabs[5], int(tabs[6]), int(tabs[7]), tabs[10], tabs[11], tabs[12])
    ws = line.split()
    if (len(ws) >= 11 and ws[0].isdigit() and ws[8] in ("+", "C")
            and ws[5].isdigit() and ws[6].isdigit()):
        cf = ws[10]
        if "/" in cf:
            cls, fam = cf.split("/", 1)
        else:
            cls, fam = cf, cf
        return (ws[4], int(ws[5]) - 1, int(ws[6]), ws[9], cls, fam)
    if len(tabs) >= 4 and tabs[1].isdigit() and tabs[2].isdigit():
        rep, cls, fam = split_bed_name(tabs[3])
        return (tabs[0], int(tabs[1]), int(tabs[2]), rep, cls, fam)
    return None


class RepeatIndex(object):
    """Per-contig sorted interval arrays with a running maximum of the ends."""

    def __init__(self):
        self.triples = []            # id -> (name, class, family)
        self._triple_id = {}
        self._raw = defaultdict(lambda: (array("l"), array("l"), array("i")))
        self.idx = {}
        self.n = 0
        self.skipped = 0

    def add(self, chrom, start, end, name, cls, fam):
        key = (name, cls, fam)
        tid = self._triple_id.get(key)
        if tid is None:
            tid = len(self.triples)
            self._triple_id[key] = tid
            self.triples.append(key)
        st, en, ids = self._raw[chrom]
        st.append(start)
        en.append(end)
        ids.append(tid)
        self.n += 1

    def finish(self):
        for chrom, (st, en, ids) in self._raw.items():
            is_sorted = all(st[i] <= st[i + 1] for i in range(len(st) - 1))
            if not is_sorted:
                order = sorted(range(len(st)), key=st.__getitem__)
                st = array("l", (st[i] for i in order))
                en = array("l", (en[i] for i in order))
                ids = array("i", (ids[i] for i in order))
            pm = array("l")
            cur = -1
            for e in en:
                if e > cur:
                    cur = e
                pm.append(cur)
            self.idx[chrom] = (st, en, ids, pm)
        self._raw = None

    def overlaps(self, chrom, start, end, min_ov):
        """Set of triple ids whose interval overlaps [start, end) enough."""
        hit = self.idx.get(chrom)
        if hit is None:
            return ()
        st, en, ids, pm = hit
        i = bisect_left(st, end) - 1
        found = None
        wlen = end - start
        while i >= 0 and pm[i] > start:
            e = en[i]
            if e > start:
                s = st[i]
                ov = (e if e < end else end) - (s if s > start else start)
                # a repeat or window shorter than min_ov can still count,
                # provided it is covered completely
                need = min(min_ov, e - s, wlen)
                if ov >= need and ov > 0:
                    if found is None:
                        found = set()
                    found.add(ids[i])
            i -= 1
        return found if found is not None else ()


def load_repeats(path):
    rep = RepeatIndex()
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            rec = parse_repeat_line(line)
            if rec is None:
                rep.skipped += 1
                continue
            if rec[2] <= rec[1]:
                rep.skipped += 1
                continue
            rep.add(*rec)
    if rep.n == 0:
        die("no repeat intervals could be read from %s. Expected UCSC rmsk.txt(.gz), "
            "RepeatMasker .out, or BED4 with name 'repName#class/family'." % path)
    rep.finish()
    return rep


# -----------------------------------------------------------------------------
# Peaks
# -----------------------------------------------------------------------------

def read_bed(path):
    """Yield (chrom, start, end, original_line) for every interval line."""
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                s = int(f[1])
                e = int(f[2])
            except ValueError:
                continue
            yield f[0], s, e, line if line.endswith("\n") else line + "\n"


def window(start, end, size):
    """The region HOMER scans for -size <size>."""
    if size is None:
        return start, end
    centre = (start + end) // 2
    half = size // 2
    s = centre - half
    if s < 0:
        s = 0
    return s, centre + half


# -----------------------------------------------------------------------------
# Statistics
# -----------------------------------------------------------------------------

def log_choose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k, big_n, big_k, n):
    """P(X >= k), X ~ Hypergeometric(population big_n, successes big_k, draws n)."""
    lo = max(0, n - (big_n - big_k))
    hi = min(big_k, n)
    if k <= lo:
        return 1.0
    if k > hi:
        return 0.0
    log_p = log_choose(big_k, k) + log_choose(big_n - big_k, n - k) - log_choose(big_n, n)
    term = 1.0
    total = 1.0
    j = k
    while j < hi:
        term *= float(big_k - j) * float(n - j) / (float(j + 1) * float(big_n - big_k - n + j + 1))
        total += term
        j += 1
        if term < total * 1e-17:
            break
    log_total = log_p + math.log(total)
    if log_total >= 0:
        return 1.0
    return math.exp(log_total) if log_total > -745 else 0.0


def benjamini_hochberg(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [1.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        val = min(prev, pvals[i] * m / rank)
        q[i] = val
        prev = val
    return q


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

LEVELS = ("class", "family", "name")


def labels_for(triple):
    name, cls, fam = triple
    return {"class": cls, "family": cls + "/" + fam, "name": name}


def count_set(path, rep, size, min_ov, keep_hits):
    """Scan one BED. Returns (n_windows, counts{level:{label:n}}, n_any,
    per_peak hits or None, n_off_annotation)."""
    counts = {lv: defaultdict(int) for lv in LEVELS}
    lab_cache = {}
    hits = [] if keep_hits else None
    n = 0
    n_any = 0
    n_off = 0
    for chrom, s, e, line in read_bed(path):
        n += 1
        if chrom not in rep.idx:
            n_off += 1
        ws, we = window(s, e, size)
        tids = rep.overlaps(chrom, ws, we, min_ov)
        if tids:
            n_any += 1
            key = frozenset(tids)
            labs = lab_cache.get(key)
            if labs is None:
                labs = {lv: set() for lv in LEVELS}
                for t in tids:
                    for lv, lab in labels_for(rep.triples[t]).items():
                        labs[lv].add(lab)
                lab_cache[key] = labs
            for lv in LEVELS:
                c = counts[lv]
                for lab in labs[lv]:
                    c[lab] += 1
        if keep_hits:
            hits.append((chrom, s, e, line, tids))
    return n, counts, n_any, hits, n_off


def fmt_p(p):
    return "%.3g" % p


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--peaks", required=True)
    ap.add_argument("--background", default=None,
                    help="background BED as given to findMotifsGenome.pl -bg; omit for none")
    ap.add_argument("--repeats", required=True,
                    help="UCSC rmsk.txt(.gz), RepeatMasker .out(.gz) or BED4(.gz)")
    ap.add_argument("--size", default="200",
                    help="HOMER -size: an integer, or 'given' for the peak as is")
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--filter", default="auto",
                    help="auto | none | a regular expression that must match a whole "
                         "repName, repFamily, repClass or class/family")
    ap.add_argument("--min-ratio", type=float, default=1.5)
    ap.add_argument("--min-pct", type=float, default=1.0)
    ap.add_argument("--max-q", type=float, default=0.05)
    ap.add_argument("--min-overlap", type=int, default=10,
                    help="bp of overlap for a window to count as carrying a repeat")
    ap.add_argument("--min-remaining", type=int, default=100,
                    help="do not write a filtered peak set smaller than this")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    if a.size == "given":
        size = None
    else:
        try:
            size = int(a.size)
        except ValueError:
            die("--size must be an integer or 'given', got %r" % a.size)
        if size <= 0:
            die("--size must be positive")
    if a.min_overlap < 1:
        die("--min-overlap must be at least 1")

    rep = load_repeats(a.repeats)

    n_t, c_t, any_t, hits, off_t = count_set(a.peaks, rep, size, a.min_overlap, True)
    if n_t == 0:
        die("no intervals in %s" % a.peaks)
    if off_t == n_t:
        peak_contigs = sorted(set(h[0] for h in hits))[:5]
        rep_contigs = sorted(rep.idx)[:5]
        die("none of the %d peaks is on a contig present in the repeat annotation. "
            "Peak contigs start %s; annotation contigs start %s. Check the genome "
            "build and the chr prefix." % (n_t, peak_contigs, rep_contigs))

    have_bg = bool(a.background) and os.path.basename(a.background) != "NO_FILE"
    n_b = 0
    c_b = {lv: {} for lv in LEVELS}
    any_b = 0
    off_b = 0
    if have_bg:
        n_b, c_b, any_b, _, off_b = count_set(a.background, rep, size, a.min_overlap, False)
        if n_b == 0:
            die("background %s has no intervals" % a.background)

    # ---- table ---------------------------------------------------------------
    rows = []
    for lv in LEVELS:
        labs = sorted(set(c_t[lv]) | set(c_b[lv]))
        ps = []
        part = []
        for lab in labs:
            kt = c_t[lv].get(lab, 0)
            kb = c_b[lv].get(lab, 0)
            pct_t = 100.0 * kt / n_t
            if have_bg:
                pct_b = 100.0 * kb / n_b
                ratio = (pct_t / pct_b) if kb > 0 else float("inf") if kt > 0 else float("nan")
                p = hypergeom_sf(kt, n_t + n_b, kt + kb, n_t)
            else:
                pct_b = float("nan")
                ratio = float("nan")
                p = float("nan")
            ps.append(p)
            part.append([lv, lab, kt, pct_t, kb, pct_b, ratio, p])
        qs = benjamini_hochberg(ps) if have_bg and ps else [float("nan")] * len(ps)
        for r, q in zip(part, qs):
            r.append(q)
            rows.append(r)

    # ---- which repeats to remove ----------------------------------------------
    mode = a.filter
    flagged_rows = set()          # (level, label)
    note = ""
    if mode == "none":
        note = "filter none: report only"
    elif mode == "auto":
        if not have_bg:
            note = ("filter auto needs a background to judge enrichment and none was "
                    "given (HOMER genomic background mode): report only")
        else:
            for r in rows:
                lv, lab, kt, pct_t, kb, pct_b, ratio, p, q = r
                if lv == "family" and q <= a.max_q and ratio >= a.min_ratio and pct_t >= a.min_pct:
                    flagged_rows.add((lv, lab))
            if not flagged_rows:
                note = ("filter auto: no family reached q <= %g, ratio >= %g and >= %g%% "
                        "of targets" % (a.max_q, a.min_ratio, a.min_pct))
    else:
        try:
            rx = re.compile(mode)
        except re.error as exc:
            die("--filter is not 'auto', 'none' or a valid regular expression: %s" % exc)
        for r in rows:
            lv, lab = r[0], r[1]
            cand = [lab]
            if lv == "family" and "/" in lab:
                cand.append(lab.split("/", 1)[1])
            if any(rx.fullmatch(c) for c in cand):
                flagged_rows.add((lv, lab))
        if not flagged_rows:
            note = "filter %r matched no repeat name, family or class seen in this data" % mode

    flagged_tids = set()
    if flagged_rows:
        for tid, triple in enumerate(rep.triples):
            labs = labels_for(triple)
            if any((lv, labs[lv]) in flagged_rows for lv in LEVELS):
                flagged_tids.add(tid)

    # A row is removed "yes" when every repeat under that label goes, "partly"
    # when only some do (class SINE when the family SINE/MIR is flagged), so a
    # name is not shown as kept when its family took it out.
    lab_all = defaultdict(int)
    lab_gone = defaultdict(int)
    for tid, triple in enumerate(rep.triples):
        for lv, lab in labels_for(triple).items():
            lab_all[(lv, lab)] += 1
            if tid in flagged_tids:
                lab_gone[(lv, lab)] += 1

    def removed_state(key):
        gone = lab_gone.get(key, 0)
        if gone == 0:
            return "no"
        return "yes" if gone == lab_all[key] else "partly"

    # ---- outputs ---------------------------------------------------------------
    with open(a.prefix + ".repeat_enrichment.tsv", "w") as out:
        out.write("level\trepeat\tn_target\tpct_target\tn_background\tpct_background\t"
                  "ratio\tp_enrich\tq_enrich\tremoved\n")
        order = {lv: i for i, lv in enumerate(LEVELS)}
        rows.sort(key=lambda r: (order[r[0]], -r[2], r[1]))
        for lv, lab, kt, pct_t, kb, pct_b, ratio, p, q in rows:
            if have_bg:
                tail = "%d\t%.3f\t%s\t%s\t%s" % (
                    kb, pct_b,
                    "NA" if ratio != ratio else ("inf" if ratio == float("inf") else "%.3f" % ratio),
                    fmt_p(p), fmt_p(q))
            else:
                tail = "NA\tNA\tNA\tNA\tNA"
            out.write("%s\t%s\t%d\t%.3f\t%s\t%s\n" % (
                lv, lab, kt, pct_t, tail, removed_state((lv, lab))))

    kept = []
    n_removed = 0
    with open(a.prefix + ".peak_repeats.tsv", "w") as out:
        out.write("chrom\tstart\tend\twindow_start\twindow_end\trepeat_names\t"
                  "repeat_families\tremoved\n")
        for chrom, s, e, line, tids in hits:
            ws, we = window(s, e, size)
            names = sorted(set(rep.triples[t][0] for t in tids))
            fams = sorted(set(rep.triples[t][1] + "/" + rep.triples[t][2] for t in tids))
            gone = bool(flagged_tids) and any(t in flagged_tids for t in tids)
            if gone:
                n_removed += 1
            else:
                kept.append(line)
            out.write("%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\n" % (
                chrom, s, e, ws, we, ",".join(names) or ".", ",".join(fams) or ".",
                "yes" if gone else "no"))

    rerun = False
    bg_kept = 0
    bg_removed = 0
    if flagged_tids and n_removed == 0:
        note = "the flagged repeats overlap no peak: nothing to remove"
    elif flagged_tids and len(kept) < a.min_remaining:
        note = ("removing the flagged repeats leaves %d peaks, below --min-remaining %d: "
                "no filtered set written" % (len(kept), a.min_remaining))
    elif flagged_tids:
        rerun = True
        with open(a.prefix + ".norepeat.bed", "w") as out:
            out.writelines(kept)
        os.makedirs("norepeat_bg", exist_ok=True)
        if have_bg:
            with open(os.path.join("norepeat_bg", a.prefix + ".norepeat_background.bed"), "w") as out:
                for chrom, s, e, line in read_bed(a.background):
                    ws, we = window(s, e, size)
                    tids = rep.overlaps(chrom, ws, we, a.min_overlap)
                    if tids and any(t in flagged_tids for t in tids):
                        bg_removed += 1
                    else:
                        bg_kept += 1
                        out.write(line)
            if bg_kept < 5 * len(kept):
                note = ("WARNING: filtered background has %d regions against %d peaks "
                        "(under 5x); HOMER may fail or be unstable" % (bg_kept, len(kept)))
        else:
            # Sentinel understood by HOMER_FINDMOTIFSGENOME: use HOMER's own
            # genomic background. That background is NOT repeat-filtered.
            open(os.path.join("norepeat_bg", "NO_FILE"), "w").close()
            note = ("WARNING: no background file, so the rerun uses HOMER's genomic "
                    "background, which still contains the removed repeats. Motifs of "
                    "those repeats will look depleted for that reason alone.")

    with open(a.prefix + ".repeat_overlap.log", "w") as out:
        def w(k, v):
            out.write("%-28s: %s\n" % (k, v))
        w("repeat_overlap.py", VERSION)
        w("peaks", a.peaks)
        w("background", a.background if have_bg else "none")
        w("repeats", a.repeats)
        w("repeat intervals read", rep.n)
        w("repeat lines skipped", rep.skipped)
        w("window", "peak as given" if size is None else "centre +/- %d bp" % (size // 2))
        w("min overlap (bp)", a.min_overlap)
        w("target windows", n_t)
        w("targets off annotation", "%d (contigs absent from the repeat file, e.g. viral)" % off_t)
        w("targets with any repeat", "%d (%.2f%%)" % (any_t, 100.0 * any_t / n_t))
        if have_bg:
            w("background windows", n_b)
            w("background off annotation", off_b)
            w("background with any repeat", "%d (%.2f%%)" % (any_b, 100.0 * any_b / n_b))
        w("filter", mode)
        if mode == "auto":
            w("auto thresholds", "q <= %g, ratio >= %g, pct_target >= %g" % (
                a.max_q, a.min_ratio, a.min_pct))
        w("repeats removed", ", ".join("%s:%s" % x for x in sorted(flagged_rows)) or "none")
        w("peaks removed", "%d of %d (%.2f%%)" % (n_removed, n_t, 100.0 * n_removed / n_t))
        if rerun:
            w("peaks kept", len(kept))
            if have_bg:
                w("background removed", "%d of %d" % (bg_removed, n_b))
                w("background kept", bg_kept)
        w("HOMER rerun", "yes" if rerun else "no")
        if note:
            w("note", note)
    with open(a.prefix + ".repeat_overlap.log") as fh:
        sys.stderr.write(fh.read())


if __name__ == "__main__":
    main()
