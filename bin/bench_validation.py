#!/usr/bin/env python3
# =============================================================================
# bench_validation.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.2.0
# Date:    2026-12-06
#
# Lists and genome tracks for follow-up at the bench (qPCR primers, pilot
# reference sets). It selects and reports; it runs no new statistics.
#
# For every DESeq2 contrast (treatment against control):
#   increased_in_<treatment>.tsv/.bed       peaks that went up, with where they are
#   decreased_in_<treatment>.tsv/.bed       the mirror list
#   target_genes_increased_in_<treatment>.tsv   the same peaks, one row per gene
#   reproducible_<control>_peaks_with_change.tsv  reliable control peaks and what
#                                           the treatment does there
#   tracks_*.pdf                            one page per locus, all replicates
# For every target group with two or more replicates:
#   reproducible_peaks/<group>.reproducible_peaks.tsv/.bed (+ tracks)
#
# Definitions
#   increased     padj below --padj and log2 fold change above 0 in the DESeq2
#                 run with median-of-ratios size factors, with spike-in size
#                 factors, or both. The column significant_under says which.
#                 A peak that is significant with spike-in size factors ONLY may
#                 be part of a shift shared by all peaks, which these data
#                 cannot tell apart from a difference in background.
#   reproducible  called in at least two replicates of the group AND above the
#                 paired control replicate in each of them. Peaks called in
#                 every replicate come first.
#   priority      1  significant with median-of-ratios size factors, replicates
#                    agree, called in every treatment replicate
#                 2  significant with spike-in size factors only, replicates
#                    agree, called in every treatment replicate
#                 3  significant, but one of the conditions above fails
#                 The caution column says what fails.
#
# The pipeline pairs each target replicate with ONE control replicate (same
# replicate number); the same pairing is used here.
#
# Input : multiBamSummary raw counts over the merged peaks, the merged peaks
#         table, the samplesheet, DESeq2 result files (optional), a GTF, and
#         bigWig files (optional; tracks need pyBigWig and matplotlib).
# Usage : bench_validation.py --counts X.tab --presence merged_peaks_table.txt \
#             --samplesheet s.csv --gtf genes.gtf --deseq *_results*.csv \
#             --size-factors *_size_factors.tsv --bigwigs *.bigWig --outdir DIR
# Only standard ASCII characters are used in this file.
# =============================================================================

import argparse
import csv
import gzip
import math
import os
import re
import sys
from bisect import bisect_left

import numpy as np

VERSION = "1.2.0"
MIN_FONT = 12
INK = "#1A1A1A"
MUTED = "#555555"
TREAT_COLOUR = "#7A3E9D"
CONTROL_COLOUR = "#2E8B57"
IGG_COLOUR = "#8A8A8A"
PEAK_SPAN = "#F1E9A6"
LABEL_KEYS = ("gene_name", "gene", "Name", "locus_tag", "gene_id", "ID")


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def warn(msg):
    sys.stderr.write("WARNING: " + msg + "\n")


def safe(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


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
    """merged_peaks_table.txt -> {(chr,start,end): set(sample)}."""
    out = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        cols = {}
        for i, h in enumerate(header):
            if h in ("PeakID", "Chr", "Start", "End", "Length", "Total"):
                continue
            match = [s for s in samples if h == s or h.startswith(s + ".")]
            if match:
                cols[i] = max(match, key=len)
        if not cols:
            die("%s: none of its sample columns match the count table" % path)
        ic, i_s, ie = header.index("Chr"), header.index("Start"), header.index("End")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out[(f[ic], int(f[i_s]), int(f[ie]))] = set(cols[i] for i in cols if f[i] == "1")
    return out, set(cols.values())


def read_design(path, samples):
    """samplesheet -> group per sample, control group per group."""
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


def read_deseq(path):
    """DESeq2 results csv -> {(chr,start,end): (log2fc, padj, stat)}."""
    out = {}
    with open(path, newline="") as fh:
        for rec in csv.DictReader(fh):
            try:
                key = (rec["chrom"], int(float(rec["start"])), int(float(rec["end"])))
            except (KeyError, ValueError):
                continue
            def num(k):
                v = rec.get(k, "NA")
                try:
                    return float(v)
                except (TypeError, ValueError):
                    return float("nan")
            out[key] = (num("log2FoldChange"), num("padj"), num("stat"))
    return out


def read_interaction(path):
    """<contrast>_enrichment_interaction.csv -> {(chr,start,end): (log2fc, padj, control_reads)}.
    The change in enrichment OVER THE CONTROL ANTIBODY between the two conditions."""
    out = {}
    with open(path, newline="") as fh:
        for rec in csv.DictReader(fh):
            try:
                key = (rec["chrom"], int(float(rec["start"])), int(float(rec["end"])))
            except (KeyError, ValueError):
                continue
            def num(k):
                try:
                    return float(rec.get(k, "NA"))
                except (TypeError, ValueError):
                    return float("nan")
            out[key] = (num("log2FoldChange"), num("padj"), num("control_antibody_reads"))
    return out


def read_size_factors(path):
    """<contrast>_size_factors.tsv -> ({sample: sf_spikein}, {sample: sf_median})."""
    sp, md = {}, {}
    with open(path, newline="") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            try:
                sp[rec["sample"]] = float(rec["size_factor_spikein"])
                md[rec["sample"]] = float(rec["size_factor_median_ratio"])
            except (KeyError, ValueError):
                continue
    return sp, md


def read_gtf(path):
    """One pass: gene spans (from gene lines, or built from exons) and exons.
    Returns {chrom: sorted [(start, end, strand, name, gene_id)]} (1-based, closed)
    and {gene_id: [(start, end)]} exon blocks."""
    genes, exons = {}, {}
    rx = re.compile(r'(\S+)\s+"([^"]*)"')
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            attr = dict(rx.findall(f[8]))
            gid = attr.get("gene_id") or attr.get("ID")
            if not gid:
                continue
            try:
                s, e = int(f[3]), int(f[4])
            except ValueError:
                continue
            label = next((attr[k] for k in LABEL_KEYS if attr.get(k)), gid)
            g = genes.get(gid)
            if f[2] == "gene":
                genes[gid] = [f[0], s, e, f[6], label, True]
            else:
                exons.setdefault(gid, []).append((s, e))
                if g is None:
                    genes[gid] = [f[0], s, e, f[6], label, False]
                elif not g[5]:
                    g[1], g[2] = min(g[1], s), max(g[2], e)
    by_chrom = {}
    for gid, (c, s, e, strand, label, _) in genes.items():
        by_chrom.setdefault(c, []).append((s, e, strand, label, gid))
    for c in by_chrom:
        by_chrom[c].sort()
    return by_chrom, exons


class Annotator(object):
    """Nearest transcription start site (of the gene span) and gene overlap."""

    def __init__(self, by_chrom, promoter_bp):
        self.by_chrom = by_chrom
        self.promoter_bp = promoter_bp
        self.tss = {}
        for c, gl in by_chrom.items():
            t = sorted(((g[0] if g[2] != "-" else g[1]), g[2], g[3]) for g in gl)
            self.tss[c] = ([x[0] for x in t], t)
        self.max_len = {c: max(g[1] - g[0] for g in gl) for c, gl in by_chrom.items()}
        self.starts = {c: [g[0] for g in gl] for c, gl in by_chrom.items()}

    def chrom(self, c):
        if c in self.by_chrom:
            return c
        if c == "HSV17" and "HSV" in self.by_chrom:      # same alias as deseq2_peak_analysis.R
            return "HSV"
        return None

    def overlapping(self, c, s, e):
        """Genes overlapping the 1-based closed interval s..e."""
        c = self.chrom(c)
        if c is None:
            return []
        gl, st = self.by_chrom[c], self.starts[c]
        lo = bisect_left(st, s - self.max_len[c])
        hi = bisect_left(st, e + 1)
        return [g for g in gl[lo:hi] if g[1] >= s and g[0] <= e]

    def annotate(self, c, start0, end):
        """BED interval -> (gene, strand, distance to TSS, location).
        Distance is from the peak midpoint, negative upstream of the TSS."""
        cc = self.chrom(c)
        if cc is None:
            return "NA", ".", "NA", "no gene annotation on this contig"
        mid = (start0 + 1 + end) // 2
        pos, t = self.tss[cc]
        i = bisect_left(pos, mid)
        best = None
        for j in (i - 1, i):
            if 0 <= j < len(t):
                d = mid - t[j][0]
                if best is None or abs(d) < abs(best[0]):
                    best = (d, t[j][1], t[j][2])
        d, strand, name = best
        if strand == "-":
            d = -d
        over = self.overlapping(c, start0 + 1, end)
        if abs(d) <= self.promoter_bp:
            loc = "promoter (within %d bp of the TSS)" % self.promoter_bp
        elif over:
            names = sorted(set(g[3] for g in over))
            loc = "gene body (%s)" % ", ".join(names[:3]) + (" ..." if len(names) > 3 else "")
        else:
            loc = "intergenic"
        return name, strand, d, loc


# -----------------------------------------------------------------------------
# selection
# -----------------------------------------------------------------------------

def paired_control(sample, controls):
    """Same pairing as the peak caller: control replicate with the same number."""
    if not controls:
        return None
    m = re.search(r"_R(\d+)(?:_T\d+)?$", sample)
    r = int(m.group(1)) if m else 1
    for c in controls:
        mc = re.search(r"_R(\d+)(?:_T\d+)?$", c)
        if mc and int(mc.group(1)) == r:
            return c
    return controls[(r - 1) % len(controls)]


class Data(object):
    pass


def score_vs_control(d, s, ctl):
    """(t - c) / sqrt(t + c + 1) in count equivalents: difference to the paired
    control over its Poisson error. A plain ratio favours low-count loci."""
    t = d.cpm[:, d.idx[s]] * d.scale
    c = d.cpm[:, d.idx[ctl]] * d.scale if ctl else np.zeros(len(d.keys))
    return (t - c) / np.sqrt(t + c + 1.0)


def reproducible_rows(d, g):
    """Peaks called in >= 2 replicates of g and above the paired control in each."""
    ms = [s for s in sorted(d.members[g]) if s in d.called]
    if len(ms) < 2:
        return None, ms
    cs = sorted(d.members.get(d.ctrl_of_group.get(g, ""), []))
    ctl = {s: paired_control(s, cs) for s in ms}
    cv = np.column_stack([d.cv[s] for s in ms])
    z = np.column_stack([score_vs_control(d, s, ctl[s]) for s in ms])
    n_called = cv.sum(axis=1)
    zc = np.where(cv, z, np.inf)                       # judged in the replicates that called it
    keep = (n_called >= 2) & (zc.min(axis=1) > 0)
    t_mean = np.mean([d.cpm[:, d.idx[s]] for s in ms], axis=0)
    cc = sorted(set(c for c in ctl.values() if c))
    c_mean = np.mean([d.cpm[:, d.idx[c]] for c in cc], axis=0) if cc else np.zeros(len(d.keys))
    bg = float(c_mean.mean()) if cc else 0.0
    half = 0.5 / d.scale
    rows = []
    for i in np.where(keep)[0]:
        zmin = float(z[i][cv[i]].min())
        rows.append(dict(
            i=int(i), n_called=int(n_called[i]), n_reps=len(ms), min_score=zmin,
            target_cpm=float(t_mean[i]), control_cpm=float(c_mean[i]),
            fold=((t_mean[i] + half) / (c_mean[i] + half)) if cc else float("nan"),
            high_bg=bool(cc and bg > 0 and c_mean[i] > 3.0 * bg),
            per_rep=[(s, float(d.cpm[i, d.idx[s]]), bool(cv[i][k])) for k, s in enumerate(ms)]))
    rows.sort(key=lambda r: (-(r["n_called"] == r["n_reps"]), -r["min_score"]))
    return rows, ms


def contrast_rows(d, treat, ctrl, res_med, res_spk, sf_spk, sf_med, padj_cut, res_int=None,
                  min_control=10, interaction_padj=0.05):
    """One dict per peak that is significant under either normalisation."""
    tm = [s for s in sorted(d.members.get(treat, []))]
    cm = [s for s in sorted(d.members.get(ctrl, []))]
    t_igg = sorted(d.members.get(d.ctrl_of_group.get(treat, ""), []))
    c_igg = sorted(d.members.get(d.ctrl_of_group.get(ctrl, ""), []))
    same_igg = set(t_igg) == set(c_igg)
    lib_norm = d.cpm
    def norm(sf):
        if not sf or any(s not in sf for s in tm + cm):
            return None
        return {s: d.counts[:, d.idx[s]] / sf[s] for s in tm + cm}
    n_med, n_spk = norm(sf_med), norm(sf_spk)
    cpm_fallback = {s: lib_norm[:, d.idx[s]] for s in tm + cm}
    tctl = {s: paired_control(s, t_igg) for s in tm}
    zt = {s: score_vs_control(d, s, tctl[s]) for s in tm}
    igg_all = sorted(set(t_igg) | set(c_igg))
    igg_mean = np.mean([d.cpm[:, d.idx[s]] for s in igg_all], axis=0) if igg_all else None
    igg_bg = float(igg_mean.mean()) if igg_all else 0.0
    rows = []
    for i, key in enumerate(d.keys):
        m = res_med.get(key) if res_med else None
        sp = res_spk.get(key) if res_spk else None
        sig_m = bool(m and m[1] == m[1] and m[1] < padj_cut)
        sig_s = bool(sp and sp[1] == sp[1] and sp[1] < padj_cut)
        if not (sig_m or sig_s):
            continue
        lead = m if sig_m else sp
        if lead[0] != lead[0] or lead[0] == 0:
            continue
        up = lead[0] > 0
        nv = (n_med if sig_m else n_spk) or cpm_fallback
        tv = [float(nv[s][i]) for s in tm]
        cvl = [float(nv[s][i]) for s in cm]
        agree = (min(tv) > max(cvl)) if up else (max(tv) < min(cvl))
        nt = sum(1 for s in tm if s in d.called and d.cv[s][i])
        nc = sum(1 for s in cm if s in d.called and d.cv[s][i])
        above = all(zt[s][i] > 0 for s in tm) if tm else False
        caution = []
        if not sig_m:
            caution.append("spike-in size factors only: may be part of a shift shared by all peaks")
        if not agree:
            caution.append("replicates overlap between the two groups")
        focus_n, focus_tot, focus_name = (nt, len(tm), treat) if up else (nc, len(cm), ctrl)
        if focus_n < focus_tot:
            caution.append("called in %d of %d %s replicates" % (focus_n, focus_tot, focus_name))
        if up and not above:
            caution.append("not above the paired control in every %s replicate" % treat)
        igg_t = igg_c = float("nan")
        if t_igg and c_igg and not same_igg:
            igg_t = float(np.mean([d.cpm[i, d.idx[s]] for s in t_igg]))
            igg_c = float(np.mean([d.cpm[i, d.idx[s]] for s in c_igg]))
            reads = sum(d.counts[i, d.idx[s]] for s in igg_all)
            hi, lo = (igg_t, igg_c) if up else (igg_c, igg_t)
            if reads >= 10 and hi > 2.0 * lo:
                caution.append("the control antibody changes the same way at this peak")
        if igg_all and igg_bg > 0 and igg_mean[i] > 3.0 * igg_bg:
            caution.append("high control signal: a high-background region")
        # The change in enrichment over the control antibody. A peak that rises
        # only because the whole library rose cancels here, so this is the column
        # that separates a real change from a background shift.
        ix = res_int.get(key) if res_int else None
        if ix is not None:
            i_lfc, i_padj, i_ctrl = ix
            if i_padj == i_padj and i_padj < interaction_padj and (i_lfc > 0) == up:
                survives = "yes"
            elif i_ctrl == i_ctrl and i_ctrl < min_control:
                survives = "untestable"
                caution.append("too few control-antibody reads to test the change in enrichment")
            elif i_padj != i_padj:
                survives = "untestable"
                caution.append("the change in enrichment over the control antibody could not be tested here")
            else:
                survives = "not_shown"
                caution.append("the rise in enrichment over the control antibody is not significant here")
        else:
            survives = "NA"
            i_lfc = i_padj = float("nan")
        if sig_m and agree and focus_n == focus_tot:
            prio = 1
        elif agree and focus_n == focus_tot:
            prio = 2
        else:
            prio = 3
        rows.append(dict(
            i=i, up=up, prio=prio, sig_m=sig_m, sig_s=sig_s, med=m, spk=sp, agree=agree,
            nt=nt, nc=nc, n_tm=len(tm), n_cm=len(cm), igg_t=igg_t, igg_c=igg_c,
            survives=survives, int_lfc=i_lfc, int_padj=i_padj,
            int_ctrl=(ix[2] if ix is not None else float("nan")),
            caution="; ".join(caution) or ".", stat=abs(lead[2]) if lead[2] == lead[2] else 0.0,
            counts=[(s, int(round(d.counts[i, d.idx[s]]))) for s in tm + cm]))
    rows.sort(key=lambda r: ({"yes": 0, "untestable": 1, "NA": 1, "not_shown": 2}[r["survives"]],
                             r["prio"], -r["stat"]))
    return rows, tm, cm, t_igg, c_igg


# -----------------------------------------------------------------------------
# output: tables
# -----------------------------------------------------------------------------

def fnum(v, f="%.3f"):
    return "NA" if v is None or v != v else f % v


def write_bed(path, d, rows, label):
    with open(path, "w") as out:
        out.write('track name="%s" description="%s"\n' % (label, label))
        for k, r in enumerate(rows, 1):
            c, s, e = d.keys[r["i"]]
            out.write("%s\t%d\t%d\trank%d_%s\t0\t.\n" % (c, s, e, k, safe(d.ann[r["i"]][0])))


def write_contrast_table(path, d, rows, tm, cm):
    with open(path, "w") as out:
        out.write("\t".join([
            "rank", "priority", "chrom", "start", "end", "width", "nearest_gene", "gene_strand",
            "distance_to_tss", "location", "survives_enrichment_test",
            "log2fc_enrichment_over_control", "padj_enrichment_over_control",
            "control_antibody_reads", "significant_under", "log2fc_median_ratio",
            "padj_median_ratio", "log2fc_spikein", "padj_spikein", "replicates_agree",
            "called_in_treatment", "called_in_control", "control_antibody_cpm_treatment",
            "control_antibody_cpm_control"] + ["reads_" + s for s in tm + cm] + ["caution"]) + "\n")
        for k, r in enumerate(rows, 1):
            c, s, e = d.keys[r["i"]]
            gene, strand, dist, loc = d.ann[r["i"]]
            under = "both" if r["sig_m"] and r["sig_s"] else ("median_ratio" if r["sig_m"] else "spikein_only")
            m, sp = r["med"], r["spk"]
            out.write("\t".join([
                str(k), str(r["prio"]), c, str(s), str(e), str(e - s), gene, strand, str(dist), loc,
                r["survives"], fnum(r["int_lfc"]), fnum(r["int_padj"], "%.3g"),
                fnum(r["int_ctrl"], "%.0f"), under,
                fnum(m[0] if m else None), fnum(m[1] if m else None, "%.3g"),
                fnum(sp[0] if sp else None), fnum(sp[1] if sp else None, "%.3g"),
                "yes" if r["agree"] else "no",
                "%d/%d" % (r["nt"], r["n_tm"]), "%d/%d" % (r["nc"], r["n_cm"]),
                fnum(r["igg_t"], "%.2f"), fnum(r["igg_c"], "%.2f")] +
                [str(v) for _, v in r["counts"]] + [r["caution"]]) + "\n")


def write_gene_table(path, d, rows):
    genes = {}
    for k, r in enumerate(rows, 1):
        gene = d.ann[r["i"]][0]
        genes.setdefault(gene, []).append((k, r))
    def lfc(r):
        x = r["med"] if r["sig_m"] else r["spk"]
        return x[0]
    order = sorted(genes, key=lambda g: (min(r["prio"] for _, r in genes[g]), -len(genes[g]),
                                         -max(abs(lfc(r)) for _, r in genes[g])))
    with open(path, "w") as out:
        out.write("gene\tn_peaks\tbest_priority\tlargest_log2fc\tlocations\tpeaks\tpeak_ranks\n")
        for g in order:
            rs = genes[g]
            best = max((lfc(r) for _, r in rs), key=abs)
            locs = sorted(set(d.ann[r["i"]][3].split(" (")[0] for _, r in rs))
            peaks = ["%s:%d-%d" % (d.keys[r["i"]][0], d.keys[r["i"]][1] + 1, d.keys[r["i"]][2]) for _, r in rs]
            out.write("%s\t%d\t%d\t%.3f\t%s\t%s\t%s\n" % (
                g, len(rs), min(r["prio"] for _, r in rs), best, ", ".join(locs),
                ", ".join(peaks), ", ".join(str(k) for k, _ in rs)))
    return len(order)


def write_repro_table(path, d, rows, ms, change=None):
    """change: optional (res_med, res_spk) to add the contrast columns."""
    with open(path, "w") as out:
        head = ["rank", "chrom", "start", "end", "width", "nearest_gene", "gene_strand", "distance_to_tss",
                "location", "called_in", "fold_over_control", "min_score_over_control", "mean_cpm",
                "control_cpm"] + ["cpm_" + s for s in ms] + ["high_background"]
        if change:
            head += ["log2fc_median_ratio", "padj_median_ratio", "log2fc_spikein", "padj_spikein"]
        out.write("\t".join(head) + "\n")
        for k, r in enumerate(rows, 1):
            c, s, e = d.keys[r["i"]]
            gene, strand, dist, loc = d.ann[r["i"]]
            f = [str(k), c, str(s), str(e), str(e - s), gene, strand, str(dist), loc,
                 "%d/%d" % (r["n_called"], r["n_reps"]), fnum(r["fold"], "%.2f"), fnum(r["min_score"], "%.2f"),
                 fnum(r["target_cpm"], "%.2f"), fnum(r["control_cpm"], "%.2f")]
            f += ["%.2f" % v for _, v, _ in r["per_rep"]] + ["yes" if r["high_bg"] else "no"]
            if change:
                for res in change:
                    x = res.get(d.keys[r["i"]]) if res else None
                    f += [fnum(x[0] if x else None), fnum(x[1] if x else None, "%.3g")]
            out.write("\t".join(f) + "\n")


# -----------------------------------------------------------------------------
# output: genome tracks
# -----------------------------------------------------------------------------

def match_bigwigs(paths, samples):
    out = {}
    for p in paths:
        b = os.path.basename(p)
        m = [s for s in samples if b == s or b.startswith(s + ".") or b.startswith(s + "_")]
        if m:
            s = max(m, key=len)
            if s not in out or len(b) < len(os.path.basename(out[s])):
                out[s] = p                      # the plain per-sample file, not a derived one
    return out


def pick_font():
    from matplotlib import font_manager
    have = set(f.name for f in font_manager.fontManager.ttflist)
    for name in ("Calibri", "Carlito", "Arial", "Liberation Sans", "DejaVu Sans"):
        if name in have:
            return name
    return "sans-serif"


def draw_tracks(path, d, rows, lanes, titles, a):
    """One page per locus. lanes: [(sample, colour)]. All lanes share one y axis,
    so heights can be compared between rows."""
    try:
        import pyBigWig
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError as err:
        warn("no genome tracks (%s)" % err)
        return 0
    lanes = [(s, col) for s, col in lanes if s in d.bw]
    if not lanes or not rows:
        return 0
    plt.rcParams.update({"font.family": pick_font(), "font.size": MIN_FONT, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    handles = {s: pyBigWig.open(d.bw[s]) for s, _ in lanes}
    nb = 600
    lab_w = 0.105 * max(len(s) for s, _ in lanes) + 0.85
    fig_w = lab_w + 6.6
    lane_h, gene_h, top, bottom = 0.62, 1.05, 0.95, 0.75
    fig_h = top + lane_h * len(lanes) + gene_h + bottom
    n = 0
    with PdfPages(path) as pdf:
        for k, r in enumerate(rows[:a.top_tracks], 1):
            c, s0, e = d.keys[r["i"]]
            flank = max(a.flank, e - s0)
            ws = max(0, (s0 + e) // 2 - flank)
            we = (s0 + e) // 2 + flank
            vals = {}
            for s, _ in lanes:
                bw = handles[s]
                size = bw.chroms().get(c)
                if size is None:
                    vals[s] = np.zeros(nb)
                    continue
                we2 = min(we, size)
                v = bw.stats(c, ws, we2, nBins=nb, type="max") if we2 > ws else [0] * nb
                vals[s] = np.array([x if x is not None else 0.0 for x in v], dtype=float)
            ymax = max(float(v.max()) for v in vals.values())
            ymax = ymax * 1.08 if ymax > 0 else 1.0
            fig = plt.figure(figsize=(fig_w, fig_h))
            x = np.linspace(ws, we, nb)
            left, width = lab_w / fig_w, 6.3 / fig_w
            for j, (s, col) in enumerate(lanes):
                y0 = (bottom + gene_h + lane_h * (len(lanes) - 1 - j)) / fig_h
                ax = fig.add_axes([left, y0, width, 0.82 * lane_h / fig_h])
                ax.axvspan(s0, e, color=PEAK_SPAN, lw=0, zorder=0)
                ax.fill_between(x, 0, vals[s], step="mid", color=col, lw=0, zorder=2)
                ax.set_xlim(ws, we)
                ax.set_ylim(0, ymax)
                ax.set_xticks([])
                ax.spines["bottom"].set_color(MUTED)
                ax.set_yticks([0, ymax / 1.08] if j == 0 else [])
                if j == 0:
                    ax.set_yticklabels(["0", "%.3g" % (ymax / 1.08)])
                ax.text(-0.075, 0.5, s, transform=ax.transAxes, ha="right", va="center", color=col)
            # genes
            gax = fig.add_axes([left, bottom / fig_h, width, 0.9 * gene_h / fig_h])
            gax.axvspan(s0, e, color=PEAK_SPAN, lw=0, zorder=0)
            gs = sorted(d.annot.overlapping(c, ws + 1, we), key=lambda g: g[0])
            rows_end = []
            span = we - ws
            for g in gs:
                a0, a1 = max(g[0], ws), min(g[1], we)
                arrow = " >" if g[2] == "+" else (" <" if g[2] == "-" else "")
                label = g[3] + arrow
                need = max(a1, a0 + 0.02 * span * len(label)) + 0.02 * span   # room for the name above the line
                lane = next((q for q, end in enumerate(rows_end) if a0 > end), None)
                if lane is None:
                    if len(rows_end) >= 3:
                        continue
                    lane = len(rows_end)
                    rows_end.append(0)
                rows_end[lane] = need
                y = 2.35 - lane
                gax.plot([a0, a1], [y, y], color=INK, lw=1.2, solid_capstyle="butt", zorder=2)
                for (xs, xe) in d.exons.get(g[4], []):
                    if xe >= ws and xs <= we:
                        gax.fill_between([max(xs, ws), min(xe, we)], y - 0.16, y + 0.16, color=INK, lw=0, zorder=3)
                gax.text(min(a0, we - 0.02 * span * len(label)), y + 0.24, label, ha="left", va="bottom", color=INK)
            if not gs:
                gax.text(0.5, 0.5, "no annotated gene in this window", transform=gax.transAxes,
                         ha="center", va="center", color=MUTED)
            gax.set_xlim(ws, we)
            gax.set_ylim(-0.05, 3.15)
            gax.set_yticks([])
            gax.spines["left"].set_visible(False)
            from matplotlib.ticker import MaxNLocator, FuncFormatter
            gax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
            gax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "{:,}".format(int(round(v)))))
            gax.set_xlabel("%s position (bp); shaded: the peak (%d bp)" % (c, e - s0))
            fig.text(0.02, 1 - 0.30 / fig_h, titles[0] % k + ": %s:%s-%s" % (c, "{:,}".format(s0 + 1), "{:,}".format(e)),
                     ha="left", va="center", color=INK, fontsize=MIN_FONT + 2)
            fig.text(0.02, 1 - 0.62 / fig_h, titles[1](r), ha="left", va="center", color=MUTED)
            fig.text(0.02, 0.12 / fig_h, a.track_unit + ", one scale for all rows. " + a.credit,
                     ha="left", va="center", color=MUTED)
            pdf.savefig(fig)
            if k <= max(a.png_pages, 1 if a.png_first else 0):
                fig.savefig(re.sub(r"\.pdf$", "", path) + ".page%d.png" % k, dpi=130)
            plt.close(fig)
            n += 1
    for h in handles.values():
        h.close()
    return n


# -----------------------------------------------------------------------------
# main
# -----------------------------------------------------------------------------

README = """for_bench_validation
====================
Made by bench_validation.py %(version)s (Katharina E. Hayer, co-created with Claude).
Lists and genome tracks for follow-up at the bench. Nothing here is a new test:
the lists are selections from the pipeline's DESeq2 contrasts and peak calls.

Files
-----
reproducible_peaks/<group>.reproducible_peaks.tsv / .bed / .tracks.pdf
    Peaks called in at least two replicates of the group and above the paired
    control replicate in each of them. Peaks called in every replicate come
    first; within that, strongest first (min_score_over_control: the smallest
    replicate score, difference to control over its counting error).
    high_background = yes: the control is more than three times its average
    there. Prefer peaks with high_background = no for primers.
<treatment>_vs_<control>/increased_in_<treatment>.tsv / .bed / tracks pdf
<treatment>_vs_<control>/decreased_in_<treatment>.tsv / .bed / tracks pdf
    Peaks with padj below %(padj)s in the DESeq2 contrast. Coordinates are BED
    (start is 0-based). distance_to_tss is from the peak midpoint to the
    nearest gene start, negative when upstream.
<treatment>_vs_<control>/target_genes_increased_in_<treatment>.tsv
    The increased peaks, one row per nearest gene.
<treatment>_vs_<control>/reproducible_<control>_peaks_with_change.tsv
    The reproducible control peaks with the fold change of this contrast.
all_regions.bed
    Every listed region, for the IGV session in 04_reporting/igv.

How to read the increased and decreased lists
---------------------------------------------
significant_under
    median_ratio or both: the peak changes RELATIVE to the other peaks. This
        holds whatever the total amount of binding does.
    spikein_only: the peak is significant only when libraries are scaled by
        the spike-in. If nearly all peaks move the same way under that scaling,
        this can be a shift of the whole library (more or less background, or
        more or less binding everywhere) and not a property of this site.
priority
    1  significant with median-of-ratios size factors, every treatment
       replicate beyond every control replicate, called in every replicate of
       the group where it is higher
    2  the same, but significant with spike-in size factors only
    3  significant, with a caution
survives_enrichment_test
    yes         the peak's enrichment over its OWN control antibody rises in the
                same direction (DESEQ2_ENRICHMENT_INTERACTION, same cut-off).
                The strongest kind of candidate: anything that lifted the target
                and its control antibody together, such as extra non-specific
                DNA released by the treated cells, cancels in that test.
    not_shown   the test did not show a rise in enrichment over the control
                antibody. With few control-antibody reads this can be low power
                rather than background, so read it together with
                control_antibody_reads; it is weaker evidence than a "yes".
    untestable  too few control-antibody reads there, or the test returned
                nothing. Not evidence either way.
    NA          the interaction test was not run for this contrast.
    Rows are ordered yes first, then untestable, then not_shown.
caution  says what fails. "." means nothing was flagged.

Cautions that apply to every list
---------------------------------
1. Sites were chosen because they looked extreme in these libraries. On new
   material the effect is expected to be smaller than listed here.
2. reproducible_<control>_peaks_with_change.tsv: the peaks were chosen in the
   control group and measured in the same libraries, which biases the fold
   change towards "lower in the treatment". Use it to pick sites, not to
   count how many go down.
3. Tracks show the pipeline's bigWig files. When the run uses spike-in
   normalisation their heights carry the spike-in scaling.
4. For qPCR, include sites that are NOT expected to change (reproducible
   peaks with a fold change near zero) and regions without a peak.

This run
--------
%(summary)s
"""


def main():
    ap = argparse.ArgumentParser(description="Lists and genome tracks for bench validation.")
    ap.add_argument("--counts", required=True)
    ap.add_argument("--presence", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--deseq", nargs="*", default=[], help="<treatment>_vs_<control>_results.csv and _results_spikein.csv files")
    ap.add_argument("--size-factors", nargs="*", default=[], help="<treatment>_vs_<control>_size_factors.tsv files")
    ap.add_argument("--interaction", nargs="*", default=[],
                    help="<treatment>_vs_<control>_enrichment_interaction.csv files")
    ap.add_argument("--min-control-count", type=int, default=10,
                    help="below this many control-antibody reads the enrichment test is called untestable")
    ap.add_argument("--interaction-padj", type=float, default=0.05,
                    help="adjusted p-value cut-off used by the enrichment interaction test")
    ap.add_argument("--bigwigs", nargs="*", default=[])
    ap.add_argument("--outdir", default="for_bench_validation")
    ap.add_argument("--padj", type=float, default=0.05)
    ap.add_argument("--promoter-bp", type=int, default=1000)
    ap.add_argument("--top-tracks", type=int, default=12, help="loci drawn per list")
    ap.add_argument("--flank", type=int, default=5000, help="bp shown on each side of the peak midpoint")
    ap.add_argument("--exclude-contigs", default=None)
    ap.add_argument("--track-unit", default="Signal: bigWig value (largest per bin)")
    ap.add_argument("--credit", default="co-created with Claude")
    ap.add_argument("--png-first", action="store_true", help="also save page 1 of each track file as PNG")
    ap.add_argument("--png-pages", type=int, default=0,
                    help="also save the first N pages of each track file as PNG (the HTML report embeds them)")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()

    rx = re.compile(a.exclude_contigs) if a.exclude_contigs else None
    d = Data()
    d.samples, d.keys, d.counts = read_counts(a.counts, rx)
    d.group, d.ctrl_of_group = read_design(a.samplesheet, d.samples)
    lib = d.counts.sum(axis=0)
    lib[lib <= 0] = 1.0
    d.cpm = d.counts / lib * 1e6
    d.scale = float(np.median(lib)) / 1e6
    d.idx = {s: i for i, s in enumerate(d.samples)}
    d.members = {}
    for s in d.samples:
        d.members.setdefault(d.group[s], []).append(s)
    presence, d.called = read_presence(a.presence, d.samples)
    d.cv = {s: np.array([s in presence.get(k, ()) for k in d.keys], dtype=bool) for s in d.called}
    ctrl_groups = set(d.ctrl_of_group.values()) | set(g for g in d.members if g not in d.ctrl_of_group)

    by_chrom, d.exons = read_gtf(a.gtf)
    if not by_chrom:
        die("%s: no gene or exon features found" % a.gtf)
    d.annot = Annotator(by_chrom, a.promoter_bp)
    d.ann = {}
    d.bw = match_bigwigs(a.bigwigs, d.samples)
    if a.bigwigs and not d.bw:
        warn("no bigWig file name starts with a sample name; no tracks")

    def annotate(rows):
        for r in rows:
            if r["i"] not in d.ann:
                c, s, e = d.keys[r["i"]]
                d.ann[r["i"]] = d.annot.annotate(c, s, e)

    os.makedirs(os.path.join(a.outdir, "reproducible_peaks"), exist_ok=True)
    summary, all_bed = [], []

    # ---- reproducible peaks per target group ------------------------------------
    repro = {}
    for g in sorted(d.members):
        if g in ctrl_groups:
            continue
        rows, ms = reproducible_rows(d, g)
        if rows is None:
            summary.append("%s: fewer than two replicates with peak calls, no reproducible list" % g)
            continue
        annotate(rows)
        repro[g] = (rows, ms)
        base = os.path.join(a.outdir, "reproducible_peaks", safe(g) + ".reproducible_peaks")
        write_repro_table(base + ".tsv", d, rows, ms)
        write_bed(base + ".bed", d, rows, "reproducible " + g)
        n_all = sum(1 for r in rows if r["n_called"] == r["n_reps"])
        n_bg = sum(1 for r in rows if r["high_bg"])
        summary.append("%s: %d reproducible peaks (%d called in all %d replicates; %d in high-background regions)"
                       % (g, len(rows), n_all, len(ms), n_bg))
        all_bed += [(d.keys[r["i"]], "repro_%s_rank%d" % (safe(g), k)) for k, r in enumerate(rows, 1)]
        cs = sorted(d.members.get(d.ctrl_of_group.get(g, ""), []))
        lanes = [(s, TREAT_COLOUR) for s in ms] + [(s, IGG_COLOUR) for s in cs]
        draw_tracks(base + ".tracks.pdf", d, rows, lanes,
                    ("Reproducible " + g + " peak, rank %d",
                     lambda r: "%s, %s. Called in %d of %d replicates, %s times the control" % (
                         d.ann[r["i"]][0], d.ann[r["i"]][3].split(" (")[0], r["n_called"], r["n_reps"],
                         fnum(r["fold"], "%.1f"))), a)

    # ---- contrasts ---------------------------------------------------------------
    contrasts = {}
    for p in a.deseq:
        m = re.match(r"(.+)_vs_(.+?)_results(_spikein)?\.csv$", os.path.basename(p))
        if not m or os.path.getsize(p) == 0:
            continue
        contrasts.setdefault((m.group(1), m.group(2)), {})["spk" if m.group(3) else "med"] = p
    ints = {}
    for p in a.interaction:
        m = re.match(r"(.+)_vs_(.+?)_enrichment_interaction\.csv$", os.path.basename(p))
        if m and os.path.getsize(p) > 0:
            ints[(m.group(1), m.group(2))] = p
    sfs = {}
    for p in a.size_factors:
        m = re.match(r"(.+)_vs_(.+?)_size_factors\.tsv$", os.path.basename(p))
        if m and os.path.getsize(p) > 0:
            sfs[(m.group(1), m.group(2))] = p
    for (treat, ctrl) in sorted(contrasts):
        if treat not in d.members or ctrl not in d.members:
            summary.append("%s vs %s: group not in the count table, skipped" % (treat, ctrl))
            continue
        files = contrasts[(treat, ctrl)]
        res_med = read_deseq(files["med"]) if "med" in files else None
        res_spk = read_deseq(files["spk"]) if "spk" in files else None
        sf_spk, sf_med = read_size_factors(sfs[(treat, ctrl)]) if (treat, ctrl) in sfs else ({}, {})
        res_int = read_interaction(ints[(treat, ctrl)]) if (treat, ctrl) in ints else None
        rows, tm, cm, t_igg, c_igg = contrast_rows(d, treat, ctrl, res_med, res_spk, sf_spk, sf_med,
                                                   a.padj, res_int, a.min_control_count, a.interaction_padj)
        annotate(rows)
        cdir = os.path.join(a.outdir, "%s_vs_%s" % (safe(treat), safe(ctrl)))
        os.makedirs(cdir, exist_ok=True)
        lanes = ([(s, TREAT_COLOUR) for s in tm] + [(s, CONTROL_COLOUR) for s in cm] +
                 [(s, IGG_COLOUR) for s in sorted(set(t_igg) | set(c_igg))])
        for direction, word in ((True, "increased"), (False, "decreased")):
            sub = [r for r in rows if r["up"] == direction]
            base = os.path.join(cdir, "%s_in_%s" % (word, safe(treat)))
            write_contrast_table(base + ".tsv", d, sub, tm, cm)
            write_bed(base + ".bed", d, sub, "%s in %s vs %s" % (word, treat, ctrl))
            all_bed += [(d.keys[r["i"]], "%s_%s_rank%d" % (word, safe(treat), k)) for k, r in enumerate(sub, 1)]
            def sub_title(r):
                x = r["med"] if r["sig_m"] else r["spk"]
                how = "median-of-ratios" if r["sig_m"] else "spike-in only"
                return "%s, %s. log2 fold change %+.2f (%s), priority %d" % (
                    d.ann[r["i"]][0], d.ann[r["i"]][3].split(" (")[0], x[0], how, r["prio"])
            draw_tracks(base + ".tracks.pdf", d, sub, lanes,
                        (word.capitalize() + " in " + treat + ", rank %d", sub_title), a)
            n_m = sum(1 for r in sub if r["sig_m"])
            pr = [sum(1 for r in sub if r["prio"] == q) for q in (1, 2, 3)]
            line = "%s vs %s: %d peaks %s in %s (%d also significant without the spike-in; priority 1/2/3: %d/%d/%d)" % (
                treat, ctrl, len(sub), word, treat, n_m, pr[0], pr[1], pr[2])
            n_surv = sum(1 for r in sub if r["survives"] == "yes")
            if res_int is not None:
                line_extra = "; %d also %s in enrichment over the control antibody" % (n_surv, "rise" if direction else "fall")
            else:
                line_extra = ""
            if direction:
                ng = write_gene_table(os.path.join(cdir, "target_genes_increased_in_%s.tsv" % safe(treat)), d, sub)
                line += "; %d genes" % ng
            summary.append(line + line_extra)
        if res_int is None:
            summary.append("%s vs %s: no enrichment interaction file; the lists cannot say whether "
                           "the change survives a comparison against the control antibody" % (treat, ctrl))
        if res_spk is None:
            summary.append("%s vs %s: no spike-in result file; lists use median-of-ratios size factors only" % (treat, ctrl))
        rr, ms = repro.get(ctrl, (None, []))
        if rr is None:
            rr, ms = reproducible_rows(d, ctrl)
        if rr is not None:
            annotate(rr)
            write_repro_table(os.path.join(cdir, "reproducible_%s_peaks_with_change.tsv" % safe(ctrl)),
                              d, rr, ms, change=(res_med, res_spk))
            all_bed += [(d.keys[r["i"]], "repro_%s_rank%d" % (safe(ctrl), k))
                        for k, r in enumerate(rr, 1)]
    if not contrasts:
        summary.append("No DESeq2 contrast files were given: only the reproducible peak lists were written.")

    with open(os.path.join(a.outdir, "all_regions.bed"), "w") as out:
        for (c, s, e), name in all_bed:
            out.write("%s\t%d\t%d\t%s\n" % (c, s, e, name))
    with open(os.path.join(a.outdir, "README.txt"), "w") as out:
        out.write(README % dict(version=VERSION, padj=("%g" % a.padj), summary="\n".join(summary) or "nothing to report"))
    sys.stdout.write("\n".join(summary) + "\n")


if __name__ == "__main__":
    main()
