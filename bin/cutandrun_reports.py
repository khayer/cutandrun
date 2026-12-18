#!/usr/bin/env python3
# =============================================================================
# cutandrun_reports.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.4.0
# Date:    2026-12-17
#
# Writes two self-contained HTML pages from a finished results folder:
#
#   cutandrun_qc_report.html       "Did the experiment work?"
#   cutandrun_results_report.html  "What can I take to the bench?"
#
# Both open with one verdict per antibody group, taken from the replicate
# checks, so that results are never read from a group that did not work.
#
# Design rules
#   * Python standard library only. Nothing is installed at run time.
#   * Every figure is embedded, so each page is one portable file.
#   * It reads named files that the pipeline steps publish. A file that is not
#     there is listed under "Not available in this run"; nothing is guessed.
#   * No raw p-value lists. Differential results are shown only at adjusted
#     p-values, under both normalisations and against the control antibody.
#
# Usage : cutandrun_reports.py --results <outdir> --outdir <where to write>
# Only standard ASCII characters are used in this file.
# =============================================================================

import argparse
import base64
import csv
import datetime
import glob
import html
import math
import os
import re
import sys

VERSION = "1.4.0"
PURPLE = "#7A3E9D"
GREEN = "#2E8B57"
GREY = "#8A8A8A"
BASE_COLOURS = {"A": "#109648", "C": "#255C99", "G": "#F7B32B", "T": "#D62839"}

CSS = """
:root{--ink:#1A1A1A;--muted:#555;--line:#D9D9D9;--purple:#7A3E9D;--green:#2E8B57;
--good:#1E7B45;--warn:#9A6400;--bad:#B3261E;--wash:#F6F2F9}
*{box-sizing:border-box}
body{font-family:Calibri,Carlito,"Segoe UI",Arial,sans-serif;font-size:17px;line-height:1.5;color:var(--ink);
margin:0;background:#fff}
main{max-width:1080px;margin:0 auto;padding:28px 28px 60px}
h1{font-size:32px;margin:0 0 4px}h2{font-size:24px;margin:44px 0 8px;padding-top:12px;border-top:2px solid var(--purple)}
h3{font-size:19px;margin:26px 0 6px}
p{margin:8px 0}.sub{color:var(--muted);font-size:16px}
nav{background:var(--wash);padding:10px 28px;position:sticky;top:0;border-bottom:1px solid var(--line);font-size:16px;z-index:5}
nav a{margin-right:18px;color:var(--purple);text-decoration:none;white-space:nowrap}
a{color:var(--purple)}
.tablewrap{overflow-x:auto;margin:10px 0 6px}
.bars{margin:12px 0 10px}
.barrow{display:flex;align-items:center;gap:10px;margin:3px 0}
.barlab{flex:0 0 42%;text-align:right;font-family:ui-monospace,Menlo,Consolas,monospace;font-size:13px}
.bartrack{flex:1 1 auto;background:#F0F0F0;height:16px;border-radius:2px}
.bar{height:16px;border-radius:2px;min-width:2px}
.barval{flex:0 0 7em;font-size:13px;color:#333}
table{border-collapse:collapse;font-size:16px;font-variant-numeric:tabular-nums}
th,td{padding:6px 10px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}
th{background:var(--wash);font-weight:600;white-space:nowrap}
td.num,th.num{text-align:right;white-space:nowrap}
.tag{display:inline-block;padding:1px 9px;border-radius:10px;font-size:16px;font-weight:600;white-space:nowrap}
.tag.good{background:#E3F3EA;color:var(--good)}.tag.warn{background:#FCF0D8;color:var(--warn)}
.tag.bad{background:#FBE4E2;color:var(--bad)}.tag.na{background:#EEE;color:var(--muted)}
.box{border-left:5px solid var(--purple);background:var(--wash);padding:12px 16px;margin:14px 0}
.box.warn{border-color:var(--warn);background:#FDF7EA}
figure{margin:14px 0}figure img{max-width:100%;height:auto;border:1px solid var(--line)}
figcaption{color:var(--muted);font-size:16px;margin-top:4px}
details{margin:10px 0}summary{cursor:pointer;color:var(--purple);font-weight:600}
code{font-size:15px;background:#F3F3F3;padding:1px 4px;border-radius:3px;word-break:break-all}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(440px,1fr));gap:14px}
td.nw{white-space:nowrap}
footer{color:var(--muted);font-size:16px;margin-top:50px;border-top:1px solid var(--line);padding-top:10px}
"""


def esc(x):
    return html.escape(str(x))


def fnum(x, digits=1, pct=False):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return "NA"
    if v != v:
        return "NA"
    return ("%.*f" % (digits, v)) + ("%" if pct else "")


def big(x):
    try:
        return "{:,}".format(int(round(float(x))))
    except (TypeError, ValueError):
        return "NA"


def read_table(path, delimiter="\t"):
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter=delimiter)]
    return rows


class Run(object):
    """The results folder, with a record of what was and was not found."""

    MQC = "04_reporting/multiqc/multiqc_data/"

    def __init__(self, root, mqc=None):
        self.root = os.path.abspath(root)
        self.mqc = os.path.abspath(mqc) if mqc and os.path.isdir(mqc) else None
        self.missing = []

    def _glob(self, pat):
        # MultiQC tables come from the staged copy when one is given: the
        # published copy may still be being written when this runs (1.0.1).
        if self.mqc and pat.startswith(self.MQC):
            return glob.glob(os.path.join(self.mqc, pat[len(self.MQC):]), recursive=True)
        return glob.glob(os.path.join(self.root, pat), recursive=True)

    def one(self, *patterns, what=None):
        for pat in patterns:
            hits = sorted(self._glob(pat))
            hits = [h for h in hits if os.path.getsize(h) > 0]
            if hits:
                return hits[0]
        if what:
            self.missing.append((what, patterns[0]))
        return None

    def many(self, pattern):
        return sorted(h for h in self._glob(pattern) if os.path.getsize(h) > 0)

    def rel(self, path):
        return os.path.relpath(path, self.root)


def img(path, caption, run):
    if not path:
        return ""
    with open(path, "rb") as fh:
        data = base64.b64encode(fh.read()).decode("ascii")
    return ('<figure><img alt="%s" src="data:image/png;base64,%s"><figcaption>%s <code>%s</code></figcaption></figure>'
            % (esc(caption), data, esc(caption), esc(run.rel(path))))


def table(rows, cols, numeric=(), limit=None, raw=()):
    """cols: [(key, heading)]. raw: keys whose cells are already HTML."""
    if not rows:
        return '<p class="sub">No rows.</p>'
    shown = rows[:limit] if limit else rows
    out = ['<div class="tablewrap"><table><thead><tr>']
    for k, h in cols:
        out.append('<th class="%s">%s</th>' % ("num" if k in numeric else "", esc(h)))
    out.append("</tr></thead><tbody>")
    for r in shown:
        out.append("<tr>")
        for k, _ in cols:
            v = r.get(k, "")
            out.append('<td class="%s">%s</td>' % ("num" if k in numeric else ("nw" if k in ("pos", "sample", "group") else ""),
                                                   v if k in raw else esc(v)))
        out.append("</tr>")
    out.append("</tbody></table></div>")
    if limit and len(rows) > limit:
        out.append('<p class="sub">First %d of %s rows.</p>' % (limit, big(len(rows))))
    return "".join(out)


def inline_bars(rows, colours, unit="", unit_one=None):
    """A bar chart in plain HTML, so the picture exists whatever the container
    had installed."""
    if not rows:
        return ""
    top = max([r[2] for r in rows] + [1])
    out = ['<div class="bars">']
    for label, cls, n in rows:
        out.append('<div class="barrow"><div class="barlab">%s</div>'
                   '<div class="bartrack"><div class="bar" style="width:%.1f%%;background:%s"></div></div>'
                   '<div class="barval">%s%s</div></div>'
                   % (esc(label), 100.0 * n / top, colours.get(cls, GREY), big(n),
                      esc(unit_one if (n == 1 and unit_one) else unit)))
    out.append("</div>")
    return "".join(out)


def tag(kind, text):
    return '<span class="tag %s">%s</span>' % (kind, esc(text))


# -----------------------------------------------------------------------------
# verdict per group
# -----------------------------------------------------------------------------

def group_verdicts(run, a):
    """One verdict per target group from the replicate checks.
    Rule of thumb, stated in the page: share of a replicate's top 100 peaks that
    the other replicate also calls. The cut-offs are arguments."""
    rec = read_table(run.one("04_reporting/peak_signal_replicate_qc/*.top_peak_recovery.tsv",
                             what="Top-peak recovery between replicates"))
    cross = read_table(run.one("04_reporting/peak_signal_replicate_qc/*.cross_replicate_signal.tsv",
                               what="Signal at peaks only one replicate called"))
    summ = read_table(run.one("04_reporting/peak_signal_replicate_qc/*.replicate_summary.tsv",
                              what="Replicate summary"))
    out = {}
    for r in summ:
        out[r["group"]] = dict(group=r["group"], control=r.get("control_group", ""), reps=r.get("replicates", ""),
                               in_all=r.get("peaks_in_all_replicates", "NA"), top=[], shared=[], fold=[], one=[])
    for r in rec:
        if r.get("top_n") == "100" and r["group"] in out:
            try:
                out[r["group"]]["top"].append(float(r["pct_also_called"]))
            except ValueError:
                pass
    for r in cross:
        g = out.get(r["group"])
        if not g:
            continue
        try:
            g["shared"].append(int(float(r["n_shared"])))
            g["fold"].append(2 ** float(r["enrichment_shared"]))
            g["one"].append(2 ** float(r["enrichment_one_only"]))
        except (ValueError, KeyError):
            pass
    for g in out.values():
        if not g["top"]:
            g["kind"], g["word"] = "na", "not assessed"
            g["why"] = "fewer than two replicates with peak calls, or no control"
            continue
        lo = min(g["top"])
        if lo >= a.good_top100:
            g["kind"], g["word"] = "good", "reproducible core"
        elif lo >= a.weak_top100:
            g["kind"], g["word"] = "warn", "weak"
        else:
            g["kind"], g["word"] = "bad", "no reproducible peaks"
        rng = "%s to %s%%" % (fnum(lo, 0), fnum(max(g["top"]), 0)) if len(g["top"]) > 1 else fnum(lo, 0) + "%"
        g["why"] = "%s of each replicate's top 100 peaks are called in the other" % rng
        if g["shared"]:
            g["why"] += "; %s peaks shared, %s times their paired control" % (
                big(max(g["shared"])), fnum(sum(g["fold"]) / len(g["fold"]), 1))
    return out


def verdict_block(verdicts, a, results_page):
    if not verdicts:
        return ('<div class="box warn"><b>No replicate check was found for this run.</b> '
                "Without it, this page cannot say which groups gave reproducible peaks.</div>")
    rows = []
    for g in sorted(verdicts.values(), key=lambda v: v["group"]):
        rows.append(dict(group=g["group"], verdict=tag(g["kind"], g["word"]), why=g["why"],
                         control=g["control"] or "none", reps=g["reps"]))
    s = table(rows, [("group", "Group"), ("verdict", "Verdict"), ("why", "Basis"), ("control", "Control"),
                     ("reps", "Replicates")], raw=("verdict",), numeric=("reps",))
    s += ('<p class="sub">Rule of thumb: <b>reproducible core</b> when at least %d%% of each replicate\'s 100 '
          "strongest peaks are also called in the other replicate, <b>weak</b> from %d%%, otherwise "
          "<b>no reproducible peaks</b>. A histone mark is expected near 100%%." % (a.good_top100, a.weak_top100))
    if results_page:
        s += " Read the lists below only for groups marked as a reproducible core; treat weak groups as leads."
    return s + "</p>"


# -----------------------------------------------------------------------------
# small inline charts
# -----------------------------------------------------------------------------

def stacked_bars(data, order, colours, title):
    """data: {label: {category: count}} -> horizontal 100% stacked bars as SVG."""
    labels = sorted(data)
    if not labels:
        return ""
    lw = 16 + 9 * max(len(l) for l in labels)
    w, bh, gap = 1000, 26, 12
    h = 46 + len(labels) * (bh + gap) + 34
    out = ['<svg viewBox="0 0 %d %d" role="img" aria-label="%s" style="max-width:100%%;font-family:inherit">' % (w, h, esc(title))]
    x = lw
    for c in order:
        out.append('<rect x="%d" y="8" width="16" height="16" fill="%s"/><text x="%d" y="22" font-size="16">%s</text>'
                   % (x, colours[c], x + 22, esc(c)))
        x += 40 + 9 * len(c)
    for i, lab in enumerate(labels):
        y = 46 + i * (bh + gap)
        tot = float(sum(data[lab].values())) or 1.0
        out.append('<text x="%d" y="%d" font-size="16" text-anchor="end">%s</text>' % (lw - 8, y + 19, esc(lab)))
        x0 = float(lw)
        for c in order:
            n = data[lab].get(c, 0)
            ww = (w - lw - 90) * n / tot
            if ww > 0:
                out.append('<rect x="%.1f" y="%d" width="%.1f" height="%d" fill="%s" stroke="#fff" stroke-width="2">'
                           "<title>%s: %s (%.0f%%)</title></rect>" % (x0, y, ww, bh, colours[c], esc(c), big(n), 100 * n / tot))
                if ww > 46:
                    out.append('<text x="%.1f" y="%d" font-size="16" fill="#fff" text-anchor="middle">%.0f%%</text>'
                               % (x0 + ww / 2, y + 19, 100 * n / tot))
            x0 += ww
        out.append('<text x="%d" y="%d" font-size="16" fill="#555">n = %s</text>' % (w - 84, y + 19, big(tot)))
    out.append("</svg>")
    return "".join(out)


def motif_logo(motif_file):
    """HOMER .motif matrix -> inline SVG logo (letter height = information content)."""
    rows = []
    try:
        with open(motif_file) as fh:
            for line in fh:
                if line.startswith(">") or not line.strip():
                    continue
                v = [float(x) for x in line.split()[:4]]
                if len(v) == 4:
                    t = sum(v) or 1.0
                    rows.append([x / t for x in v])
    except (OSError, ValueError):
        return ""
    if not rows:
        return ""
    cw, hh = 18, 44
    out = ['<svg viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="sequence logo">' % (cw * len(rows), hh, cw * len(rows), hh)]
    for i, p in enumerate(rows):
        info = 2.0 + sum(q * math.log2(q) for q in p if q > 0)
        y = float(hh)
        for q, b in sorted(zip(p, "ACGT")):
            h = q * info / 2.0 * hh
            if h < 1.0:
                continue
            y -= h
            # a capital letter in a 20 px bold font is about 14.5 px tall and 14 px wide
            out.append('<text transform="translate(%.1f,%.2f) scale(%.3f,%.3f)" font-size="20" font-weight="700" '
                       'font-family="Arial,Helvetica,sans-serif" text-anchor="middle" fill="%s">%s</text>'
                       % (i * cw + cw / 2.0, y + h, cw / 15.0, h / 14.5, BASE_COLOURS[b], b))
    out.append("</svg>")
    return "".join(out)


# -----------------------------------------------------------------------------
# page shell
# -----------------------------------------------------------------------------

def page(title, lead, sections, run, other):
    """sections: [(id, heading, html)]"""
    nav = "".join('<a href="#%s">%s</a>' % (i, esc(h)) for i, h, _ in sections)
    body = "".join('<section id="%s"><h2>%s</h2>%s</section>' % (i, esc(h), s) for i, h, s in sections)
    miss = ""
    if run.missing:
        seen, items = set(), []
        for what, pat in run.missing:
            if what not in seen:
                seen.add(what)
                items.append("<li>%s <code>%s</code></li>" % (esc(what), esc(pat)))
        miss = ('<section id="missing"><h2>Not available in this run</h2><p>These parts were left out because the '
                "file was not in the results folder. The step may be switched off, or it may not apply to this "
                "design.</p><ul>%s</ul></section>" % "".join(items))
    stamp = datetime.date.today().isoformat()
    return ("<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" "
            "content=\"width=device-width,initial-scale=1\"><title>%s</title><style>%s</style></head><body>"
            "<nav>%s</nav><main><h1>%s</h1><p class=\"sub\">%s</p><p class=\"sub\">Companion page: <code>%s</code></p>%s%s"
            "<footer>Made %s by cutandrun_reports.py %s from <code>%s</code>. Katharina E. Hayer, co-created with "
            "Claude.</footer></main></body></html>"
            % (esc(title), CSS, nav, esc(title), lead, esc(other), body, miss, stamp, VERSION, esc(run.root)))


# -----------------------------------------------------------------------------
# QC report
# -----------------------------------------------------------------------------

def general_stats(run):
    """MultiQC general stats, keyed by sample, with columns found by substring."""
    rows = read_table(run.one("04_reporting/multiqc/multiqc_data/multiqc_general_stats.txt",
                              "04_reporting/multiqc/**/multiqc_general_stats.txt", what="MultiQC general statistics"))
    out = {}
    for r in rows:
        name = r.get("Sample", "")
        d = out.setdefault(name, {})
        for k, v in r.items():
            kl = k.lower()
            if not v:
                continue
            if "overall_alignment_rate" in kl and "spikein" not in kl:
                d.setdefault("align", v)
            elif "percent_duplication" in kl:
                try:                                   # Picard reports a fraction
                    d.setdefault("dup", float(v) * (100.0 if float(v) <= 1.0 else 1.0))
                except ValueError:
                    pass
            elif kl.endswith("total_sequences"):
                d.setdefault("reads", v)
    return out


def stat_for(stats, sample, key):
    """A sample's value; read-level rows are named sample_1 / sample_T1_1 etc."""
    best = None
    for name, d in stats.items():
        if key in d and (name == sample or name.startswith(sample + "_") or name.startswith(sample + ".")):
            if best is None or len(name) < len(best[0]):
                best = (name, d[key])
    return best[1] if best else None


def frip_scores(run):
    out = {}
    for p in run.many("04_reporting/multiqc/multiqc_data/*frip*.txt"):
        for r in read_table(p):
            vals = [v for k, v in r.items() if k != "Sample" and v]
            if vals:
                try:
                    out[r["Sample"]] = float(vals[0])
                except ValueError:
                    pass
    if not out:
        run.missing.append(("FRiP per sample", "04_reporting/multiqc/multiqc_data/*frip*.txt"))
    return out


def peak_counts(run):
    out = {}
    for p in run.many("03_peak_calling/04_called_peaks/macs2/*_peaks.narrowPeak") + \
            run.many("03_peak_calling/04_called_peaks/seacr/*.bed"):
        s = re.sub(r"(\.macs2)?(_peaks\.narrowPeak|\.seacr\.peaks.*\.bed|\.peaks\.bed.*|\.bed)$", "", os.path.basename(p))
        with open(p) as fh:
            out.setdefault(s, sum(1 for _ in fh))
    return out


def qc_report(run, a, verdicts):
    sec = []
    sec.append(("verdict", "Verdict per group", verdict_block(verdicts, a, False)))

    # ---- per sample ------------------------------------------------------------
    spk = read_table(run.one("04_reporting/spikein_qc/*.samples.tsv", what="Spike-in QC per sample"))
    stats, frip, npk = general_stats(run), frip_scores(run), peak_counts(run)
    samples = [r["sample"] for r in spk] or sorted(npk)
    by = {r["sample"]: r for r in spk}
    rows = []
    for s in samples:
        r = by.get(s, {})
        pairs = r.get("target_pairs")
        try:
            pv = float(pairs)
            depth = tag("bad", "low") if pv < a.min_pairs_fail else (tag("warn", "below kit") if pv < a.min_pairs_warn else tag("good", "ok"))
        except (TypeError, ValueError):
            depth = tag("na", "NA")
        fr = next((v for k, v in frip.items() if k == s or k.startswith(s + "_") or k.startswith(s + ".")), None)
        rows.append(dict(
            sample=s, group=r.get("group", ""), role=r.get("role", ""),
            reads=big(stat_for(stats, s, "reads")) if stat_for(stats, s, "reads") else "NA",
            align=fnum(stat_for(stats, s, "align"), 1, True), dup=fnum(stat_for(stats, s, "dup"), 1, True),
            pairs=big(pairs) if pairs else "NA", depth=depth,
            lowq=fnum(r.get("pct_spikein_failing_filter"), 1, True) if r else "NA",
            spike=fnum(r.get("spikein_per_1000_target"), 1) if r else "NA",
            frip=fnum(100 * fr, 2, True) if fr is not None else "NA", peaks=big(npk[s]) if s in npk else "NA"))
    body = table(rows, [("sample", "Sample"), ("role", "Role"), ("reads", "Reads"), ("align", "Aligned"),
                        ("dup", "Duplicates"), ("pairs", "Fragments on target genome"), ("depth", "Depth"),
                        ("spike", "Spike-in per 1,000"), ("lowq", "Spike-in pairs below MAPQ cut"),
                        ("frip", "Reads in peaks"), ("peaks", "Peaks called")],
                 numeric=("reads", "align", "dup", "pairs", "spike", "lowq", "frip", "peaks"), raw=("depth",))
    body += ('<p class="sub">Depth is judged against the kit guidance of 3 to 8 million uniquely aligned fragments: '
             "below %s is flagged low, below %s below kit. Reads in peaks has no fixed pass mark; compare it "
             "between conditions of the same antibody, and remember that a lower share can mean less binding or "
             "more background.</p>" % (big(a.min_pairs_fail), big(a.min_pairs_warn)))
    sec.append(("samples", "Per sample", body))

    # ---- spike-in --------------------------------------------------------------
    grp = read_table(run.one("04_reporting/spikein_qc/*.groups.tsv", what="Spike-in spread within groups"))
    body = ""
    wpath = run.one("04_reporting/spikein_qc/*.warnings.txt")
    if wpath:
        txt = open(wpath).read().strip()
        if txt and txt.lower() != "none":
            body += '<div class="box warn"><b>Spike-in warnings</b><br>%s</div>' % esc(txt).replace("\n", "<br>")
        else:
            body += "<p>No spike-in warnings.</p>"
    for r in grp:
        r["flagtag"] = tag("warn", r["flag"]) if r.get("flag", ".") not in (".", "", "ok") else tag("good", "ok")
        r["fold"] = fnum(r.get("fold_range"), 2)
    if grp:
        body += table(grp, [("group", "Group"), ("role", "Role"), ("replicates", "Replicates"),
                            ("fold", "Largest over smallest spike-in share"), ("flagtag", "Flag")],
                      numeric=("replicates", "fold"), raw=("flagtag",))
        body += ('<p class="sub">Replicates of one group received the same amount of spike-in, so their spike-in '
                 "shares should be close. A wide spread means the spike-in is a noisy ruler for that group.</p>")
    body += img(run.one("04_reporting/spikein_qc/*.png"), "Spike-in reads per 1,000 target fragments, per sample.", run)
    sec.append(("spikein", "Spike-in", body))

    # ---- replicates ------------------------------------------------------------
    body = "<h3>Do the strongest peaks of one replicate appear in the other?</h3>"
    body += img(run.one("04_reporting/peak_signal_replicate_qc/*.top_peak_recovery.png"),
                "Top-peak recovery. A working antibody starts high on the left and falls as weaker peaks are added.", run)
    cross = read_table(run.one("04_reporting/peak_signal_replicate_qc/*.cross_replicate_signal.tsv"))
    rows = []
    for r in cross:
        try:
            rows.append(dict(group=r["group"], called=r["called_in"], measured=r["measured_in"],
                             shared=big(r["n_shared"]), one=big(r["n_one_replicate_only"]),
                             fs=fnum(2 ** float(r["enrichment_shared"]), 1), fo=fnum(2 ** float(r["enrichment_one_only"]), 1),
                             fn=fnum(2 ** float(r["enrichment_neither"]), 1), note=r.get("note", ".")))
        except (ValueError, KeyError):
            continue
    if rows:
        body += "<h3>Is there signal where only one replicate called a peak?</h3>"
        body += table(rows, [("group", "Group"), ("called", "Peaks called in"), ("measured", "Signal measured in"),
                             ("shared", "Shared peaks"), ("fs", "Shared: times control"),
                             ("one", "One-replicate-only peaks"), ("fo", "One only: times control"),
                             ("fn", "Elsewhere: times control"), ("note", "Note")],
                      numeric=("shared", "one", "fs", "fo", "fn"))
        body += ('<p class="sub">Signal is measured in the replicate that did <b>not</b> call the peak, over its own '
                 "paired control. One-replicate-only peaks near 1 times control do not reproduce.</p>")
    body += img(run.one("04_reporting/peak_signal_replicate_qc/*.correlation_heatmap.png"),
                "Sample-to-sample correlation of signal at the merged peaks.", run)
    sec.append(("replicates", "Replicate agreement", body))

    # ---- fragments, composition --------------------------------------------------
    body = img(run.one("04_reporting/fragment_size_by_genome/*.png", what="Fragment size by genome"),
               "Fragment size by genome. Mononucleosome-sized fragments peak near 150 bp; transcription-factor "
               "footprints sit below 120 bp.", run)
    body += img(run.one("04_reporting/species_composition/*.png", what="Species composition"),
                "Share of reads per genome.", run)
    cdir = "04_reporting/fragment_size_by_genome"
    comp_rows = read_table(os.path.join(run.root, cdir, "fragsize_classes.composition.tsv"))
    idx_rows = read_table(os.path.join(run.root, cdir, "fragsize_classes.index.tsv"))
    if comp_rows:
        body += ("<h3>By size class</h3>"
                 "<p>The share of each genome's fragments in each size class, and - for a viral contig - how much "
                 "of a class a target carries relative to its OWN paired control, as "
                 "(viral fragments of the class / host fragments) over the same ratio in the control.</p>"
                 '<div class="box"><b>Reading these</b><ul>'
                 "<li>Compare host with virus INSIDE one library first. Digestion, size selection and batch all "
                 "move the shares between libraries.</li>"
                 "<li>An index is only readable against the control-against-control spread. With one or two "
                 "control pairs that spread is poorly estimated, and the README says how many there were.</li>"
                 "<li><code>idx_total</code> divides by all host fragments and <code>idx_sameclass</code> by host "
                 "fragments of the same class. When the two disagree it is the host denominator that moved, not "
                 "the viral numerator.</li></ul></div>")
        cpng = run.one(cdir + "/fragsize_classes.png", what=None)
        if cpng:
            body += img(cpng, "Fragment-size classes per genome, and the level against the paired control.", run)
        nulls = [r for r in idx_rows if r.get("class_of_row") == "null"]
        tgts = [r for r in idx_rows if r.get("class_of_row") == "target"]
        if tgts:
            rng = {}
            for r in nulls:
                k = (r.get("genome"), r.get("size_class"))
                try:
                    v = float(r.get("idx_total") or "")
                except ValueError:
                    continue
                rng.setdefault(k, []).append(v)
            shown = []
            for r in tgts:
                k = (r.get("genome"), r.get("size_class"))
                lo = "%.2f to %.2f" % (min(rng[k]), max(rng[k])) if rng.get(k) else "no null"
                shown.append({"sample": r.get("sample", ""), "genome": r.get("genome", ""),
                              "size_class": r.get("size_class", ""),
                              "idx_total": r.get("idx_total", ""),
                              "idx_sameclass": r.get("idx_sameclass", ""), "null": lo})
            body += table(shown, [("sample", "Sample"), ("genome", "Genome"),
                                  ("size_class", "Class (bp)"), ("idx_total", "idx_total"),
                                  ("idx_sameclass", "idx_sameclass"),
                                  ("null", "Control vs control")],
                          numeric=("idx_total", "idx_sameclass"), limit=40)
        body += ('<p class="sub">Tables: <code>%s/fragsize_classes.composition.tsv</code> and '
                 "<code>fragsize_classes.index.tsv</code></p>" % esc(cdir))
    sec.append(("fragments", "Fragment size and read composition", body))

    more = ["<li>FastQC, trimming, alignment detail and duplication: <code>04_reporting/multiqc/</code></li>",
            "<li>Library complexity curves: <code>04_reporting/preseq/</code></li>",
            "<li>deepTools PCA, fingerprint and correlation: <code>04_reporting/deeptools_qc/</code></li>",
            "<li>Per-sample fragment plots: <code>04_reporting/fragment_size_by_genome/per_sample/</code></li>",
            "<li>Spike-in tables: <code>04_reporting/spikein_qc/</code></li>"]
    sec.append(("more", "Left out of this page", "<p>Detail that is kept in the results folder and not repeated here:</p><ul>%s</ul>" % "".join(more)))
    return page("CUT&RUN quality report", "Did the experiment work? One verdict per group, then the evidence.",
                sec, run, "cutandrun_results_report.html")


# -----------------------------------------------------------------------------
# results report
# -----------------------------------------------------------------------------

HOW_TO_READ = """
<div class="box"><b>How to read this page</b>
<ul>
<li><b>Reproducible peak</b>: called in at least two replicates and above its paired control in each. These are the
sites to build on. A peak called in one replicate only is not listed.</li>
<li><b>A change between two conditions</b> is shown three ways. <i>Peak against peak</i> asks whether a site moves
relative to the other sites. <i>Spike-in scaled</i> lets the spike-in set the size of each library; it can show a
change shared by all sites, but it cannot tell more binding from more DNA in the tube. <i>Over the control antibody</i>
asks whether the site rises above its own IgG in one condition more than in the other; a shift of the whole library
cancels there.</li>
<li>A site is a strong candidate when it changes <b>and</b> its enrichment over the control antibody changes the same
way (column "Holds over control" = yes). "not_shown" is weaker, and with few control reads can simply mean the test
had no power.</li>
<li>No list on this page can say whether <b>total</b> binding went up or down. That needs a reference that does not
move with the treatment.</li>
<li>Sites were picked because they looked strongest in these libraries, so expect smaller effects at the bench.</li>
</ul></div>
"""


def count_sig(path, padj):
    up = down = n = 0
    if not path:
        return None
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            n += 1
            try:
                p, l = float(r["padj"]), float(r["log2FoldChange"])
            except (ValueError, KeyError):
                continue
            if p < padj:
                up += l > 0
                down += l < 0
    return n, up, down


def denovo_table(d, a):
    """Top de novo motifs from homerResults/motif<N>.motif (header line carries the statistics)."""
    rows = []
    for i in range(1, a.top_motifs + 1):
        mf = os.path.join(d, "homerResults", "motif%d.motif" % i)
        if not os.path.isfile(mf):
            break
        with open(mf) as fh:
            f = fh.readline().rstrip("\n").lstrip(">").split("\t")
        if len(f) < 6:
            continue
        best, score = "", ""
        m = re.search(r"BestGuess:(.*)\(([0-9.]+)\)\s*$", f[1])
        if m:
            best, score = m.group(1).split("/")[0], m.group(2)
        st = dict(kv.split(":", 1) for kv in f[5].split(",") if ":" in kv)
        tm = re.search(r"\(([0-9.]+)%\)", st.get("T", ""))
        bm = re.search(r"\(([0-9.]+)%\)", st.get("B", ""))
        pv = st.get("P", "NA")
        try:
            weak = float(pv) > a.denovo_weak_p or (tm and float(tm.group(1)) < a.denovo_min_pct)
        except ValueError:
            weak = True
        rows.append(dict(rank=i, cons=f[0], logo=motif_logo(mf), best=best, score=score, p=pv,
                         t=(tm.group(1) + "%") if tm else "NA", b=(bm.group(1) + "%") if bm else "NA",
                         flag=tag("warn", "weak") if weak else tag("good", "ok")))
    if not rows:
        return '<p class="sub">No de novo motif files were found for this group.</p>'
    return "<h3 style=\"font-size:17px;margin-top:14px\">De novo motifs</h3>" + table(
        rows, [("rank", "Rank"), ("logo", "Logo"), ("flag", "Strength"), ("p", "p"), ("t", "Peaks with motif"),
               ("b", "Background with motif"), ("best", "Best match"), ("score", "Similarity"), ("cons", "Consensus")],
        numeric=("rank", "score", "p", "t", "b"), raw=("logo", "flag"))


def results_report(run, a, verdicts):
    sec = [("verdict", "Which groups can be read", verdict_block(verdicts, a, True) + HOW_TO_READ)]
    bench = "04_reporting/for_bench_validation"

    # ---- reproducible peaks ------------------------------------------------------
    body, where = "", {}
    files = run.many(bench + "/reproducible_peaks/*.reproducible_peaks.tsv")
    if not files:
        run.missing.append(("Reproducible peak lists", bench + "/reproducible_peaks/*.reproducible_peaks.tsv"))
    for p in files:
        g = os.path.basename(p).replace(".reproducible_peaks.tsv", "")
        rows = read_table(p)
        v = verdicts.get(g)
        cats = {}
        for r in rows:
            c = r.get("location", "").split(" (")[0] or "unknown"
            cats[c] = cats.get(c, 0) + 1
        where[g] = cats
        clean = sum(1 for r in rows if r.get("high_background") == "no")
        body += "<h3>%s %s</h3>" % (esc(g), tag(v["kind"], v["word"]) if v else "")
        body += "<p><b>%s</b> reproducible peaks, %s outside high-background regions. Full list: <code>%s</code></p>" % (
            big(len(rows)), big(clean), esc(run.rel(p)))
        for r in rows:
            r["pos"] = "%s:%s-%s" % (r.get("chrom"), big(int(r.get("start", 0)) + 1), big(r.get("end")))
        body += "<details><summary>Strongest %d</summary>%s</details>" % (min(a.top_rows, len(rows)), table(
            rows, [("rank", "Rank"), ("pos", "Position"), ("nearest_gene", "Nearest gene"), ("location", "Where"),
                   ("called_in", "Called in"), ("fold_over_control", "Times control"), ("high_background", "High background")],
            numeric=("rank", "fold_over_control"), limit=a.top_rows))
    if where:
        order = [c for c in ("promoter", "gene body", "intergenic") if any(c in d for d in where.values())]
        order += sorted(set(c for d in where.values() for c in d) - set(order))
        cols = dict(zip(order, [PURPLE, GREEN, GREY, "#B8A1C9", "#9BC4AD"]))
        body += "<h3>Where the reproducible peaks fall</h3>" + stacked_bars(where, order, cols, "Peak location by group")
        body += '<p class="sub">Promoter: peak midpoint within 1 kb of the nearest gene start.</p>'
    sec.append(("peaks", "Reproducible peaks", body))

    # ---- contrasts -----------------------------------------------------------------
    body = ""
    cdirs = [d for d in run.many("03_peak_calling/09_deseq2_analysis/*") if os.path.isdir(d)]
    if not cdirs:
        run.missing.append(("Differential contrasts", "03_peak_calling/09_deseq2_analysis/*"))
    for d in cdirs:
        name = os.path.basename(d)
        if "_vs_" not in name:
            continue
        treat, ctrl = name.split("_vs_", 1)
        body += "<h3>%s against %s</h3>" % (esc(treat), esc(ctrl))
        for g in (treat, ctrl):
            v = verdicts.get(g)
            if v and v["kind"] != "good":
                body += '<div class="box warn"><b>%s is marked "%s".</b> Changes in this comparison rest on peaks that did not replicate well.</div>' % (esc(g), esc(v["word"]))
        rows = []
        med = count_sig(run.one(os.path.join(run.rel(d), name + "_results.csv")), a.padj)
        spk = count_sig(run.one(os.path.join(run.rel(d), name + "_results_spikein.csv")), a.padj)
        itx = count_sig(run.one(os.path.join(run.rel(d), name + "_enrichment_interaction.csv")), a.padj)
        skipped = run.one(os.path.join(run.rel(d), name + "_enrichment_interaction_SKIPPED.txt"))
        shift = {r.get("normalisation"): r for r in read_table(run.one(os.path.join(run.rel(d), name + "_global_shift.tsv")))}
        for key, label, res, asks in (
                ("median_ratio", "Peak against peak", med, "Does a site move relative to the other sites?"),
                ("spikein", "Spike-in scaled", spk, "Does a site move when the spike-in sets the library size?"),
                (None, "Over the control antibody", itx, "Does enrichment over IgG change?")):
            if res is None:
                rows.append(dict(test=label, asks=asks, n="not run", up="", down="", med=""))
                continue
            rows.append(dict(test=label, asks=asks, n=big(res[0]), up=big(res[1]), down=big(res[2]),
                             med=fnum(shift.get(key, {}).get("median_log2FC"), 2) if key else ""))
        body += table(rows, [("test", "Test"), ("asks", "Question"), ("n", "Peaks tested"),
                             ("up", "Higher in %s" % treat), ("down", "Lower in %s" % treat), ("med", "Median log2 change")],
                      numeric=("n", "up", "down", "med"))
        body += '<p class="sub">Counts at adjusted p below %g.</p>' % a.padj
        if spk and med and (spk[1] + spk[2]) > 0 and (med[1] + med[2]) == 0:
            lean = max(spk[1], spk[2]) / float(spk[1] + spk[2])
            if lean > 0.9:
                body += ('<div class="box warn"><b>Changes appear only under spike-in scaling and point one way.</b> '
                         "That is the pattern of a shift of the whole library. Rely on the control-antibody test and "
                         "on qPCR before treating these as site-specific.</div>")
        if skipped:
            body += '<div class="box warn"><b>The control-antibody test was skipped.</b> %s</div>' % esc(
                " ".join(open(skipped).read().split("\n")[2:3]))
        s = read_table(run.one(os.path.join(run.rel(d), name + "_enrichment_interaction_summary.tsv")))
        for r in s:
            if r.get("quantity") == "WARNING":
                body += '<div class="box warn"><b>Thin control.</b> %s</div>' % esc(r.get("value", ""))
        body += '<div class="grid">'
        for suffix, cap in (("_ma_plot.png", "Peak against peak."), ("_ma_plot_spikein.png", "Spike-in scaled."),
                            ("_enrichment_interaction_ma_plot.png", "Over the control antibody.")):
            body += img(run.one(os.path.join(run.rel(d), name + suffix)), cap, run)
        body += "</div>"
        for word in ("increased", "decreased"):
            lp = run.one("%s/%s/%s_in_%s.tsv" % (bench, name, word, treat))
            rows = read_table(lp)
            if lp is None:
                continue
            for r in rows:
                r["pos"] = "%s:%s-%s" % (r.get("chrom"), big(int(r.get("start", 0)) + 1), big(r.get("end")))
                sv = r.get("survives_enrichment_test", "NA")
                r["holds"] = tag({"yes": "good", "not_shown": "warn", "untestable": "na"}.get(sv, "na"), sv)
                r["lfc"] = r.get("log2fc_median_ratio") if r.get("significant_under") != "spikein_only" else r.get("log2fc_spikein")
            ny = sum(1 for r in rows if r.get("survives_enrichment_test") == "yes")
            body += "<h3>%s in %s: %s peaks, %s hold over the control antibody</h3>" % (word.capitalize(), esc(treat), big(len(rows)), big(ny))
            body += "<p>Full list: <code>%s</code></p>" % esc(run.rel(lp))
            if rows:
                body += "<details %s><summary>First %d</summary>%s</details>" % ("open" if word == "increased" else "", min(a.top_rows, len(rows)), table(
                    rows, [("rank", "Rank"), ("pos", "Position"), ("nearest_gene", "Nearest gene"), ("location", "Where"),
                           ("holds", "Holds over control"), ("significant_under", "Significant under"),
                           ("lfc", "log2 change"), ("priority", "Priority"), ("caution", "Caution")],
                    numeric=("rank", "lfc", "priority"), raw=("holds",), limit=a.top_rows))
            pages = run.many("%s/%s/%s_in_%s.tracks.page*.png" % (bench, name, word, treat))
            pages.sort(key=lambda p: int(re.search(r"page(\d+)", p).group(1)))
            if pages:
                body += "<details><summary>Genome tracks, first %d loci</summary>" % len(pages[:a.track_pages])
                for p in pages[:a.track_pages]:
                    body += img(p, "All replicates and the control antibody on one scale.", run)
                body += "<p>All loci: <code>%s</code></p></details>" % esc("%s/%s/%s_in_%s.tracks.pdf" % (bench, name, word, treat))
        gp = run.one("%s/%s/target_genes_increased_in_%s.tsv" % (bench, name, treat))
        if gp:
            body += "<h3>Genes nearest the increased peaks</h3><details><summary>First %d</summary>%s</details><p>Full list: <code>%s</code></p>" % (
                a.top_rows, table(read_table(gp), [("gene", "Gene"), ("n_peaks", "Peaks"), ("best_priority", "Best priority"),
                                                    ("largest_log2fc", "Largest log2 change"), ("locations", "Where")],
                                  numeric=("n_peaks", "best_priority", "largest_log2fc"), limit=a.top_rows), esc(run.rel(gp)))
    sec.append(("contrasts", "Changes between conditions", body or "<p>No comparison was run.</p>"))

    # ---- viral genomes ------------------------------------------------------------------
    vdir = "04_reporting/viral_genome_tracks"
    body = ""
    tables = run.many(vdir + "/*.binned_signal.tsv")
    for tp in tables:
        contig = os.path.basename(tp).replace(".binned_signal.tsv", "")
        pngs = run.many("%s/%s.*.png" % (vdir, contig))
        if not pngs:
            continue
        body += "<h3>%s</h3>" % esc(contig)
        for i, pth in enumerate(pngs):
            g = os.path.basename(pth)[len(contig) + 1:-4]
            v = verdicts.get(g)
            body += "<details %s><summary>%s %s</summary>%s</details>" % (
                "open" if i == 0 else "", esc(g), tag(v["kind"], v["word"]) if v else "",
                img(pth, "%s and its control antibody across %s." % (g, contig), run))
        body += "<p class=\"sub\">All groups as PDF: <code>%s/%s.tracks.pdf</code>. Plotted values: <code>%s</code></p>" % (
            esc(vdir), esc(contig), esc(run.rel(tp)))
    if body:
        body = ('<p>Signal across each whole viral genome, from the pipeline\'s bigWig files; the line under each '
                "figure title says how they were scaled. Purple rows are the target antibody, grey rows its control "
                "antibody.</p>"
                '<div class="box"><b>Reading these tracks</b><ul>'
                "<li>All rows of one figure share one y axis. Scales differ between figures.</li>"
                "<li>Where the control antibody follows the target along the genome, the signal reflects how much "
                "viral DNA is present or accessible, not where the antibody binds.</li>"
                "<li>A difference in height between two conditions can come from a different amount of viral DNA. "
                "The tracks alone cannot separate that from a difference in binding.</li></ul></div>") + body
        sec.append(("viral", "Viral genome", body))
    elif not tables:
        run.missing.append(("Whole-genome viral tracks", vdir + "/*.binned_signal.tsv"))

    # ---- viral peak calling, with its nulls ---------------------------------------------
    pdir = "04_reporting/virus_fixed_lambda"
    contig_dirs = sorted(set(os.path.dirname(p) for p in run.many(pdir + "/*/*")))
    if contig_dirs:
        body = ("<p>MACS2 on a viral contig with the genome size set to that contig, run together with the two "
                "comparisons that should return nothing: a control against another replicate of the same control, "
                "and the swapped call. A region is reported only after everything the nulls call has been "
                "subtracted.</p>"
                '<div class="box"><b>Why the nulls decide this</b><ul>'
                "<li>On a small genome at high coverage both target and control saturate, and a peak caller has no "
                "model of how much coverage varies between replicates by chance.</li>"
                "<li>Replicate agreement does not rescue it: a coverage artefact of library chemistry or of genome "
                "replication repeats across replicates as faithfully as a binding site does.</li>"
                "<li>So read the null bars first. If they are as long as the real ones, this contig cannot be "
                "thresholded into peaks and windowed counts are the method to use instead "
                "(<code>run_viral_window_db</code>).</li></ul></div>")
        colours = {"real": PURPLE, "null_control": GREY, "null_swapped": GREEN}
        shown = 0
        for cdir in contig_dirs:
            contig = os.path.basename(cdir)
            comps = read_table(os.path.join(run.root, cdir, contig + ".comparisons.tsv"))
            summ = read_table(os.path.join(run.root, cdir, contig + ".summary.tsv"))
            readme = os.path.join(run.root, cdir, "README.txt")
            note = ""
            if os.path.exists(readme):
                with open(readme) as fh:
                    txt = fh.read()
                m = re.search(r"VERDICT\s*\n\s*(.+?)\n\s*\n", txt, re.S)
                if m:
                    note = " ".join(m.group(1).split())
                elif "is not in the reference index" in txt:
                    note = " ".join(txt.split())
            if not comps and not note:
                continue
            shown += 1
            kind = "warn" if (note.startswith("NOT INTERPRETABLE") or note.startswith("Nothing survives")
                              or "not in the reference index" in note) else "box"
            block = '<div class="box %s"><b>%s</b><br>%s</div>' % (
                "warn" if kind == "warn" else "", esc(contig), esc(note)) if note else ""
            rows = [(r.get("comparison", ""), r.get("class", ""), int(r.get("n_regions") or 0)) for r in comps]
            block += inline_bars(rows, colours, " regions", " region")
            if summ:
                block += table(summ, [("group", "Group"), ("control", "Control"),
                                      ("fragments_on_contig", "Fragments on contig"),
                                      ("n_real_pooled", "Called"),
                                      ("n_also_called_by_a_null", "Also called by a null"),
                                      ("n_specific", "Outside every null"),
                                      ("n_specific_all_replicates", "And in every replicate")],
                               numeric=("fragments_on_contig", "n_real_pooled", "n_also_called_by_a_null",
                                        "n_specific", "n_specific_all_replicates"))
            png = run.one(cdir + "/" + contig + ".peak_controls.png", what=None)
            if png:
                block += img(png, "Regions called on %s by each comparison." % contig, run)
            body += "<details %s><summary>%s</summary>%s</details>" % (
                "open" if shown == 1 else "", esc(contig), block)
        if shown:
            body += ('<p class="sub">Regions left after the nulls: '
                     "<code>%s/&lt;contig&gt;/&lt;contig&gt;.all_reps.&lt;group&gt;.bed</code></p>" % esc(pdir))
            sec.append(("viralpeaks", "Viral peak calling", body))

    # ---- splice sites -------------------------------------------------------------------
    sdir = "04_reporting/splice_site_profile"
    pngs = run.many(sdir + "/*.splice_site_profile.png")
    if pngs:
        body = ('<p>Average signal per base across the exon-intron junctions of internal host exons: the intron before '
                "the 3' splice site into the exon, and the exon into the intron after the 5' splice site. Each target "
                "replicate has its paired control subtracted. Layout after Figure 1D of Glaich et al., Nucleic Acids "
                "Res 2019.</p>"
                '<div class="box"><b>Reading these profiles</b><ul>'
                "<li>Thin lines are the replicates. A feature that only one replicate shows should not be read.</li>"
                "<li>Exons carry more nucleosomes and more GC than introns, so many chromatin signals rise over exons. "
                "A rise that follows a histone reference is nucleosome occupancy, not binding at the junction.</li>"
                "<li>Every internal exon is averaged; none was selected for carrying signal.</li>"
                "<li>The y axis is a difference of scaled signal, so its size depends on how the libraries were "
                "scaled. Compare shapes, and compare heights only within one figure.</li></ul></div>")
        for i, pth in enumerate(pngs):
            g = os.path.basename(pth).replace(".splice_site_profile.png", "")
            v = verdicts.get(g)
            body += "<details %s><summary>%s %s</summary>%s</details>" % (
                "open" if i == 0 else "", esc(g), tag(v["kind"], v["word"]) if v else "",
                img(pth, "%s across exon-intron junctions." % g, run))
        body += "<p class=\"sub\">Values per position: <code>%s/splice_site_profile.tsv</code>. Exons used: <code>%s/internal_exons.bed</code></p>" % (esc(sdir), esc(sdir))
        by_contig = {}
        for pth in run.many(sdir + "/*/*.splice_site_profile.png"):
            by_contig.setdefault(os.path.basename(os.path.dirname(pth)), []).append(pth)
        for contig in sorted(by_contig):
            body += "<h3>Unique splice sites on %s</h3>" % esc(contig)
            body += ('<div class="box warn"><b>Tens of sites, not thousands.</b> On a compact genome many isoforms '
                     "share splice sites and the windows of neighbouring sites overlap, so the sites are not "
                     "independent, and one position can be exonic in one isoform and intronic in another. Each "
                     "unique site is counted once. Read these curves as a description; the number of sites is "
                     "printed on each panel.</div>")
            for i, pth in enumerate(by_contig[contig]):
                g = os.path.basename(pth).replace(".splice_site_profile.png", "")
                body += "<details %s><summary>%s</summary>%s</details>" % (
                    "open" if i == 0 else "", esc(g),
                    img(pth, "%s across the unique splice sites of %s." % (g, contig), run))
            body += "<p class=\"sub\">Sites used: <code>%s/%s/splice_sites.bed</code></p>" % (esc(sdir), esc(contig))
        sec.append(("splice", "Splice sites", body))
    else:
        run.missing.append(("Signal at splice sites", sdir + "/*.splice_site_profile.png"))

    # ---- motifs ------------------------------------------------------------------------
    body = ""
    mdirs = [d for d in run.many("03_peak_calling/09_homer_motifs/consensus_peaks/*") if os.path.isdir(d)]
    if not mdirs:
        run.missing.append(("HOMER known motifs", "03_peak_calling/09_homer_motifs/consensus_peaks/*/knownResults.txt"))
    for d in mdirs:
        kp = os.path.join(d, "knownResults.txt")
        if not os.path.isfile(kp):
            continue
        rows = []
        with open(kp) as fh:
            next(fh, None)
            for i, line in enumerate(fh, 1):
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or i > a.top_motifs:
                    break
                rows.append(dict(rank=i, name=f[0].split("/")[0], logo=motif_logo(os.path.join(d, "knownResults", "known%d.motif" % i)),
                                 p=f[2], q=f[4], t=f[6], b=f[8]))
        g = re.sub(r"_motifs$", "", os.path.basename(d))
        v = verdicts.get(g)
        body += "<h3>%s %s</h3>" % (esc(g), tag(v["kind"], v["word"]) if v else "")
        body += "<h3 style=\"font-size:17px;margin-top:6px\">Known motifs</h3>"
        body += table(rows, [("rank", "Rank"), ("name", "Known motif"), ("logo", "Logo"), ("p", "p"), ("q", "q (Benjamini)"),
                             ("t", "Peaks with motif"), ("b", "Background with motif")],
                      numeric=("rank", "p", "q", "t", "b"), raw=("logo",))
        body += denovo_table(d, a)
        body += "<p class=\"sub\">Full HOMER output: <code>%s</code></p>" % esc(run.rel(d))
    if body:
        body = ('<p>Known and de novo motifs enriched in each group\'s consensus peaks. Motifs are computed on all '
                "consensus peaks, not only the reproducible ones, so read them with the verdict beside the group "
                "name.</p>"
                '<div class="box"><b>De novo motifs need more caution than known ones.</b> HOMER searches for any '
                "enriched pattern, so it always returns something. Rule of thumb used here: a de novo motif with "
                "p above %g is marked weak, and so is one found in fewer than %g%% of the peaks. A simple repeat "
                "(for example GAGAGAGA) or a motif that disappears in the repeat check "
                "(<code>09_homer_motifs/repeat_check/</code>) is usually not a binding site. \"Best match\" is the "
                "known motif most similar to the pattern, with HOMER's similarity score; it is a guess at identity, "
                "not a finding.</div>" % (a.denovo_weak_p, a.denovo_min_pct)) + body
    sec.append(("motifs", "Motifs", body or "<p>No motif results were found.</p>"))

    files = [("Reproducible peaks, change lists, tracks, README", bench + "/"),
             ("Whole-genome viral tracks", "04_reporting/viral_genome_tracks/"),
             ("Signal at splice sites", "04_reporting/splice_site_profile/"),
             ("IGV session (load <code>all_regions.bed</code> from the folder above into it)", "04_reporting/igv/"),
             ("Signal tracks (bigWig)", "03_peak_calling/03_bed_to_bigwig/"),
             ("Called peaks per sample", "03_peak_calling/04_called_peaks/"),
             ("Differential tables and plots", "03_peak_calling/09_deseq2_analysis/"),
             ("Peak annotation", "03_peak_calling/10_peak_feature_annotation/"),
             ("Heatmaps over genes and peaks", "04_reporting/deeptools_heatmaps/")]
    sec.append(("files", "Where the files are", "<ul>%s</ul>" % "".join(
        "<li>%s: <code>%s</code></li>" % (t, esc(p)) for t, p in files)))
    return page("CUT&RUN results", "What can be taken to the bench, and how far each result can be trusted.",
                sec, run, "cutandrun_qc_report.html")


def main():
    ap = argparse.ArgumentParser(description="QC and results HTML pages for a finished CUT&RUN run.")
    ap.add_argument("--results", required=True, help="the pipeline's output folder")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--multiqc-data", default=None,
                    help="MultiQC data folder to read instead of <results>/04_reporting/multiqc/multiqc_data")
    ap.add_argument("--padj", type=float, default=0.05)
    ap.add_argument("--good-top100", type=int, default=50, help="percent of top-100 peaks recovered for a reproducible core")
    ap.add_argument("--weak-top100", type=int, default=20)
    ap.add_argument("--min-pairs-warn", type=float, default=3e6)
    ap.add_argument("--min-pairs-fail", type=float, default=1e6)
    ap.add_argument("--top-rows", type=int, default=25)
    ap.add_argument("--top-motifs", type=int, default=5)
    ap.add_argument("--track-pages", type=int, default=6)
    ap.add_argument("--denovo-weak-p", type=float, default=1e-12, help="de novo motifs with p above this are marked weak")
    ap.add_argument("--denovo-min-pct", type=float, default=5.0, help="... and those in fewer than this percent of peaks")
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args()
    if not os.path.isdir(a.results):
        sys.exit("ERROR: not a folder: " + a.results)
    os.makedirs(a.outdir, exist_ok=True)
    for name, build in (("cutandrun_qc_report.html", qc_report), ("cutandrun_results_report.html", results_report)):
        run = Run(a.results, a.multiqc_data)
        verdicts = group_verdicts(run, a)
        text = build(run, a, verdicts)
        with open(os.path.join(a.outdir, name), "w") as fh:
            fh.write(text)
        sys.stdout.write("%s: %.1f MB, %d parts not available\n" % (name, len(text) / 1e6, len(set(w for w, _ in run.missing))))


if __name__ == "__main__":
    main()
