#!/usr/bin/env python3
# =============================================================================
# test_repeat_overlap.py
# Authors: Katharina E. Hayer, co-created with Claude
# Version: 1.0.0
# Date:    2026-11-30
#
# Fixture tests for bin/repeat_overlap.py. Standard library only.
# Run:  python3 tests/repeat_overlap/test_repeat_overlap.py
# =============================================================================

import gzip
import importlib.util
import math
import os
import random
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "..", "bin", "repeat_overlap.py")

spec = importlib.util.spec_from_file_location("repeat_overlap", SCRIPT)
ro = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ro)


def rmsk_line(chrom, s, e, name, cls, fam, strand="+"):
    f = ["585", "1000", "100", "10", "10", chrom, str(s), str(e), "-1000", strand,
         name, cls, fam, "1", "100", "0", "1"]
    return "\t".join(f) + "\n"


def run(args, cwd):
    return subprocess.run([sys.executable, SCRIPT] + args, cwd=cwd,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          universal_newlines=True)


def put(path, text):
    with open(path, "w") as fh:
        fh.writelines(text)


def nlines(path):
    with open(path) as fh:
        return fh.readlines()


def read_table(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


def read_log(path):
    out = {}
    with open(path) as fh:
        for l in fh:
            k, _, v = l.partition(":")
            out[k.strip()] = v.strip()
    return out


class Fixture(unittest.TestCase):
    """1,000 target peaks of which 300 sit on a MIR; 20,000 background windows
    of which 1,000 sit on a MIR. Alu is at 10% in both."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.d = self.tmp.name
        rep = []
        tg = []
        bg = []
        # targets on chr1, background on chr2, 10 kb apart so nothing collides
        for i in range(1000):
            c = 10000 * (i + 1)
            tg.append("chr1\t%d\t%d\tpk%d\t0\t+\n" % (c - 150, c + 150, i))
            if i < 300:
                rep.append(rmsk_line("chr1", c - 40, c + 40, "MIRb" if i % 2 else "MIR", "SINE", "MIR"))
            elif i < 400:
                rep.append(rmsk_line("chr1", c - 20, c + 200, "AluSx", "SINE", "Alu"))
        for i in range(20000):
            c = 10000 * (i + 1)
            bg.append("chr2\t%d\t%d\tbg%d\t0\t.\n" % (c - 100, c + 100, i))
            if i < 1000:
                rep.append(rmsk_line("chr2", c - 40, c + 40, "MIR", "SINE", "MIR"))
            elif i < 3000:
                rep.append(rmsk_line("chr2", c - 20, c + 200, "AluSx", "SINE", "Alu"))
        # 5 viral peaks, on a contig the annotation does not have
        for i in range(5):
            tg.append("HSV17_NR\t%d\t%d\tv%d\t0\t+\n" % (1000 * i + 100, 1000 * i + 400, i))
        with gzip.open(os.path.join(d, "rmsk.txt.gz"), "wt") as fh:
            fh.writelines(rep)
        put(os.path.join(d, "peaks.bed"), tg)
        put(os.path.join(d, "bg.bed"), bg)

    def tearDown(self):
        self.tmp.cleanup()

    def base(self, *extra):
        return ["--peaks", "peaks.bed", "--background", "bg.bed", "--repeats", "rmsk.txt.gz",
                "--size", "200", "--prefix", "t"] + list(extra)

    def test_auto_counts_and_filter(self):
        r = run(self.base(), self.d)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {(x["level"], x["repeat"]): x for x in read_table(os.path.join(self.d, "t.repeat_enrichment.tsv"))}
        mir = rows[("family", "SINE/MIR")]
        self.assertEqual(mir["n_target"], "300")
        self.assertEqual(mir["n_background"], "1000")
        self.assertAlmostEqual(float(mir["pct_target"]), 100.0 * 300 / 1005, places=2)
        self.assertAlmostEqual(float(mir["pct_background"]), 5.0, places=3)
        self.assertAlmostEqual(float(mir["ratio"]), (300 / 1005.0) / 0.05, places=2)
        self.assertEqual(mir["removed"], "yes")
        alu = rows[("family", "SINE/Alu")]
        self.assertEqual(alu["n_target"], "100")
        self.assertEqual(alu["n_background"], "2000")
        self.assertEqual(alu["removed"], "no")      # 10% in both: ratio ~1
        self.assertEqual(rows[("name", "MIRb")]["n_target"], "150")
        self.assertEqual(rows[("class", "SINE")]["n_target"], "400")

        kept = nlines(os.path.join(self.d, "t.norepeat.bed"))
        self.assertEqual(len(kept), 705)            # 1005 - 300
        self.assertTrue(all(len(l.split("\t")) == 6 for l in kept))   # lines untouched
        self.assertEqual(sum(1 for l in kept if l.startswith("HSV17_NR")), 5)
        bgk = nlines(os.path.join(self.d, "norepeat_bg", "t.norepeat_background.bed"))
        self.assertEqual(len(bgk), 19000)
        log = read_log(os.path.join(self.d, "t.repeat_overlap.log"))
        self.assertEqual(log["HOMER rerun"], "yes")
        self.assertTrue(log["targets off annotation"].startswith("5 "))

    def test_given_size_and_filter_none(self):
        # --size given scans the 300 bp peak as it is; --filter none reports
        # and writes no filtered set
        r = run(self.base("--size", "given", "--filter", "none"), self.d)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {(x["level"], x["repeat"]): x for x in read_table(os.path.join(self.d, "t.repeat_enrichment.tsv"))}
        self.assertEqual(rows[("family", "SINE/MIR")]["n_target"], "300")
        self.assertEqual(rows[("family", "SINE/MIR")]["removed"], "no")
        self.assertFalse(os.path.exists(os.path.join(self.d, "t.norepeat.bed")))
        log = read_log(os.path.join(self.d, "t.repeat_overlap.log"))
        self.assertEqual(log["HOMER rerun"], "no")
        self.assertEqual(log["window"], "peak as given")

    def test_min_overlap(self):
        # one peak, one repeat touching the 200 bp window by exactly 5 bp
        d = self.d
        put(os.path.join(d, "one.bed"), "chr1\t1000\t1200\tp\n")
        put(os.path.join(d, "one.rep.bed"), "chr1\t1195\t1400\tL2a#LINE/L2\n")
        for mo, expect in (("5", "1"), ("6", "0")):
            r = run(["--peaks", "one.bed", "--repeats", "one.rep.bed", "--size", "200",
                     "--prefix", "o", "--filter", "none", "--min-overlap", mo], d)
            self.assertEqual(r.returncode, 0, r.stderr)
            rows = read_table(os.path.join(d, "o.repeat_enrichment.tsv"))
            n = [x for x in rows if x["level"] == "family"]
            got = n[0]["n_target"] if n else "0"
            self.assertEqual(got, expect, "min-overlap %s" % mo)

    def test_regex_filter_matches_family_not_substring(self):
        r = run(self.base("--filter", "MIR"), self.d)
        self.assertEqual(r.returncode, 0, r.stderr)
        rows = {(x["level"], x["repeat"]): x for x in read_table(os.path.join(self.d, "t.repeat_enrichment.tsv"))}
        self.assertEqual(rows[("family", "SINE/MIR")]["removed"], "yes")
        self.assertEqual(rows[("name", "MIR")]["removed"], "yes")
        self.assertEqual(rows[("name", "MIRb")]["removed"], "yes")  # via its family
        self.assertEqual(rows[("name", "AluSx")]["removed"], "no")
        self.assertEqual(rows[("class", "SINE")]["removed"], "partly")
        self.assertEqual(len(nlines(os.path.join(self.d, "t.norepeat.bed"))), 705)
        r = run(self.base("--filter", "SINE", "--prefix", "s"), self.d)
        self.assertEqual(len(nlines(os.path.join(self.d, "s.norepeat.bed"))), 605)

    def test_no_background(self):
        a = ["--peaks", "peaks.bed", "--repeats", "rmsk.txt.gz", "--prefix", "n"]
        r = run(a, self.d)                      # auto cannot judge without bg
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertFalse(os.path.exists(os.path.join(self.d, "n.norepeat.bed")))
        r = run(a + ["--filter", "MIR"], self.d)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(os.path.exists(os.path.join(self.d, "norepeat_bg", "NO_FILE")))
        self.assertIn("WARNING", read_log(os.path.join(self.d, "n.repeat_overlap.log"))["note"])
        # the pipeline passes the sentinel file itself when there is no background
        put(os.path.join(self.d, "NO_FILE"), "")
        r = run(a + ["--background", "NO_FILE", "--prefix", "m"], self.d)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(read_log(os.path.join(self.d, "m.repeat_overlap.log"))["background"], "none")

    def test_min_remaining(self):
        r = run(self.base("--min-remaining", "800"), self.d)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertFalse(os.path.exists(os.path.join(self.d, "t.norepeat.bed")))
        self.assertIn("below --min-remaining", read_log(os.path.join(self.d, "t.repeat_overlap.log"))["note"])

    def test_contig_mismatch_is_fatal(self):
        put(os.path.join(self.d, "nochr.bed"), "1\t100\t400\tp\n2\t100\t400\tq\n")
        r = run(["--peaks", "nochr.bed", "--repeats", "rmsk.txt.gz", "--prefix", "x"], self.d)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("chr prefix", r.stderr)

    def test_bad_regex_and_empty_annotation(self):
        r = run(self.base("--filter", "MIR("), self.d)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("regular expression", r.stderr)
        put(os.path.join(self.d, "junk.txt"), "not a repeat file\n")
        r = run(["--peaks", "peaks.bed", "--repeats", "junk.txt", "--prefix", "j"], self.d)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("no repeat intervals", r.stderr)


class Units(unittest.TestCase):

    def test_formats(self):
        self.assertEqual(ro.parse_repeat_line(rmsk_line("chr1", 10, 50, "MIRb", "SINE", "MIR")),
                         ("chr1", 10, 50, "MIRb", "SINE", "MIR"))
        out = "  463   1.3  0.6  1.7  chr1        11    50 (248956372) +  MIRb      SINE/MIR    1  463    (0)      1\n"
        self.assertEqual(ro.parse_repeat_line(out), ("chr1", 10, 50, "MIRb", "SINE", "MIR"))   # 1-based -> 0-based
        outc = "  463   1.3  0.6  1.7  chr1        11    50 (248956372) C  (TG)n      Simple_repeat    (0)  463    1      2 *\n"
        self.assertEqual(ro.parse_repeat_line(outc), ("chr1", 10, 50, "(TG)n", "Simple_repeat", "Simple_repeat"))
        self.assertEqual(ro.parse_repeat_line("chr1\t10\t50\tAluSx#SINE/Alu\t0\t+\n"),
                         ("chr1", 10, 50, "AluSx", "SINE", "Alu"))
        self.assertEqual(ro.parse_repeat_line("chr1\t10\t50\tAluSx\n"), ("chr1", 10, 50, "AluSx", "NA", "AluSx"))
        self.assertIsNone(ro.parse_repeat_line("   SW   perc perc perc  query     position in query\n"))
        self.assertIsNone(ro.parse_repeat_line("score   div. del. ins.  sequence  begin end\n"))

    def test_window(self):
        self.assertEqual(ro.window(1000, 1300, 200), (1050, 1250))
        self.assertEqual(ro.window(1000, 1300, None), (1000, 1300))
        self.assertEqual(ro.window(0, 60, 200), (0, 130))        # clipped at 0

    def test_overlap_against_brute_force(self):
        # unsorted input, nested and overlapping repeats
        rnd = random.Random(7)
        rep = ro.RepeatIndex()
        ivs = []
        for i in range(3000):
            s = rnd.randrange(0, 200000)
            e = s + rnd.choice([5, 30, 300, 6000, 40000])
            ivs.append((s, e, i % 17))
            rep.add("c", s, e, "n%d" % (i % 17), "C", "F")
        rep.finish()
        for _ in range(3000):
            s = rnd.randrange(0, 210000)
            e = s + rnd.choice([1, 20, 200, 3000])
            for mo in (1, 10):
                want = set()
                for rs, re_, k in ivs:
                    ov = min(re_, e) - max(rs, s)
                    if ov > 0 and ov >= min(mo, re_ - rs, e - s):
                        want.add("n%d" % k)
                got = set(rep.triples[t][0] for t in rep.overlaps("c", s, e, mo))
                self.assertEqual(got, want)

    def test_hypergeom_against_exact(self):
        def exact(k, N, K, n):
            tot = math.comb(N, n)
            return sum(math.comb(K, j) * math.comb(N - K, n - j) for j in range(k, min(K, n) + 1)) / tot
        for (k, N, K, n) in [(0, 50, 10, 5), (3, 50, 10, 5), (5, 50, 10, 5), (6, 50, 10, 5),
                             (30, 2000, 100, 300), (1, 2000, 100, 300), (80, 2000, 100, 300)]:
            self.assertAlmostEqual(ro.hypergeom_sf(k, N, K, n) / max(exact(k, N, K, n), 1e-300),
                                   1.0 if exact(k, N, K, n) > 0 else 0.0, places=6)
        # scale of a real run: must not overflow and must be a probability
        p = ro.hypergeom_sf(2200, 24718 + 4710471, 2200 + 380000, 24718)
        self.assertTrue(0.0 <= p <= 1.0)

    def test_bh(self):
        q = ro.benjamini_hochberg([0.01, 0.04, 0.03, 0.5])
        for got, want in zip(q, [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.5]):
            self.assertAlmostEqual(got, want)


if __name__ == "__main__":
    unittest.main(verbosity=1)
