"""Fast tests for the haplotype comparison, and checks of the files it ships with. They need numpy."""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from haplotype_input import alleles, genotypes, rates  # noqa: E402
from haplotype_report import (  # noqa: E402
    closest, fit, load_profiles, shares, sparse_warning, spread, your_lengths)


def table(name, folder="haplotypes"):
    with open(ROOT / folder / name) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class TestInput(unittest.TestCase):
    def test_rates_are_per_bp_and_never_zero_between_snps(self):
        r = rates([100, 200, 400, 500], [100, 200, 400, 500], [0, 1, 1, 3])
        np.testing.assert_allclose(r, [1e-4, 1e-15, 2e-4, 0])

    def test_genotypes_are_kept_by_position_and_alleles(self):
        g = genotypes("5\tA\tG\t0|1\t1|1\n5\tA\tT\t0|0\t0|1\n")
        self.assertEqual(g[("5", "A", "T")], ["0|0", "0|1"])

    def test_alleles_are_read_in_order(self):
        two = alleles(["0|1", "1|1", "0|0"], 3)
        self.assertEqual([chr(c) for c in two.reshape(-1)], list("011100"))

    def test_alleles_refuses_anything_missing_unphased_or_of_the_wrong_length(self):
        self.assertIsNone(alleles(["0|1", ".|."], 2))
        self.assertIsNone(alleles(["0|1", "0/1"], 2))
        self.assertIsNone(alleles(["0|1"], 2))


class TestReport(unittest.TestCase):
    def setUp(self):
        self.profiles = shares(np.array([[8., 1, 1, 1], [5, 4, 1, 1], [1, 1, 8, 2], [1, 1, 3, 7]]))
        self.groups = ["a", "b", "c", "d"]
        self.region = {"a": "one", "b": "one", "c": "two", "d": "two"}

    def test_a_mixture_is_found_again(self):
        s, misfit = fit(0.7 * self.profiles[0] + 0.3 * self.profiles[3], self.profiles, np.ones(4))
        np.testing.assert_allclose(s, [0.7, 0, 0, 0.3], atol=1e-3)
        self.assertLess(misfit, 1e-8)

    def test_closest_group_of_a_region(self):
        you = 0.6 * self.profiles[1] + 0.4 * self.profiles[2]
        members, misfit = closest(self.profiles, you, self.groups, self.region, "one")
        self.assertEqual(members, [0, 1])
        self.assertEqual(misfit.argmin(), 1)

    def test_no_spread_when_every_chromosome_agrees(self):
        self.assertEqual(spread(np.ones((22, 2))).tolist(), [0, 0])

    def test_lengths_are_added_by_group(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "chr1.txt"
            path.write_text("Recipient p1 p2 p3\nYOU 1.5 2 4\n")
            self.assertEqual(your_lengths(path, {"p1": "x", "p2": "y", "p3": "x"}, ["x", "y"]).tolist(), [5.5, 2])


class TestShippedFiles(unittest.TestCase):
    def test_groups_people_and_profiles_agree(self):
        chroms, groups, lengths = load_profiles(ROOT / "haplotypes" / "profiles.npz")
        people, info = table("people.tsv"), table("groups.tsv")
        self.assertEqual(chroms, [str(c) for c in range(1, 23)])
        self.assertEqual(lengths.shape, (22, len(groups), len(groups)))
        self.assertTrue(np.isfinite(lengths).all() and (lengths >= 0).all())
        self.assertEqual(groups, [r["group"] for r in info])
        self.assertEqual(len({r["person"] for r in people}), 1598)
        for r in info:
            self.assertEqual(sum(p["group"] == r["group"] for p in people), int(r["people"]))

    def test_every_group_copies_most_from_its_own_region(self):
        _, groups, lengths = load_profiles(ROOT / "haplotypes" / "profiles.npz")
        region = np.array([r["region"] for r in table("groups.tsv")])
        total = shares(lengths.sum(0))
        for g, row in zip(range(len(groups)), total):
            by = {r: row[region == r].sum() for r in set(region)}
            self.assertEqual(max(by, key=by.get), region[g], groups[g])

    def test_snp_list_holds_only_places_and_alleles(self):
        with gzip.open(ROOT / "haplotypes" / "snps.b38.tsv.gz", "rt") as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh]
        self.assertEqual(len(rows), 554760)
        self.assertTrue(all(len(r) == 4 and len(r[2]) == len(r[3]) == 1 for r in rows))
        self.assertEqual(len({(r[0], r[1]) for r in rows}), len(rows))


class TestShippedClusters(unittest.TestCase):
    """The clusters fineSTRUCTURE found among the same 1,598 people, used by run_haplotypes.sh --clusters."""

    folder = "haplotypes/clusters"

    def test_clusters_people_and_profiles_agree(self):
        chroms, groups, lengths = load_profiles(ROOT / "haplotypes" / "clusters" / "profiles.npz")
        people, info = table("people.tsv", self.folder), table("groups.tsv", self.folder)
        self.assertEqual(chroms, [str(c) for c in range(1, 23)])
        self.assertEqual(lengths.shape, (22, len(groups), len(groups)))
        self.assertTrue(np.isfinite(lengths).all() and (lengths >= 0).all())
        self.assertEqual(groups, [r["group"] for r in info])
        self.assertEqual(len({r["person"] for r in people}), 1598)
        for r in info:
            self.assertEqual(sum(p["group"] == r["group"] for p in people), int(r["people"]))

    def test_the_same_people_are_in_both_tables(self):
        self.assertEqual({r["person"] for r in table("people.tsv")},
                         {r["person"] for r in table("people.tsv", self.folder)})

    def test_only_clusters_of_two_or_more_are_sources(self):
        for r in table("groups.tsv", self.folder):
            self.assertEqual(r["source"], "yes" if int(r["people"]) > 1 else "no", r["group"])
        self.assertTrue(any(r["source"] == "yes" for r in table("groups.tsv", self.folder)))

    def test_every_cluster_of_two_or_more_is_nearest_a_cluster_of_its_own_region(self):
        """Per donor person, since the regions hold very different numbers of clusters and people."""
        _, groups, lengths = load_profiles(ROOT / "haplotypes" / "clusters" / "profiles.npz")
        info = table("groups.tsv", self.folder)
        region = np.array([r["region"] for r in info])
        people = np.array([int(r["people"]) for r in info], float)
        per_person = shares(lengths.sum(0)) / people
        for g, row in enumerate(per_person):
            if people[g] < 2:
                continue
            others = row.copy()
            others[g] = -1
            self.assertEqual(region[others.argmax()], region[g], groups[g])

# A stand-in for Rscript: it reads SOURCEFIND's own input files and writes the shape of output it writes,
# putting all the weight on the first surrogate. It lets the whole report be tested without R.
FAKE_RSCRIPT = """#!/usr/bin/env python3
import sys
a = dict(zip(sys.argv[2:-1:2], sys.argv[3::2]))
settings = dict(line.split(": ", 1) for line in open(a["-p"]).read().splitlines() if ": " in line)
surrogates = settings["surrogate.popnames"].split()
donors = settings["copyvector.popnames"].split()
rows = [line.split()[0] for line in open(a["-c"])][1:]
assert rows[-1] == "YOU" and rows[:-1] == surrogates, (rows, surrogates)
assert len(open(a["-c"]).readline().split()) == len(donors) + 1
with open(a["-o"], "w") as fh:
    fh.write("header\\n")
    fh.write("i post.prob " + " ".join(surrogates) + "\\n")
    for i in range(3):
        fh.write(f"{i} 0.1 " + " ".join("1" if k == 0 else "0" for k in range(len(surrogates))) + "\\n")
"""


class TestWholeReport(unittest.TestCase):
    """The report end to end, on a tiny made-up reference, with a stand-in for SOURCEFIND."""

    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        rscript = self.dir / "rscript"
        rscript.write_text(FAKE_RSCRIPT)
        rscript.chmod(0o755)
        self.rscript = rscript
        (self.dir / "sourcefind.R").write_text("")
        groups = ["C1", "C2", "C3"]
        rng = np.random.default_rng(0)
        lengths = rng.random((3, 3, 3)) + np.eye(3)
        np.savez(self.dir / "profiles.npz", chroms=["1", "2", "3"], groups=groups, lengths=lengths)
        (self.dir / "groups.tsv").write_text(
            "group\tname\tregion\tpeople\tsource\n"
            "C1\tSpain (4)\tEurope\t4\tyes\n"
            "C2\tYoruba (3)\tSub-Saharan Africa\t3\tyes\n"
            "C3\tMaya (1)\tIndigenous Americas\t1\tno\n")
        (self.dir / "people.tsv").write_text(
            "person\tpopulation\tgroup\n" + "".join(f"P{i}\tx\tC{i % 3 + 1}\n" for i in range(8)))
        for c in "123":
            (self.dir / f"chr{c}.txt").write_text(
                "x " + " ".join(f"P{i}" for i in range(8)) + "\nYOU " + " ".join("1.5" for _ in range(8)) + "\n")

    def run_report(self, *extra):
        out = self.dir / "report.md"
        cmd = [sys.executable, str(ROOT / "scripts" / "haplotype_report.py"),
               "--profiles", str(self.dir / "profiles.npz"), "--people", str(self.dir / "people.tsv"),
               "--groups", str(self.dir / "groups.tsv"), "--sourcefind", str(self.dir / "sourcefind.R"),
               "--scratch", str(self.dir / "work"), "--out", str(out), "--rscript", str(self.rscript),
               "--painted", *[str(self.dir / f"chr{c}.txt") for c in "123"], "--chroms", "1", "2", "3", *extra]
        done = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        return out.read_text()

    def test_a_sparse_chip_puts_the_warning_in_the_report(self):
        snps = self.dir / "snps.txt"
        snps.write_text("131545 of the 554760 SNPs of the painted reference are in your file (23.7%)\n")
        self.assertIn("rough guide only", self.run_report("--snps", str(snps)))

    def test_a_cluster_of_one_is_copied_from_but_is_no_source(self):
        text = self.run_report("--kind", "cluster")
        self.assertIn("clusters", text)
        self.assertIn("Spain (4)", text)
        self.assertNotIn("Maya (1)", text)  # a source table never holds the one-person cluster
        self.assertIn("**Indigenous Americas:** less than 2%, too little to compare clusters.", text)
        self.assertNotIn("| Indigenous Americas |", text)  # no source there, so no row in the region table
        shares_tsv = (self.dir / "shares.tsv").read_text().splitlines()
        self.assertEqual([line.split("\t")[1] for line in shares_tsv[1:]], ["C1", "C2"])

    def test_the_group_report_still_reads_as_groups(self):
        text = self.run_report()
        self.assertIn("present-day groups", text)
        self.assertNotIn("fineSTRUCTURE", text)


if __name__ == "__main__":
    unittest.main()


class TestSparseWarning(unittest.TestCase):
    """The report warns when the chip carries few of the painted SNPs, and not when it carries nearly all."""

    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())

    def snps(self, k, n):
        path = self.dir / "snps.txt"
        path.write_text(f"{k} of the {n} SNPs of the painted reference are in your file ({100 * k / n:.1f}%)\n")
        return str(path)

    def test_a_quarter_of_the_snps_warns(self):
        text = "\n".join(sparse_warning(self.snps(131545, 554760)))
        self.assertIn("24%", text)
        self.assertIn("imputed genotypes", text)

    def test_a_full_chip_does_not_warn(self):
        self.assertEqual(sparse_warning(self.snps(554760, 554760)), [])
        self.assertEqual(sparse_warning(self.snps(520000, 554760)), [])

    def test_no_file_and_no_count_are_quiet(self):
        self.assertEqual(sparse_warning(None), [])
        (self.dir / "empty.txt").write_text("nothing here\n")
        self.assertEqual(sparse_warning(str(self.dir / "empty.txt")), [])


class TestChoosingTheTable(unittest.TestCase):
    """Which painted reference fits a file: the default one, or a table made for an older chip."""

    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        (self.dir / "chips" / "old").mkdir(parents=True)
        self.rows = [f"chr{c}\t{i}\tA\tG\n" for c in (1, 2) for i in range(500)]
        self.write(self.dir / "snps.b38.tsv.gz", self.rows)
        self.write(self.dir / "chips" / "old" / "snps.b38.tsv.gz", self.rows[:200])

    def write(self, path, rows):
        with gzip.open(path, "wt") as fh:
            fh.writelines(rows)

    def choose(self, typed, *extra):
        (self.dir / "typed.tsv").write_text("".join(typed))
        done = subprocess.run([sys.executable, str(ROOT / "scripts" / "haplotype_table.py"),
                               "--typed", str(self.dir / "typed.tsv"), "--tables", str(self.dir),
                               "--report", str(self.dir / "report.txt"), *extra], capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        return done.stdout.strip()

    def test_a_full_file_keeps_the_default_table(self):
        self.assertEqual(self.choose(self.rows[:950]), "")

    def test_an_older_chip_gets_its_own_table(self):
        self.assertEqual(self.choose(self.rows[:195]), "old")

    def test_the_report_gives_both_tables(self):
        self.choose(self.rows[:195])
        report = {line.split("\t")[0]: line.split("\t")[3].strip() for line in open(self.dir / "report.txt")}
        self.assertEqual(report["old"], "97.5%")
        # Only chromosome 1 is in the file, so only its 500 SNPs of the default table are counted.
        self.assertEqual(report["default"], "39.0%")

    def test_a_file_that_fits_nothing_still_names_the_closest(self):
        self.assertEqual(self.choose(self.rows[:100]), "old")

    def test_only_the_chromosomes_of_the_file_are_counted(self):
        self.assertEqual(self.choose([r for r in self.rows if r.startswith("chr1\t")][:480]), "")
