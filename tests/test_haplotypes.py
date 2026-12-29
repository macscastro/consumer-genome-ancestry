"""Fast tests for the haplotype comparison, and checks of the files it ships with. They need numpy."""
import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from haplotype_input import alleles, genotypes, rates  # noqa: E402
from haplotype_report import closest, fit, load_profiles, shares, spread, your_lengths  # noqa: E402


def table(name):
    with open(ROOT / "haplotypes" / name) as fh:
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


if __name__ == "__main__":
    unittest.main()
