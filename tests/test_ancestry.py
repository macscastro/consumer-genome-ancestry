"""Fast tests for local ancestry and ROH helpers. They need numpy and matplotlib."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from local_ancestry import choose_references, intervals, segments, trade_places  # noqa: E402
from roh import class_name, class_of, covered_mb  # noqa: E402

PEOPLE = {"a": ("1000 Genomes", "YRI", "Africa"), "b": ("1000 Genomes", "IBS", "Europe"),
          "c": ("1000 Genomes", "IBS", "Europe"), "d": ("HGDP", "Surui", "Indigenous Americas")}


class TestReferences(unittest.TestCase):
    def choose(self, groups, exclude=()):
        return choose_references(groups, set(exclude), PEOPLE, {"c"}, ["a", "b", "c", "d", "SAMPLE"])

    def test_children_and_excluded_people_are_left_out(self):
        groups = {"Africa": ["YRI"], "Europe": ["IBS"], "Americas": ["Surui"]}
        self.assertEqual(self.choose(groups, ["d"]), {"a": "Africa", "b": "Europe"})

    def test_misspelt_and_repeated_populations_are_refused(self):
        with self.assertRaisesRegex(SystemExit, "Unknown populations.*Iberian"):
            self.choose({"Europe": ["Iberian"], "Africa": ["YRI"]})
        with self.assertRaisesRegex(SystemExit, "two ancestry groups"):
            self.choose({"One": ["YRI"], "Two": ["YRI"]})


class TestPainting(unittest.TestCase):
    def test_gaps_are_not_painted(self):
        start, end = intervals([100, 200, 5_000_000, 5_000_100])
        self.assertEqual(list(start), [100, 150, 5_000_000, 5_000_050])
        self.assertEqual(list(end), [150, 200, 5_000_050, 5_000_100])
        self.assertEqual(segments(start, end, ["A"] * 4),
                         [[100, 200, "A", 2], [5_000_000, 5_000_100, "A", 2]])

    def test_label_change_starts_a_segment(self):
        start, end = intervals([0, 10, 20])
        self.assertEqual([s[2:] for s in segments(start, end, ["A", "A", "B"])], [["A", 2], ["B", 1]])


class TestTradePlaces(unittest.TestCase):
    @staticmethod
    def probs(copy1, copy2, sure=0.98):
        """Probabilities for two groups. '?' is a SNP where both groups are equally likely."""
        value = {"A": [sure, 1 - sure], "E": [1 - sure, sure], "?": [0.5, 0.5]}
        return np.array([[value[a], value[b]] for a, b in zip(copy1, copy2)])

    @staticmethod
    def swaps(q, shortest=0):
        return trade_places(np.arange(len(q)) * 1000, q, 0.9, shortest)  # one SNP every 1,000 bp

    def repaired(self, copy1, copy2, shortest=0):
        q = self.probs(copy1, copy2)
        swap = self.swaps(q, shortest)
        q[swap] = q[swap][:, ::-1]
        return ["".join("AE"[k] for k in q[:, copy].argmax(1)) for copy in (0, 1)]

    def test_copies_that_trade_groups_are_exchanged_back(self):
        self.assertEqual(sorted(self.repaired("AAAEEEAAA", "EEEAAAEEE")), ["A" * 9, "E" * 9])

    def test_trades_whose_changes_are_a_little_apart_are_found(self):
        # Both copies are European for two SNPs, then they have traded groups.
        copies = "A" * 8 + "E" * 12, "E" * 10 + "A" * 10
        self.assertEqual(self.repaired(*copies), list(copies))
        self.assertEqual(sorted(self.repaired(*copies, shortest=5000)), ["A" * 8 + "EE" + "A" * 10, "E" * 20])

    def test_nothing_is_exchanged_if_every_piece_is_short(self):
        self.assertFalse(self.swaps(self.probs("AAEE", "EEAA"), shortest=50_000).any())

    def test_real_changes_in_one_copy_are_kept(self):
        self.assertEqual(self.repaired("AAAEEEEEE", "EEEEEEAAA"), ["AAAEEEEEE", "EEEEEEAAA"])
        self.assertFalse(self.swaps(self.probs("AAAAEEEE", "EEEEEEEE")).any())

    def test_nothing_is_exchanged_without_sure_snps(self):
        self.assertFalse(self.swaps(self.probs("????", "????")).any())

    def test_genome_wide_shares_do_not_change(self):
        q = self.probs("AAA??EEEA", "EEE??AAAE")
        fixed = q.copy()
        swap = self.swaps(q)
        fixed[swap] = fixed[swap][:, ::-1]
        np.testing.assert_allclose(fixed.sum((0, 1)), q.sum((0, 1)))


class TestRoh(unittest.TestCase):
    def test_classes(self):
        self.assertEqual([class_of(x) for x in (1.5, 3.9, 4, 8, 60)], [0, 0, 1, 2, 2])
        self.assertEqual(class_name(2), "8 Mb or more")

    def test_covered_length_skips_gaps_and_chromosome_ends(self):
        with tempfile.TemporaryDirectory() as tmp:
            bim = Path(tmp) / "x.bim"
            bim.write_text("".join(f"{c} s 0 {p} A G\n" for c, p in
                                   ((1, 0), (1, 500_000), (1, 9_000_000), (2, 100), (2, 600_100))))
            self.assertAlmostEqual(covered_mb(bim), 1.1)


if __name__ == "__main__":
    unittest.main()
