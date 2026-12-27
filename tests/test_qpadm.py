"""Fast tests for the qpAdm step. They need numpy, scipy and matplotlib."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from f4fit import F4, read_bed  # noqa: E402
from qpadm import candidates, check_populations, choose, group_ranges, parse, north_africa_note  # noqa: E402


def write_bed(prefix, genotypes, positions):
    """genotypes[SNP, person]: copies of the first allele, or -1."""
    code = np.array([3, 2, 0, 1], np.uint8)[genotypes]  # -1 picks the last one
    code = np.pad(code, ((0, 0), (0, -code.shape[1] % 4)))
    packed = sum(code[:, k::4] << (2 * k) for k in range(4)).astype(np.uint8)
    Path(f"{prefix}.bed").write_bytes(b"\x6c\x1b\x01" + packed.tobytes())
    Path(f"{prefix}.bim").write_text(
        "".join(f"1\ts{p}\t0\t{p}\tA\tC\n" for p in positions))
    Path(f"{prefix}.fam").write_text("".join(f"{k} {k} 0 0 0 -9\n" for k in range(genotypes.shape[1])))


class TestFit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        """Sources A, B and C, each with a sister outgroup. The target is 70% A and 30% B."""
        rng = np.random.default_rng(1)
        n = 40_000
        drift = lambda f, size: np.clip(f + rng.normal(0, size, n) * np.sqrt(f * (1 - f)), 0.01, 0.99)
        root = rng.uniform(0.1, 0.9, n)
        freq = {"Out": drift(root, 0.2)}
        for name in "ABC":
            stem = drift(root, 0.35)
            freq[name], freq["r" + name] = drift(stem, 0.1), drift(stem, 0.1)
        freq["YOU"] = 0.7 * freq["A"] + 0.3 * freq["B"]
        cls.people = [p for p in freq for _ in range(1 if p == "YOU" else 15)]
        cls.genotypes = np.column_stack([rng.binomial(2, freq[p]) for p in cls.people])
        cls.genotypes[5, 3] = -1
        cls.folder = tempfile.TemporaryDirectory()
        cls.prefix = Path(cls.folder.name) / "data"
        write_bed(cls.prefix, cls.genotypes, np.arange(1, n + 1) * 10_000)
        cls.f4 = F4(cls.prefix, cls.people)
        cls.right = ["Out", "rA", "rB", "rC"]

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def test_bed_reader(self):
        (_, positions, genotypes), = read_bed(self.prefix)
        self.assertEqual(positions[0], 10_000)
        np.testing.assert_array_equal(genotypes, self.genotypes)

    def test_true_model_fits_and_gives_the_shares(self):
        m = self.f4.fit("YOU", ["A", "B"], self.right)
        self.assertGreater(m["p"], 0.01)
        self.assertLess(abs(m["weights"][0] - 0.7), 3 * m["se"][0])
        self.assertLess(m["se"][0], 0.05)
        self.assertEqual(m["dof"], 2)

    def test_wrong_models_are_rejected(self):
        for sources in (["A"], ["B"], ["A", "C"]):
            self.assertLess(self.f4.fit("YOU", sources, self.right)["p"], 1e-4)

    def test_an_extra_source_never_fits_worse(self):
        two = self.f4.fit("YOU", ["A", "B"], self.right)
        three = self.f4.fit("YOU", ["A", "B", "C"], self.right)
        self.assertLessEqual(three["chisq"], two["chisq"] + 1e-3)
        self.assertLess(abs(three["weights"][2]), 3 * three["se"][2])


class TestSearch(unittest.TestCase):
    def test_candidates_take_one_population_per_group(self):
        models = list(candidates({"X": ["a", "b"], "Y": ["c"]}))
        self.assertEqual(sorted(models), [["a"], ["a", "c"], ["b"], ["b", "c"], ["c"]])

    def test_a_source_must_earn_its_place(self):
        one = {"sources": ("a",), "weights": [1.0], "chisq": 8.0, "p": 0.4}
        useless = {"sources": ("a", "c"), "weights": [0.99, 0.01], "chisq": 7.5, "p": 0.4}
        negative = {"sources": ("b", "c"), "weights": [1.1, -0.1], "chisq": 0.1, "p": 0.9}
        rejected = {"sources": ("b",), "weights": [1.0], "chisq": 90.0, "p": 1e-9}
        good, close = choose([useless, negative, rejected, one], 0.05)
        self.assertEqual(good, [one, useless])
        self.assertEqual(close, [one, useless])
        self.assertEqual(group_ranges(close, {"a": "X", "c": "Y"}), {"X": (0.99, 1.0), "Y": (0, 0.01)})
        self.assertEqual(choose([negative, rejected], 0.05), ([], []))

    def test_bad_settings_are_refused(self):
        known = {"a", "b", "c", "o"}
        with self.assertRaisesRegex(SystemExit, "Unknown populations.*zz"):
            check_populations({"X": ["zz"]}, ["o", "b"], known)
        with self.assertRaisesRegex(SystemExit, "Used twice.*a"):
            check_populations({"X": ["a"]}, ["a", "o"], known)
        with self.assertRaisesRegex(SystemExit, "more populations"):
            check_populations({"X": ["a"], "Y": ["b"]}, ["c", "o"], known)

    def test_admixtools_output(self):
        text = ("f4rank: 1 dof:      7 chisq:    12.191 tail:         0.0578466195 dofdiff:  8\n"
                "best coefficients:     1.044    -0.044 \n      std. errors:     0.050     0.050 \n")
        self.assertEqual(parse(text, 2), (0.0578466195, [1.044, -0.044], [0.05, 0.05]))


class TestNorthAfricaNote(unittest.TestCase):
    def test_note_depends_on_the_sources(self):
        self.assertIn("share of IBS", north_africa_note({"Europe": ["IBS", "TSI"]}))
        self.assertNotIn("IBS", north_africa_note({"Europe": ["GBR"]}))
        self.assertIsNone(north_africa_note({"Europe": ["IBS"], "North Africa": ["Mozabite"]}))


if __name__ == "__main__":
    unittest.main()
