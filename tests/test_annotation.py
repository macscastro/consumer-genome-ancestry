"""Fast tests of how variants are sorted for the health report. No downloads."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
from annotation_report import alleles, clinvar_class, effects, words  # noqa: E402


class Annotation(unittest.TestCase):
    def test_clinvar_classes(self):
        for label, wanted in {
            "Pathogenic": "pathogenic", "Likely_pathogenic": "pathogenic", "Pathogenic/Likely_pathogenic|risk_factor": "pathogenic",
            "Conflicting_classifications_of_pathogenicity": "conflicting", "risk_factor": "risk", "Benign": "other",
            "Uncertain_significance": "other",
        }.items():
            self.assertEqual(clinvar_class(label), wanted, label)

    def test_alleles(self):
        self.assertEqual(alleles("0|1", "A", "G"), ["A", "G"])
        self.assertEqual(alleles("1/2", "A", "G,T"), ["G", "T"])
        self.assertEqual(alleles("1", "A", "G"), ["G"])
        self.assertEqual(alleles("./.", "A", "G"), [])

    def test_effects(self):
        text = "missense|GENE1|T1|protein_coding|+|10A>10V|5C>T,@123,*stop_gained|GENE2|T2|protein_coding|-|7R>7*|9G>A"
        self.assertEqual(list(effects(text)), [("GENE1", "missense", "10A>10V"), ("GENE2", "stop_gained", "7R>7*")])

    def test_condition_names(self):
        self.assertEqual(words("not_provided|Some_disease|Some_disease"), "Some disease")
        self.assertEqual(words("."), "not named")


if __name__ == "__main__":
    unittest.main()
