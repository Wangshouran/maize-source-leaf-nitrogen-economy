import importlib.util
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "tgap_pipeline.py"
SPEC = importlib.util.spec_from_file_location("tgap_pipeline", SCRIPT)
PIPE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PIPE)


class TestTGAPCoreLogic(unittest.TestCase):
    def test_invert_gt(self):
        self.assertEqual(PIPE.invert_gt("0/1"), "1/0")
        self.assertEqual(PIPE.invert_gt("1|0"), "0|1")
        self.assertEqual(PIPE.invert_gt("./."), "./.")

    def test_pair_score_uses_input_gene_count_and_ps_lh(self):
        import numpy as np
        modules = ["ETC", "PS-LH", "Carbon", "N_recycling", "AA", "TOR_SnRK1"]
        a = np.array(["F", "F", "N", "N", "N", "NO_QC"], dtype=object)
        b = np.array(["F", "N", "F", "N", "N", "N"], dtype=object)
        result = PIPE.score_pair(a, b, modules)
        self.assertEqual(result["Shared_favorable_loci"], 1)
        self.assertEqual(result["Complementary_loci"], 2)
        self.assertEqual(result["All_union_favorable"], 3)
        self.assertAlmostEqual(result["TGAP_quality_score_Q"], 3 / 6)
        self.assertAlmostEqual(result["TGAP_gain_score_G"], 2 / 6)
        self.assertAlmostEqual(result["TGAP_diversity_score_D"], 2 / 3)
        self.assertAlmostEqual(
            result["TGAP_performance_score"],
            0.60 * (3 / 6) + 0.25 * (2 / 6) + 0.15 * (2 / 3)
        )
        self.assertIn("PS-LH_favorable_gene_count", result)
        self.assertIn("PS-LH_protein_allocation_ratio", result)


if __name__ == "__main__":
    unittest.main()
