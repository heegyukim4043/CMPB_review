"""Release regression tests. All altered inputs are temporary copies."""
import csv
import shutil
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import ledger_checks as ledgers
import verify


class VerificationGuards(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.ref = verify.ROOT / "validation/extraction/tipping.csv"

    def test_manifest_must_name_d36(self):
        # Stage the small release only, never a local virtual environment.
        manifest = (verify.ROOT / "SHA256SUMS.txt").read_text(encoding="utf8").splitlines()
        for item in manifest:
            name = item.split("  ", 1)[1]
            dest = self.root / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(verify.ROOT / name, dest)
        shortened = "\n".join(s for s in manifest if "D36_Component" not in s)
        (self.root / "SHA256SUMS.txt").write_text(shortened, encoding="utf8")
        with patch.multiple(verify, ROOT=self.root, CODE=self.root / "Reproducibility",
                            DATA=self.root / "Supplementary_Data"):
            with self.assertRaisesRegex(RuntimeError, "D36_Component"):
                verify.check_files()

    def test_changed_count_with_same_number_of_csv_files(self):
        actual = self.root / self.ref.name
        source = verify.csv_rows(self.ref)
        self.assertEqual(source[1][1], "303")
        source[1][1] = "302"
        with actual.open("w", encoding="utf8", newline="") as handle:
            csv.writer(handle).writerows(source)
        with self.assertRaisesRegex(RuntimeError, "pooled_positive"):
            verify.compare_csv(actual, self.ref)

    def test_changed_score_without_changing_reported_differences(self):
        real_table = ledgers.table
        def injected(n):
            rows = real_table(n)
            if n == 36:
                rows[0]["y11"] = "92.35"
            return rows
        with patch.object(ledgers, "table", side_effect=injected):
            with self.assertRaisesRegex(ValueError, "C001"):
                ledgers.check_ledgers()

    def test_tie_is_not_a_loss(self):
        tied = [q for q in ledgers.table(36) if float(q["d1_pp"]) > 0 and float(q["d0_pp"]) == 0]
        self.assertEqual({q["contrast_id"] for q in tied}, {"C039", "C043"})
        self.assertTrue(all(q["reversal"] == "0" for q in tied))

    def test_nonfinite_simulated_rate(self):
        ref = verify.DATA / "CMPB_V3/selection_results.csv"
        actual = self.root / ref.name
        table = verify.csv_rows(ref)
        table[1][table[0].index("mean_pct")] = "nan"
        with actual.open("w", encoding="utf8", newline="") as out:
            csv.writer(out).writerows(table)
        with self.assertRaisesRegex(RuntimeError, "mean_pct"):
            verify.compare_csv(actual, ref)


if __name__ == "__main__":
    unittest.main()
