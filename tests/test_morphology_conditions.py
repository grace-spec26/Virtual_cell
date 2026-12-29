import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from analysis.morphology import conditions


ROOT = Path(__file__).resolve().parents[1]
IDENTITY = ROOT / "analysis/morphology/examples/identity.csv"
HEADER = "condition_id,met_id,conc_mM\n"


class ConditionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.entries = conditions.catalog(ROOT)
        cls.base = conditions.reference_medium(cls.entries)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "conditions.csv"

    def resolve(self, body, header=HEADER):
        self.path.write_text(header + body, encoding="utf-8")
        return conditions.resolve_conditions(self.path, self.base, self.entries)

    def test_real_catalog_includes_only_enabled_paths(self):
        entries = self.entries
        self.assertEqual(len(entries), 52)
        self.assertEqual(sum(len(e.rows) for e in entries.values()), 53)
        self.assertEqual(sum(bool(e.reactions) for e in entries.values()), 43)
        self.assertEqual(entries["glc__D_e"].reactions, ("GLCpts4",))
        self.assertIn("ACt", entries["ac_e"].reactions)
        self.assertIn("PYRt2r", entries["pyr_e"].reactions)
        self.assertFalse(entries["chsterol_e"].reactions)
        self.assertNotIn("atp_c", entries)

    def test_duplicate_in_workbook_is_last_wins_but_cannot_be_overridden(self):
        self.assertEqual(self.entries["ac_e"].rows, (3, 53))
        self.assertEqual(self.base["M_ac_e"], 0.3)
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            self.resolve("trial,ac_e,0.3\n")

    def test_reference_and_identity(self):
        self.assertEqual(self.resolve(""), {"reference": self.base})
        data = conditions.resolve_conditions(IDENTITY, self.base, self.entries)
        self.assertEqual(data, {"reference": self.base, "identity_check": self.base})
        self.assertIsNot(data["reference"], data["identity_check"])
        self.assertEqual(self.base["M_glc__D_e"], 42.78)

    def test_independent_conditions_order_and_omissions(self):
        before = self.base.copy()
        rows = ["second,pyr_e,0\n", "first,glc__D_e,0\n", "second,glc__D_e,1e-3\n"]
        data = self.resolve("".join(rows))
        self.assertEqual(data, self.resolve("".join(reversed(rows)), "\ufeff" + HEADER))
        self.assertEqual(data["first"], dict(before, M_glc__D_e=0.0))
        self.assertEqual(data["second"], dict(before, M_glc__D_e=0.001, M_pyr_e=0.0))
        data["first"].clear()
        self.assertEqual(data["reference"], before)
        self.assertEqual(self.base, before)

    def test_invalid_ids_and_reference_protection(self):
        for row, reason in [
            ("trial,unknown_e,1", "unknown"),
            ("trial,M_glc__D_e,1", "prefix"),
            ("trial,chsterol_e,1", "unmapped"),
            ("trial,atp_c,1", "unknown"),
            ("reference,glc__D_e,1", "reserved"),
            ("../bad,glc__D_e,1", "condition_id"),
            (",glc__D_e,1", "condition_id"),
            ("trial,,1", "met_id"),
            ("trial,glc__D_e,1\ntrial,glc__D_e,2", "duplicate"),
            ("trial,glc__D_e,42.78", "identical"),
            ("identity_check,glc__D_e,0", "identity_check"),
        ]:
            with self.subTest(row=row), self.assertRaisesRegex(ValueError, reason):
                self.resolve(row + "\n")

    def test_rejects_bad_concentrations_with_row_number(self):
        for bad in ("", " ", "-1", "NaN", "inf", "-Inf", "1e400", "1 mM", "2_0", "1e-999"):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "line 2.*conc_mM"):
                self.resolve(f"sample,glc__D_e,{bad}\n")

    def test_schema_and_bad_csv(self):
        for text in ("", "condition_id,met_id,conc_uM\n", HEADER + "bad,pyr_e\n",
                     HEADER + "bad,pyr_e,1,2\n", HEADER + 'bad,pyr_e,"1\n'):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.resolve(text, "")

    def test_stale_baseline_rejected(self):
        with self.assertRaisesRegex(ValueError, "baseline"):
            conditions.resolve_conditions(IDENTITY, dict(self.base, M_ac_e=1), self.entries)

    def run_cli(self, path, out):
        return subprocess.run(
            [sys.executable, "-m", "analysis.morphology.conditions", str(path), "--output", str(out)],
            cwd=ROOT, capture_output=True, text=True)

    def test_export_and_input_integrity(self):
        def hashes():
            return {f: hashlib.sha256(f.read_bytes()).hexdigest()
                    for f in (ROOT / "input_data").iterdir() if f.is_file()}

        before = hashes()
        out = self.path.parent / "validation"
        self.resolve("z,pyr_e,0\na,glc__D_e,0\n")
        result = self.run_cli(self.path, out)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("zero", result.stdout.lower())
        with (out / "medium_support.csv").open() as f:
            support = {row["met_id"]: row for row in csv.DictReader(f)}
        self.assertEqual(len(support), 52)
        self.assertEqual(support["ac_e"]["sheet_rows"], "3|53")
        self.assertEqual(support["chsterol_e"]["mapping_status"], "unmapped")
        with (out / "differences.csv").open() as f:
            diff = list(csv.DictReader(f))
        self.assertEqual([(r["condition_id"], r["met_id"]) for r in diff],
                         [("a", "glc__D_e"), ("z", "pyr_e")])
        self.assertTrue(all(r["review"] == "explicit_zero" for r in diff))
        with (out / "resolved_medium.csv").open() as f:
            self.assertEqual(len(list(csv.DictReader(f))), 3 * 52)
        self.assertNotEqual(self.run_cli(self.path, out).returncode, 0)
        self.assertEqual(before, hashes())

    def test_invalid_file_writes_nothing(self):
        self.path.write_text(HEADER + "trial,atp_c,0\n")
        out = self.path.parent / "bad"
        result = self.run_cli(self.path, out)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("atp_c", result.stderr)
        self.assertFalse(out.exists())

    def test_reports_cannot_write_into_model_inputs(self):
        root = self.path.parent
        inputs = root / "input_data"
        inputs.mkdir()
        alias = root / "alias"
        alias.symlink_to(inputs, target_is_directory=True)
        with patch.object(conditions, "ROOT", root):
            for directory in (inputs, alias):
                with self.subTest(directory=directory), self.assertRaisesRegex(ValueError, "input_data"):
                    conditions.export_reports(directory / "reports", self.entries, {"reference": self.base})
        self.assertEqual(list(inputs.iterdir()), [])
