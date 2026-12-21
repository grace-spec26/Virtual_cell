import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from zipfile import ZipFile

from analysis.morphology import preflight


ROOT = Path(__file__).resolve().parents[1]
INSTALL = ROOT / "scripts/phase2/install.sh"


class Phase2Tests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_exact_device_and_compiler(self):
        self.assertFalse(preflight.target_errors("NVIDIA L40S, 8.9", "release 12.4, V12.4.131"))
        for gpu, nvcc in [("NVIDIA L40, 8.9", "V12.4.131"), ("NVIDIA L40S, 8.6", "V12.4.131"),
                          ("NVIDIA L40S, 8.9", "V12.4.99"), ("", "V12.4.131")]:
            with self.subTest(gpu=gpu, nvcc=nvcc):
                self.assertTrue(preflight.target_errors(gpu, nvcc))

    def test_checkout_and_missing_inputs(self):
        self.assertEqual(preflight.input_errors(ROOT), [])
        errors = " ".join(preflight.input_errors(self.root))
        for name in ("Run_CME.py", "syn3A.gb", "LargeSubunit.xlsx", "Syn3A_updated.xml"):
            self.assertIn(name, errors)

    def test_supplement_cannot_replace_runtime_workbook(self):
        folder = self.root / "input_data"
        folder.mkdir()
        with ZipFile(folder / "initial_concentrations.xlsx", "w") as workbook:
            workbook.writestr("xl/workbook.xml", '<workbook><sheets><sheet name="Simulation Medium"/></sheets></workbook>')
        self.assertIn("Comparative Proteomics", " ".join(preflight.input_errors(self.root)))

    def test_kk_styles_must_match_exactly(self):
        help_text = "KOKKOS polytorsion polytorsionend brownian/kk addforce/kk"
        self.assertEqual(preflight.lammps_errors(help_text), [])
        self.assertIn("brownian/kk", " ".join(preflight.lammps_errors(
            help_text.replace("brownian/kk", "brownian/kk/host"))))
        self.assertTrue(preflight.lammps_errors(""))

    def test_unreadable_workbook_is_reported(self):
        folder = self.root / "input_data"
        folder.mkdir()
        (folder / "kinetic_params.xlsx").write_bytes(b"malformed")
        self.assertIn("Cannot read kinetic_params.xlsx", " ".join(preflight.input_errors(self.root)))

    def test_missing_native_dependencies(self):
        errors = " ".join(preflight.dna_errors(self.root))
        for name in ("sc_chain_generation/fortran/gen_sc_chain", "btree_chromo/build/apps/btree_chromo",
                     "LAMMPS_DNA_model_kk"):
            self.assertIn(name, errors)

    def test_report_contains_failure_without_crashing(self):
        result = subprocess.run([os.sys.executable, str(ROOT / "analysis/morphology/preflight.py"),
                                 "--root", str(self.root), "--dna-root", str(self.root)],
                                env=dict(os.environ, PATH=str(self.root)), capture_output=True, text=True)
        self.assertEqual(result.returncode, 1)
        self.assertIn("nvcc", result.stdout)
        self.assertIn("gen_sc_chain", result.stdout)
        self.assertNotIn("Traceback", result.stderr)

    def test_install_requires_explicit_stage_and_safe_prefix(self):
        for args in ([], ["unknown"], ["env"]):
            result = subprocess.run(["bash", str(INSTALL), *args], env=dict(os.environ, WCM_HOME="/"),
                                    capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertRegex(result.stderr, "Usage|WCM_HOME")
