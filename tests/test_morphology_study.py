"""Phase 3B checks against the repository inputs, without a CUDA allocation."""
import csv
import pandas
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from analysis.morphology import conditions, study

ROOT = conditions.ROOT
IDENTITY = ROOT / "analysis/morphology/examples/identity.csv"
HEADER = "run_id,condition_id,replicate,duration_s,dna_seed,source_ref\n"


class StudyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.entries = conditions.catalog(ROOT)
        cls.baseline = conditions.reference_medium(cls.entries)

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        (self.root / "input_data").symlink_to(ROOT / "input_data", target_is_directory=True)
        self.file = self.root / "medium.csv"
        self.file.write_text(IDENTITY.read_text() + "test,glc__D_e,0\n")
        self.maps = conditions.resolve_conditions(self.file, self.baseline, self.entries)
        self.runs = self.root / "runs.csv"
        self.row = "cell,test,1,9,13,unit test\n"
        self.runs.write_text(HEADER + self.row)

    def args(self, label="test", name="cell"):
        return SimpleNamespace(conditions_file=self.file, condition_id=label,
                               runs_file=None, source_ref="unit test", outputDir=name,
                               simTime=9, dnaRngSeed=13, cudaDevices=0, membrane=1,
                               dnaSoftwareDirectory="/unused/")

    def start(self, args):
        with patch.object(study, "solver_record", return_value={"topology": "passed"}):
            return study.start(args, self.root)

    def test_manifest_reservation_and_validation(self):
        row, = study.validate_runs(self.runs, self.maps)
        folder = study.prepare_run(row, self.maps, self.root)
        self.assertEqual(folder, self.root / "cell")
        manifest = json.loads((folder / "manifest.json").read_text())
        self.assertEqual(manifest["source_ref"], "unit test")
        self.assertEqual(manifest["duration_s"], 9)
        with (folder / "resolved_medium.csv").open() as stream:
            values = {r["met_id"]: float(r["conc_mM"]) for r in csv.DictReader(stream)}
        self.assertEqual(values["glc__D_e"], 0)
        self.assertEqual(len(values), 52)
        with self.assertRaises(FileExistsError):
            study.prepare_run(row, self.maps, self.root)
        for body in [self.row * 2, "", "../bad,test,1,9,1,x", "cell,missing,1,9,13,x",
                     "cell,test,0,9,13,x", "cell,test,1.2,9,13,x", "cell,test,1,0,13,x",
                     "cell,test,1,-1,13,x", "cell,test,1,9,13, ", "cell,test,1,9,bad,x"]:
            self.runs.write_text(HEADER + body)
            with self.subTest(body=body), self.assertRaises(ValueError):
                study.validate_runs(self.runs, self.maps)

    def test_manifest_must_agree_with_cli(self):
        args = self.args()
        args.runs_file, args.source_ref = self.runs, None
        args.dnaRngSeed = 99
        with self.assertRaisesRegex(ValueError, "dna_seed"):
            self.start(args)
        self.assertFalse((self.root / "Data").exists())
        args.dnaRngSeed = 13
        self.start(args)
        with self.assertRaises(FileExistsError):
            self.start(args)

    def test_cli_fails_before_gpu_import(self):
        command = [sys.executable, str(ROOT / "Whole_Cell_Minimal_Cell.py"),
                   "-od", "cell", "-t", "9", "-wd", str(self.root)]
        self.file.write_text("condition_id,met_id,conc_mM\nbad,dna_seed,1\n")
        for flags, message in [
            (["--condition-id", "reference"], "together"),
            (["--conditions-file", str(IDENTITY)], "together"),
            (["--conditions-file", str(IDENTITY), "--condition-id", "missing"], "unknown"),
            (["--conditions-file", str(self.file), "--condition-id", "bad"], "dna_seed"),
        ]:
            result = subprocess.run(command + flags, text=True, capture_output=True)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertIn(message, result.stderr)
            self.assertNotIn("jLM", result.stderr)
        self.assertFalse((self.root / "Data").exists())

    def test_legacy_and_sequential_initialization(self):
        with patch.dict(sys.modules, {"Diffusion": SimpleNamespace()}):
            import ImportInitialConditions as ic
        hashes = lambda: {p: hashlib.sha256(p.read_bytes()).digest()
                          for p in (ROOT / "input_data").glob("*") if p.is_file()}
        before = hashes()
        for name in [None, "test", "identity_check", "reference"]:
            props = {"head_directory": str(ROOT) + "/", "counts": {"ATP": 3},
                     "dna_rng_seed": 13}
            if name:
                props["medium_study"] = self.start(self.args(name, name))
            ic.initializeMedium(props)
            self.assertEqual(props["medium"], self.maps[name or "reference"])
            self.assertEqual(props["counts"], {"ATP": 3})
            self.assertEqual(props["dna_rng_seed"], 13)
            if name:
                self.assertEqual(sum(v != self.baseline[k] for k, v in props["medium"].items()),
                                 int(name == "test"))
            else:
                self.assertEqual(set(props), {"head_directory", "counts", "dna_rng_seed", "medium"})
        self.assertEqual(before, hashes())

    def test_missing_provenance_and_changed_reference(self):
        args = self.args()
        args.source_ref = None
        with self.assertRaisesRegex(ValueError, "source"):
            self.start(args)
        state = self.start(self.args())
        with self.assertRaisesRegex(ValueError, "reference"):
            study.apply_medium(state, dict(self.baseline, M_glc__D_e=2))

    def test_unbound_or_misassigned_value_fails(self):
        for i, (keys, value) in enumerate([([], 0), (["Sub1"], 1), (["Sub1"], 0)]):
            state = self.start(self.args("test", f"cell{i}"))
            rxn = SimpleNamespace(getKeys=lambda: keys, getKeysVals=lambda: {"Sub1": value})
            model = SimpleNamespace(getReaction=lambda _: rxn)
            if i != 2:
                state["bindings"].append(("M_glc__D_e", "GLCpts4", "Sub1"))
            with self.assertRaisesRegex(ValueError, "binding"):
                study.verify_bindings(state, model)
            record = json.loads((self.root / f"Data/cell{i}/manifest.json").read_text())
            self.assertEqual(record["binding_status"], "failed")

    def test_legacy_arguments_and_protected_outputs(self):
        import argparse
        parser = argparse.ArgumentParser()
        study.add_arguments(parser)
        args = parser.parse_args([])
        self.assertEqual(vars(args), {})
        args.outputDir = "cell"
        self.assertIsNone(study.start(args, self.root))
        self.start(self.args())
        with self.assertRaises(ValueError):
            study.start(args, self.root)
        result = subprocess.run([sys.executable, str(ROOT / "Restart_Whole_Cell_Minimal_Cell.py"),
                                 "-od", "cell", "-wd", str(self.root)], capture_output=True, text=True)
        self.assertIn("fresh run", result.stderr)

    def test_solver_topology_and_linked_library(self):
        binary = self.root / "dna/btree_chromo/build/apps/btree_chromo"
        binary.parent.mkdir(parents=True)
        binary.write_bytes(b"driver")
        library = self.root / "liblammps.so.0"
        library.write_bytes(b"library")
        with patch.object(subprocess, "run", side_effect=[
                SimpleNamespace(stdout="Chromosome angle regression passed"),
                SimpleNamespace(stdout=f"liblammps.so.0 => {library} (0x123)")]):
            result = study.solver_record(self.root / "dna")
            self.assertEqual(result["lammps_sha256"], study.digest(library))
            self.assertEqual(result["btree_sha256"], study.digest(binary))
        with patch.object(subprocess, "run", return_value=SimpleNamespace(stdout="failure")):
            with self.assertRaisesRegex(ValueError, "topology"):
                study.solver_record(self.root / "dna")

    def test_actual_reaction_build(self):
        try:
            import Rxns_ODE as ode
        except ModuleNotFoundError as exc:
            if exc.name not in ("odecell", "libsbml"):
                raise
            self.skipTest("requires ODECell and libSBML")
        from collections import defaultdict
        for label in ("identity_check", "test"):
            state = self.start(self.args(label, label))
            props = dict(head_directory=str(self.root) + "/", counts=defaultdict(lambda: 10),
                         medium=self.baseline.copy(), medium_study=state, volume_L=1e-16)
            study.apply_medium(state, props["medium"])
            model = ode.initModel(props)
            self.assertNotIn("bindings", state)
            folder = Path(state["folder"])
            with (folder / "bindings.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len({r["met_id"] for r in rows}), 43)
            for row in rows:
                expected = self.maps[label]["M_" + row["met_id"]]
                self.assertEqual(model.getReaction(row["reaction"]).getKeysVals()[row["parameter"]],
                                 expected)
            first = (folder / "bindings.csv").read_bytes()
            ode.initModel(props)
            self.assertEqual(first, (folder / "bindings.csv").read_bytes())

    def test_output_cannot_alias_project_inputs(self):
        (self.root / "Data").symlink_to(self.root / "input_data", target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "input_data"):
            self.start(self.args())

    def test_entrypoint_with_cpu_standins(self):
        import runpy
        from unittest.mock import Mock
        props = {"head_directory": str(self.root) + "/", "counts": {"A": 2}}
        sim = Mock()
        init = Mock()
        init.initSim.return_value = (sim, props)
        geometry = Mock()
        geometry.buildRegions.return_value = ({}, {})
        modules = {name: Mock() for name in ("jLM", "jLM.Solvers", "lm", "Hook", "Diffusion",
                                              "Communicate", "FileSaving")}
        modules.update(MC_RDME_initialization=init, RegionsAndComplexes=geometry)
        argv = ["Whole_Cell_Minimal_Cell.py", "-od", "cell", "-t", "9", "-wd", str(self.root),
                "-dsd", "/unused/", "--conditions-file", str(self.file),
                "--condition-id", "test", "--source-ref", "unit test"]
        with patch.dict(sys.modules, modules), patch.object(sys, "argv", argv), \
                patch.object(study, "solver_record", return_value={}):
            import ImportInitialConditions as ic
            with patch.object(ic, "initializeParticles", lambda s, r, p: ic.initializeMedium(p)), \
                    patch.object(ic, "initializeRdmeCounts"):
                with self.assertRaisesRegex(RuntimeError, "without verified"):
                    runpy.run_path(str(ROOT / argv[0]))
        self.assertEqual(props["medium"], self.maps["test"])
        self.assertEqual(props["dna_rng_seed"], 1)
        self.assertEqual(props["counts"], {"A": 2})
        self.assertEqual(sim.run.call_args.kwargs["cudaDevices"], [0])
        self.assertTrue(init.initSim.call_args.kwargs["prepared"])
        record = json.loads((self.root / "Data/cell/manifest.json").read_text())
        self.assertEqual(record["binding_status"], "failed")
        self.assertIn("initial_counts_sha256", record)

    def test_changed_key_and_missing_binding_are_independent_errors(self):
        state = self.start(self.args())
        state["expected"] = {"M_glc__D_e": ("GLCpts4",)}
        state["bindings"] = [("M_glc__D_e", "GLCpts4", "Sub1")]
        rxn = SimpleNamespace(getKeys=lambda: {"Sub1"}, getKeysVals=lambda: {"Sub1": 1})
        with self.assertRaisesRegex(ValueError, "GLCpts4.Sub1"):
            study.verify_bindings(state, SimpleNamespace(getReaction=lambda _: rxn))

    def test_absolute_run_name_cannot_bypass_protection(self):
        self.start(self.args())
        for script in ("Whole_Cell_Minimal_Cell.py", "Restart_Whole_Cell_Minimal_Cell.py"):
            result = subprocess.run([sys.executable, str(ROOT / script), "-t", "9",
                                     "-wd", str(self.root), "-od", "/cell"],
                                    capture_output=True, text=True)
            with self.subTest(script=script):
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn("Phase 3B", result.stderr)

    def test_copied_study_checkpoint_without_manifest_is_blocked(self):
        import pickle
        from unittest.mock import Mock
        path = self.root / "sim_properties.pkl"
        path.write_bytes(pickle.dumps({"medium_study": {}}))
        modules = {name: Mock() for name in ("jLM", "jLM.RegionBuilder", "jLM.RDME", "Rxns_RDME",
                                              "Bio", "Bio.Seq", "Diffusion", "ImportInitialConditions")}
        with patch.dict(sys.modules, modules):
            import Restart_MC_RDME_initialization as init
            with self.assertRaisesRegex(ValueError, "fresh run"):
                init.initSimRestart(path, "cell", str(self.root) + "/")

    def test_runtime_identity_covers_the_additional_model_workbooks(self):
        state = self.start(self.args())
        folder = Path(state["folder"])
        record = json.loads((folder / "manifest.json").read_text())
        for name in ("LargeSubunit.xlsx", "protein_metabolites.xlsx", "syn3A.gb"):
            path = ROOT / "input_data" / name
            self.assertEqual(record["input_sha256"][name], study.digest(path))
            self.assertEqual(state["files"][str(self.root.resolve() / "input_data" / name)],
                             study.digest(path))
        self.assertTrue(record["wcm_revision"])
        self.assertIn("Rxns_ODE.py", record["code_sha256"])
