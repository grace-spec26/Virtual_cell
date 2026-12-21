"""Integration check for both Lattice Microbes species-name formats."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


@unittest.skipUnless(importlib.util.find_spec("pySTDLM"), "requires Phase 2 Lattice Microbes")
class CMECountsTest(unittest.TestCase):
    def test_cme_updates_existing_text_keys_and_tracker(self):
        import h5py
        import numpy as np
        import Communicate

        for version in ("legacy", "2.5"):
            with self.subTest(version=version), tempfile.TemporaryDirectory() as temp:
                path = Path(temp) / "CME" / "cmeSim.1.lm"
                path.parent.mkdir()
                with h5py.File(path, "w") as data:
                    params = data.create_group("Parameters")
                    if version == "legacy":
                        params.attrs["speciesNames"] = np.bytes_("A,B")
                    else:
                        params.create_dataset("SpeciesNames", data=[[b"A"], [b"B"]])
                    data.create_dataset("Simulations/0000001/SpeciesCounts", data=[[4, 2], [3, 5]])
                props = {"time": 1.0, "working_directory": temp + "/",
                         "counts": {"A": 4, "B": 2}, "cme_state_tracker": {"A": 0}}
                # Fail promptly if the reader would enter its production retry loop.
                with patch.object(Communicate.timepy, "sleep", side_effect=AssertionError("CME read failed")):
                    Communicate.updateCountsCME(props)
                self.assertEqual(props["counts"], {"A": 3, "B": 5})
                self.assertEqual(props["cme_state_tracker"], {"A": 1})
