from contextlib import redirect_stderr
from io import StringIO
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

os.environ["MPLBACKEND"] = "Agg"
import matplotlib.pyplot as plt
import numpy as np

from analysis.morphology import replay


HEADER = "time_s,area_nm2,volume_nm3,division_started,radius_nm,half_separation_nm,source\n"
SPHERE = "0,502654.825,33510321.638,False,200,0,fixture\n"
LOBES = "90,753982.237,56548667.765,True,200,100,fixture\n"
COUNTS = """Time,0.0,90.0
Volume,33510,56548
SA_lipid,302654,453982
F_unused,-2,5
SA_total,502654,753982
SA_ptn,200000,300000
"""


class ReplayTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "input.csv"
        self.addCleanup(plt.close, "all")

    def read(self, text):
        self.path.write_text(text, encoding="utf-8-sig")
        return replay.read_frames(self.path)

    def test_explicit_geometry_preserves_actual_times_and_centers(self):
        frames = self.read(HEADER + SPHERE + LOBES)
        self.assertEqual([f.time_s for f in frames], [0, 90])
        self.assertFalse(frames[0].division_started)
        self.assertEqual(frames[1].radius_nm, 200)
        self.assertEqual(frames[1].half_separation_nm, 100)
        self.assertEqual(frames[1].source, "fixture")

    def test_counts_convert_zeptoliters_and_reconstruct_lobes(self):
        a, b = self.read(COUNTS)
        self.assertEqual(a.volume_nm3, 33510000)
        self.assertEqual(a.half_separation_nm, 0)
        self.assertAlmostEqual(a.radius_nm, 200, places=3)
        self.assertEqual(b.time_s, 90)
        self.assertAlmostEqual(b.radius_nm, 200, delta=.01)
        self.assertAlmostEqual(b.half_separation_nm, 100, delta=.02)
        self.assertEqual(b.source, "estimated")
        self.assertEqual((b.lipid_nm2, b.protein_nm2), (453982, 300000))

    def test_no_invented_end_or_division(self):
        frames = self.read(HEADER + SPHERE)
        self.assertEqual(len(frames), 1)
        out = self.path.with_suffix(".png")
        replay.render_frames(frames, out)
        image = plt.imread(out)
        self.assertGreater(image.shape[1], 1000)
        self.assertGreater(np.std(image), 0.05)

    def test_source_label_cannot_claim_a_different_input_format(self):
        for label in ("estimated", "Estimated"):
            frame, = self.read(HEADER + SPHERE.replace("fixture", label))
            caption = replay.provenance(frame)
            self.assertIn(label, caption)
            self.assertNotIn("4DWCM counts", caption)
            self.assertNotIn("Recorded", caption)
        self.assertIn("4DWCM counts", replay.provenance(self.read(COUNTS)[0]))

    def test_bad_rows_are_rejected(self):
        for text in ["", HEADER, HEADER + SPHERE + SPHERE,
                     HEADER + LOBES + SPHERE, HEADER.replace("radius_nm", "r") + SPHERE,
                     HEADER + SPHERE.replace("False", "unknown"),
                     HEADER + SPHERE.replace("200", "nan"),
                     HEADER + SPHERE.replace(",0,fixture", ",1,fixture"),
                     HEADER + LOBES.replace(",100,", ",201,"),
                     HEADER + LOBES.replace("56548667", "123"),
                     HEADER + SPHERE.replace("502654", "467"),
                     COUNTS.replace("SA_ptn", "other"), COUNTS.replace("33510", "50"),
                     COUNTS.replace("56548", "80000"), COUNTS.replace("453982", "0"),
                     COUNTS.replace("90.0", "0.0"), COUNTS.replace("Volume,33510", "Volume,"),
                     COUNTS + "Volume,33510,56548\n"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.read(text)

    def test_render_uses_shared_physical_scale_and_minutes(self):
        fig = replay.summary_figure(self.read(HEADER + SPHERE + LOBES))
        slices = [ax for ax in fig.axes if ax.get_aspect() == 1]
        self.assertEqual(len(slices), 2)
        self.assertEqual(slices[0].get_xlim(), slices[1].get_xlim())
        self.assertEqual(slices[0].get_ylim(), slices[1].get_ylim())
        labels = " ".join(t.get_text() for t in fig.findobj(plt.Text))
        self.assertIn("fixture", labels.lower())
        self.assertIn("1.5 min", labels)
        self.assertIn("200 nm", labels)
        self.assertTrue(any(np.array_equal(line.get_ydata(), [0, 200])
                            for ax in fig.axes for line in ax.lines))

    def test_playback_tracks_real_frames(self):
        fig, slider = replay.player(self.read(HEADER + SPHERE + LOBES))
        slider.set_val(1)
        labels = [t.get_text() for t in fig.findobj(plt.Text)]
        self.assertTrue(any("1.5 min" in t for t in labels))
        slider.set_val(0)
        self.assertFalse(any("1.5 min" in t.get_text() for t in fig.findobj(plt.Text)))

    def test_cli_wont_overwrite_input(self):
        self.read(HEADER + SPHERE)
        with redirect_stderr(StringIO()) as err, self.assertRaises(SystemExit):
            replay.main([str(self.path), "-o", str(self.path)])
        self.assertIn("overwrite", err.getvalue())
        self.assertEqual(self.path.read_text(encoding="utf-8-sig"), HEADER + SPHERE)
