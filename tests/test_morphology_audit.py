"""Local numerical checks on small files and optional archived runs."""
import csv
import json
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")
from analysis.morphology import audit, chromosome, conditions, study


class NumericalChecks(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)

    def make_step(self, length=40, angle=True):
        d = self.path
        (d / "log_250.log").write_text(
            "bond_coeff 1 fene/kk 0.0532899653979239 51 0.616032 34\n"
            "WARNING: Use special bonds = 0,1,1 with bond style fene\n"
            "WARNING: FENE bond too long: 123\n"
            "All future warnings will be suppressed\nTotal wall time: 0:01\n")
        (d / "chromo_topo_250.dat").write_text("size=3\nml\nmr,3,1\n")
        (d / 'data.lammps_250').write_text(
            "2 bonds\n1 angles\nBonds # ids\n1 1 1 2\n2 1 2 3\nAngles # ids\n"
            + ("1 1 1 2 3\n" if angle else "1 1 3 2 1\n"))
        np.array([[0, 0, 0], [length, 0, 0], [length, 20, 0]], dtype='<f8').tofile(
            d / 'dna_monomers_250.bin')

    def test_transient_prints_are_not_failed_endpoints(self):
        self.make_step()
        step = chromosome.read_step(self.path, 250)
        self.assertEqual((step['printed'], step['suppressed'], step['max_A']), (1, True, 40))
        self.assertEqual(step['over_limit'], 0)
        self.assertTrue(step['angle_ok'])

    def test_inclusive_saved_limit_and_missing_fork_angle(self):
        self.make_step(51, False)
        step = chromosome.read_step(self.path, 250)
        self.assertEqual(step['over_limit'], 1)
        self.assertFalse(step['angle_ok'])
        self.make_step(49)
        step = chromosome.read_step(self.path, 250)
        self.assertEqual((step['above_warning'], step['over_limit']), (1, 0))

    def test_corrupt_coordinates_and_unfinished_log(self):
        self.make_step(float('nan'))
        with self.assertRaises(ValueError):
            chromosome.read_step(self.path, 250)
        self.make_step()
        (self.path / 'log_250.log').write_text('ERROR: Bad FENE bond')
        with self.assertRaises(ValueError):
            chromosome.read_step(self.path, 250)

    def test_missing_and_duplicate_steps_and_background_job(self):
        self.make_step()
        rows, errors = chromosome.inspect_steps(self.path, 5, [4])
        self.assertTrue(errors)
        for f in list(self.path.iterdir()):
            (self.path / f.name.replace('250', '80000')).write_bytes(f.read_bytes())
        rows, errors = chromosome.inspect_steps(self.path, 5, [4])
        self.assertTrue(any('repeat' in e for e in errors))
        self.assertIsNone(rows[-1]['load_s'])

    def test_membrane_requires_matching_grid_and_mask(self):
        f = self.path / 'MinCell.lm'
        with h5py.File(f, 'w') as h:
            h.create_group("Parameters").attrs["siteTypeNames"] = 'cyto,membrane'
            m = np.zeros((4, 4, 4), dtype='u1')
            m[1] = 1
            h['Model/Diffusion/LatticeSites'] = m
            s = h.create_group('Simulations/0000001')
            s['SiteTimes'] = [0, 1, 2]
            for t in range(3):
                if t == 2:
                    m[2] = 1
                s[f'Sites/{t:010}'] = m
        times, masks = audit.read_masks(f)
        self.assertEqual(list(masks), [0, 2])
        self.assertEqual(audit.expansion(times, masks, [(0, 20), (2, 21)], 2), (1, 2))
        with self.assertRaises(ValueError):
            audit.expansion(times, masks, [(0, 20), (2, 20)], 2)
        with self.assertRaises(ValueError):
            audit.expansion([0, 2], masks, [(0, 20), (2, 21)], 2)
        self.assertEqual(audit.expansion(times, {0: masks[0]}, [(0, 20)], 2), (2, None))

    def test_rescue_is_a_failure_even_if_later_hooks_complete(self):
        f = self.path / 'run.log'
        f.write_text("Current biological time:  4.0\nCreated Rescue Files\nChromosome Update Complete\n")
        with self.assertRaisesRegex(ValueError, 'Rescue'):
            audit.read_log(f)

    def test_truncated_step_table_is_invalid(self):
        self.make_step()
        path = self.path / 'data.lammps_250'
        path.write_text(path.read_text().replace('2 bonds', '3 bonds'))
        with self.assertRaises(ValueError):
            chromosome.read_step(self.path, 250)

    def test_reject_duplicate_edges_and_invalid_angles(self):
        for original, wrong in [('2 1 2 3', '2 1 2 1'), ('1 1 1 2 3', '1 1 0 2 3')]:
            with self.subTest(wrong=wrong):
                self.make_step()
                path = self.path / 'data.lammps_250'
                path.write_text(path.read_text().replace(original, wrong))
                with self.assertRaises(ValueError):
                    chromosome.read_step(self.path, 250)

    def test_incorrect_file_at_expected_load_time(self):
        path = self.path / 'run.log'
        path.write_text('Current biological time:  8.0\n'
                        '/data/DNA/dna_monomers_250.bin\n'
                        'Chromosome configuration ready to load\n')
        with self.assertRaisesRegex(ValueError, 'wrong chromosome'):
            audit.read_log(path)

    def test_local_glucose_contrast(self):
        self.assertEqual(audit.check_inputs()['glucose_half'], {'M_glc__D_e': 21.39})


    def test_cross_check_saved_summary(self):
        self.make_step()
        step = chromosome.read_step(self.path, 250)
        step.update(load_s=4, max_A=37)
        with self.assertRaisesRegex(ValueError, 'disagrees'):
            chromosome.cross_check(self.path, [step])

    def test_absent_legacy_files_remain_labelled(self):
        self.make_step()
        step = chromosome.read_step(self.path, 250)
        step.update(load_s=4)
        (self.path/'data.lammps_250').unlink()
        chromosome.cross_check(self.path, [step])
        self.assertEqual(step['evidence'], 'saved')

    def test_partial_geometry_does_not_reuse_last_grid(self):
        f = self.path / 'run.log'
        f.write_text('SA: 1\nV: 2\ncyto radius: 20\ncyto radius nm: 3\n'
                     'Current biological time: 0.0125\nSA: 1\nV: 2\ncyto radius nm: 3\n'
                     'Chromosome Update Complete\n')
        with self.assertRaises(ValueError):
            audit.read_log(f)


class StudyEvidence(unittest.TestCase):
    """Exercise the study reader without manufacturing a simulated trajectory."""

    def test_readback_must_match_the_resolved_condition_and_solver(self):
        config = json.loads((audit.ROOT/'config/fix02.json').read_text())
        entries = conditions.catalog(audit.ROOT)
        base = conditions.reference_medium(entries)
        maps = conditions.resolve_conditions(audit.PLAN, base, entries)
        with TemporaryDirectory() as tmp:
            run = audit.Audit('fixture', 'glucose_half', 12)
            row = dict(run_id='fixture', condition_id='glucose_half', duration_s=12,
                       dna_seed=31, replicate=1, source_ref='synthetic metadata test')
            data = study.prepare_run(row, maps, Path(tmp))
            (data/'conditions.csv').write_bytes(audit.PLAN.read_bytes())
            with (data/'runs.csv').open('w', newline='') as out:
                writer = csv.DictWriter(out, fieldnames=study.FIELDS)
                writer.writeheader()
                writer.writerow(row)
            hashes = dict(config['input_sha256'])
            for name in ('conditions.csv', 'runs.csv'):
                hashes[name] = study.digest(data/name)
            run.manifest = json.loads((data/'manifest.json').read_text())
            run.manifest.update(
                simulation_status='returned', binding_status='verified', binding_errors=[],
                input_sha256=hashes, solver=dict(config['solver'], topology='passed'),
                membrane=1, gpu_index=0, initial_counts_sha256='fixture', code_sha256={'a':'b'},
                wcm_revision='unit-test', overrides_mM={'M_glc__D_e': 21.39})
            bindings = data/'bindings.csv'
            with bindings.open('w', newline='') as out:
                writer = csv.writer(out)
                writer.writerow(['met_id','reaction','parameter','conc_mM','verified'])
                for key, entry in entries.items():
                    for rxn in entry.reactions:
                        writer.writerow([key, rxn, 'Sub1', maps['glucose_half']['M_'+key], True])
            audit._verify_study(run, data, config)
            self.assertEqual(run.metrics['glucose_mM'], 21.39)
            self.assertEqual(run.metrics['bindings'], 62)
            bindings.write_text(bindings.read_text().replace('GLCpts4,Sub1,21.39', 'GLCpts4,Sub1,42.78'))
            with self.assertRaisesRegex(ValueError, 'readback'):
                audit._verify_study(run, data, config)
            run.manifest['solver']['topology'] = 'failed'
            with self.assertRaisesRegex(ValueError, 'topology'):
                audit._verify_study(run, data, config)


class Archives(unittest.TestCase):
    def archived(self, name):
        p = Path('outputs') / name
        if not (p / 'raw').exists():
            self.skipTest('optional local archive unavailable')
        return audit.audit_run(p, archived=os.getenv('WCM_ARCHIVES') != 'raw')

    def test_short_identity(self):
        run = self.archived('phase3b_identity_01')
        self.assertEqual(run.errors, [])
        self.assertEqual(run.metrics['bindings'], 62)
        self.assertEqual(run.metrics['binding_ids'], 43)
        self.assertEqual(run.metrics['loaded'], 2)
        self.assertEqual(run.metrics['raw_jobs'], 3)
        self.assertEqual(len(run.frames), 10)
        self.assertEqual(len(run.steps), 3)
        self.assertEqual(run.metrics['expansion_status'], 'censored')
        self.assertIsNone(run.metrics['growth_900_pct'])
        self.assertFalse(run.eligible)

    @unittest.skipUnless(os.getenv('WCM_ARCHIVES'), 'opt in to full 900 s regression')
    def test_corrected_archive(self):
        run = self.archived('baseline_900s_fix02')
        self.assertEqual(run.errors, [])
        self.assertAlmostEqual(run.metrics['growth_900_pct'], 9.88883646)
        self.assertEqual(run.metrics['expansion_s'], 856)
        self.assertEqual(run.metrics['replication_s'], 452)
        self.assertEqual(run.metrics['printed_fene'], 441)
        self.assertEqual(run.metrics['suppressed_updates'], 10)
        self.assertEqual(run.metrics['warning_updates'], 15)
        self.assertEqual(run.metrics['last_unchanged_s'], 855)
        self.assertEqual(run.metrics['bonds_measured'], 12719970)
        self.assertAlmostEqual(run.metrics['max_saved_A'], 47.27142233)
        self.assertEqual(run.metrics['over_limit_s'], [])
        self.assertFalse(run.eligible)

    @unittest.skipUnless(os.getenv('WCM_ARCHIVES'), 'opt in to full 900 s regression')
    def test_failed_archive(self):
        run = self.archived('baseline_900s_fix01')
        self.assertEqual(run.metrics['expansion_s'], 784)
        self.assertEqual(run.metrics['over_limit_s'], [576])
        self.assertEqual(run.metrics['printed_fene'], 816)
        self.assertAlmostEqual(run.metrics['max_saved_A'], 66.69641531)
        self.assertEqual(run.metrics['bonds_measured'], 13747875)
        if os.getenv('WCM_ARCHIVES') == 'raw':
            self.assertIn(576, run.metrics['bad_angle_s'])
        self.assertTrue(run.errors)
        self.assertFalse(run.eligible)
