import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

os.environ.setdefault('MPLBACKEND', 'Agg')
from analysis.morphology import audit, compare

GLUCOSE = ('glc__D_e', 'GLCpts4', 'Sub1')


def cell(name, condition, growth, seed):
    r = audit.Audit(name, condition, 900)
    r.manifest = dict(wcm_revision='r1', code_sha256={'Hook.py': 'fixed'}, dna_seed=seed)
    r.bindings = {GLUCOSE: 42.78 if condition == 'reference' else 21.39,
                  ('ribflv_e', 'RIBFLVabc', 'Sub2'): .003013}
    r.metrics.update(growth_900_pct=growth, expansion_status='censored')
    return r


class Comparison(unittest.TestCase):
    def setUp(self):
        self.ref = cell('a', 'reference', 10, 1)
        self.low = cell('b', 'glucose_half', 7, 2)

    def test_percentage_points_and_sensitivity(self):
        flagged = cell('c', 'glucose_half', 13, 3)
        flagged.flags.append('transient warnings')
        rows = compare.summarize([self.ref, self.low, flagged])
        row = next(r for r in rows if r['condition']=='glucose_half')
        self.assertEqual((row['valid'], row['flagged'], row['censored']), (2, 1, 2))
        self.assertEqual((row['min_pct'], row['median_pct'], row['max_pct']), (7, 10, 13))
        self.assertEqual(row['delta_pp'], 0)
        self.assertEqual(row['unflagged_delta_pp'], -3)

    def test_archived_failed_and_missing_endpoints_do_not_supply_a_control(self):
        for reason in ('historical', 'failed', 'short', 'missing'):
            with self.subTest(reason=reason):
                ref = cell('r', 'reference', 10, 1)
                if reason == 'historical':
                    ref.source = 'legacy raw'
                if reason == 'failed':
                    ref.errors.append('rescue')
                if reason == 'short':
                    ref.duration = 9
                if reason == 'missing':
                    ref.metrics['growth_900_pct'] = None
                rows = compare.summarize([ref, self.low])
                self.assertTrue(all(r['delta_pp'] is None for r in rows))

    def test_incompatible_cells_must_not_be_pooled(self):
        for reason in ('duplicate', 'code', 'parameter', 'extra_diff', 'seed'):
            with self.subTest(reason=reason):
                b = cell('b', 'glucose_half', 8, 2)
                if reason == 'duplicate':
                    b.run_id = 'a'
                if reason == 'code':
                    b.manifest['code_sha256'] = {'Hook.py': 'different'}
                if reason == 'parameter':
                    b.bindings[('glc__D_e','GLCpts4','Sub2')] = b.bindings.pop(GLUCOSE)
                if reason == 'extra_diff':
                    b.bindings[('ribflv_e','RIBFLVabc','Sub2')] = 0.1
                if reason == 'seed':
                    b.manifest['dna_seed'] = 1
                with self.assertRaises(ValueError):
                    compare.summarize([self.ref, b])

    def test_short_checks_verify_bindings_without_pooling(self):
        self.ref.duration = self.low.duration = 12
        self.assertFalse(any(row['valid'] for row in compare.summarize([self.ref, self.low])))
        self.low.bindings[GLUCOSE] = 42.78
        with self.assertRaises(ValueError):
            compare.summarize([self.ref, self.low])

    def test_no_output_reuse(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            with self.assertRaises(FileExistsError):
                compare.write_report([self.ref, self.low], out)

    @unittest.skipUnless(os.getenv('WCM_ARCHIVES'), 'local archives required')
    def test_regression_report_labels_sources(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)/'report'
            folders = [Path('outputs')/r for r in ('phase3b_identity_01','baseline_900s_fix02')]
            compare.compare_runs(folders, out, archived=True)
            rows = audit.table(out/'cells.csv')
            self.assertEqual(len(rows), 2)
            self.assertTrue(all(r['eligible']=='False' for r in rows))
            self.assertTrue(all(not r['delta_pp'] for r in audit.table(out/'conditions_summary.csv')))
            self.assertTrue((out/'comparison.png').is_file())
            self.assertTrue((out/'area_components.png').is_file())
            self.assertTrue((out/'expansion_900s.png').is_file())
            self.assertFalse((out/'expansion_9s.png').exists())
            self.assertEqual(rows[0]['raw_jobs'], '3')
