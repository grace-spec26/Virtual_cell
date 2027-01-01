import csv
from io import BytesIO, StringIO
import tarfile
from pathlib import Path
import tempfile
import unittest

from analysis.morphology import conditions, phase3d, study


def fixture():
    return {
        'Time': list(range(9)), 'Volume': [10000] * 4 + [20000] * 5,
        'SA_total': [100] * 4 + [108] * 4 + [110],
        'M_atp_c': [6022] * 9, 'M_adp_c': [3011] * 9, 'M_amp_c': [3011] * 9,
        'F_GLCpts4': [-0.1] * 9,
    }


def read(rows):
    stream = StringIO()
    csv.writer(stream).writerows([[key, *values] for key, values in rows.items()])
    stream.seek(0)
    return phase3d.read_series(stream, duration=8)


class Phase3DTests(unittest.TestCase):
    def test_design_has_separate_controls_and_factorial_contrast(self):
        entries = conditions.catalog(conditions.ROOT)
        base = conditions.reference_medium(entries)
        maps = conditions.resolve_conditions(phase3d.PLAN, base, entries)
        diffs = {label: {k: v for k, v in medium.items() if v != base[k]}
                 for label, medium in maps.items()}
        self.assertEqual(diffs, {
            'reference': {}, 'glucose_half': {'M_glc__D_e': 21.39},
            'glucose_75pct': {'M_glc__D_e': 32.085},
            'glutamine_half': {'M_gln__L_e': 1.0},
            'phosphate_half': {'M_pi_e': 67.0},
            'glucose_glutamine_half': {'M_glc__D_e': 21.39, 'M_gln__L_e': 1.0},
        })

    def test_dynamic_volume_and_signed_flux(self):
        series = read(fixture())
        self.assertAlmostEqual(series.atp_mM.iloc[0], 1)
        self.assertAlmostEqual(series.atp_mM.iloc[4], .5)
        self.assertAlmostEqual(series.adp_mM.iloc[4], .25)
        self.assertAlmostEqual(series.amp_mM.iloc[4], .25)
        self.assertAlmostEqual(series.energy_charge.iloc[4], .625)
        self.assertEqual(series.glucose_flux.iloc[0], -.1)
        self.assertEqual(series.atp_count.iloc[-1], 6022)

    def test_invalid_series(self):
        for key, value in [('Time', 1), ('Volume', 0), ('SA_total', float('nan')),
                           ('M_atp_c', -1), ('M_adp_c', .5), ('F_GLCpts4', float('inf'))]:
            with self.subTest(key=key):
                rows = fixture()
                rows[key][3] = value
                with self.assertRaises(ValueError):
                    read(rows)
        rows = fixture()
        del rows['M_amp_c']
        with self.assertRaisesRegex(ValueError, 'M_amp_c'):
            read(rows)
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            phase3d.read_series(StringIO('Time,0,1\nM_atp_c,1,1\nM_atp_c,2,2\n'), 1)

    def test_event_windows_exclude_event_and_require_full_followup(self):
        data = read(fixture())
        data.loc[4, 'atp_mM'] = 25
        result = phase3d.event_summary(data, 4, width=4)
        self.assertAlmostEqual(result['atp_before_mM'], 1.)
        self.assertAlmostEqual(result['atp_after_mM'], .5)
        self.assertEqual(result['atp_at_expansion_mM'], 25)
        self.assertIsNone(phase3d.event_summary(data, 8, width=4)['atp_after_mM'])
        self.assertIsNone(phase3d.event_summary(data, None)['atp_at_expansion_mM'])

    def test_checksum_failure_before_archive_read(self):
        with tempfile.TemporaryDirectory() as path:
            folder = Path(path)
            (folder / 'r1.tgz').write_bytes(b'bad archive')
            with self.assertRaisesRegex(ValueError, 'SHA-256'):
                phase3d.read_archive(folder, {'run_id': 'r1'}, '0' * 64)

    def test_read_real_gzip_format(self):
        with tempfile.TemporaryDirectory() as path:
            folder = Path(path)
            file = folder / 'r1.tgz'
            csv_data = StringIO()
            csv.writer(csv_data).writerows([[k, *v] for k, v in fixture().items()])
            with tarfile.open(file, 'w:gz') as archive:
                for name, blob in [('counts_and_fluxes.csv', csv_data.getvalue().encode()),
                                   ('bindings.csv', b'met_id\nglc__D_e\n'),
                                   ('manifest.json', b'{"run_id":"r1"}')]:
                    info = tarfile.TarInfo('project/Data/r1/' + name)
                    info.size = len(blob)
                    archive.addfile(info, BytesIO(blob))
            m, data, bindings = phase3d.read_archive(
                folder, {'run_id': 'r1', 'duration_s': 8}, study.digest(file))
            self.assertEqual(bindings, [{'met_id': 'glc__D_e'}])
            self.assertEqual(m['run_id'], 'r1')
            self.assertEqual(len(data), 9)
            self.assertEqual(list(folder.iterdir()), [file])

    def test_reject_unverified_event_or_excluded_run(self):
        q = dict(eligible=True, errors=[], evidence='raw', duration_s=900,
                 expansion_status='observed', last_unchanged_s=723, expansion_s=724,
                 membrane_frames=901, loaded=225, grid_source='MinCell.lm')
        self.assertIsNone(phase3d.check_quality(q))
        for change in (dict(eligible=False), dict(errors=['error']), dict(loaded=222),
                       dict(last_unchanged_s=0), dict(expansion_status='unknown')):
            with self.assertRaises(ValueError):
                phase3d.check_quality(dict(q, **change))

    def test_output_cannot_replace_existing_directory(self):
        with tempfile.TemporaryDirectory() as path:
            with self.assertRaises(FileExistsError):
                phase3d.prepare(Path(path))

    def test_draft_checks_both_glutamine_bindings(self):
        entries = conditions.catalog(conditions.ROOT)
        maps = conditions.resolve_conditions(phase3d.PLAN, conditions.reference_medium(entries), entries)
        rows = [dict(met_id=k, reaction=r, parameter='Sub1', verified='True',
                     conc_mM=str(v.reference_mM))
                for k, v in entries.items() for r in v.reactions]
        expected = phase3d.binding_plan(entries, maps, rows)
        targets = expected[expected.condition_id == 'glucose_glutamine_half']
        self.assertEqual(set(targets.reaction), {'GLNabc', 'GLNt2r', 'GLCpts4'})
        self.assertEqual(len(expected), 8)
        for field, value in [('verified', 'False'), ('conc_mM', '0.01'), ('parameter', '')]:
            bad = [dict(r, **{field: value}) if r['reaction'] == 'GLNabc' else r for r in rows]
            with self.assertRaises(ValueError):
                phase3d.binding_plan(entries, maps, bad)
        with self.assertRaises(ValueError):
            phase3d.binding_plan(entries, maps, [r for r in rows if r['reaction'] != 'GLNt2r'])

    def test_draft_report_has_no_run_schedule(self):
        with tempfile.TemporaryDirectory() as path:
            out = Path(path) / 'draft'
            phase3d.prepare(out)
            self.assertEqual({f.name for f in out.iterdir()},
                             {'resolved_medium.csv', 'differences.csv', 'medium_support.csv'})
            with (out / 'resolved_medium.csv').open() as stream:
                self.assertEqual(len(list(csv.DictReader(stream))), 6 * 52)
