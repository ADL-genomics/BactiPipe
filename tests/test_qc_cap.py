import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bactipipe import qc_cap
from bactipipe.scripts.nano_qc import qc_nano


class CapTests(unittest.TestCase):
    def setUp(self):
        self.identity = qc_cap.mapping_identity('run', '/data/run', 'NB01', 'Mannheimia haemolytica')
        self.record = dict(identity=self.identity, execution='iteration-1', assembly_length_bp=2737691,
                           completeness=99.8, contamination=0.4, failed=False)
        self.history = dict(schema=1, samples={'P2641816': self.record})

    def resolve(self, history=None, identity=None, size=2524806, **kwargs):
        return qc_cap.resolve(self.history if history is None else history, 'P2641816',
                              self.identity if identity is None else identity, size, **kwargs)

    def test_prior_size_and_fallback(self):
        self.assertEqual(self.resolve()['genome_size_bp'], 2737691)
        self.assertEqual(self.resolve()['previous_execution'], 'iteration-1')
        self.assertEqual(self.resolve({})['genome_size_bp'], 2524806)
        self.assertEqual(self.resolve({}, size=None)['source'], 'size_independent')
        self.assertEqual(self.resolve(size=None)['genome_size_bp'], 2737691)

    def test_bad_assemblies_never_used(self):
        for key, value in [('completeness', None), ('completeness', 80), ('completeness', float('nan')),
                           ('contamination', 11), ('assembly_length_bp', 0),
                           ('assembly_length_bp', 'nan'), ('assembly_length_bp', 2.5), ('failed', True)]:
            with self.subTest(key=key, value=value):
                bad = dict(self.record, **{key: value})
                self.assertEqual(self.resolve({'samples': {'P2641816': bad}})['source'], 'database')
        self.assertEqual(self.resolve(minimum_completeness=100)['source'], 'database')

    def test_mapping_and_control_isolation(self):
        for field in self.identity:
            self.assertEqual(self.resolve(identity={**self.identity, field: 'changed'})['source'], 'database')
        self.assertEqual(self.resolve(size=48502, control=True)['genome_size_bp'], 48502)
        self.assertEqual(self.resolve({'samples': {'OTHER': self.record}})['source'], 'database')
        self.assertEqual(self.identity, qc_cap.mapping_identity('run', '/data/run/', 'barcode01', 'MANNHEIMIA  haemolytica'))

    def test_history_publication_preserves_other_samples_and_invalidates_failed_retry(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / qc_cap.HISTORY
            previous = {'samples': {'other': self.record, 'P2641816': self.record}}
            qc_cap.publish(path, previous, {'P2641816': self.identity}, {}, {'P2641816': 'failed'}, root, 'new')
            saved = qc_cap.read_history(path)
            self.assertEqual(saved['samples']['other'], self.record)
            self.assertEqual(self.resolve(saved)['source'], 'database')
            audit = root / 'qc_out' / 'P2641816'; audit.mkdir(parents=True)
            (audit / 'depth_metrics.json').write_text(json.dumps({'assembly_length_bp': 2737691}))
            qc_cap.publish(path, saved, {'P2641816': self.identity}, {'P2641816': (99, 1)}, {}, root, 'good')
            self.assertEqual(self.resolve(qc_cap.read_history(path))['previous_execution'], 'good')
            path.write_text('broken')
            self.assertEqual(qc_cap.read_history(path)['samples'], {})

    def test_filtlong_uses_prior_size_and_keeps_quality_conversion(self):
        metrics = dict(reads=100, total_bases=1037948505, mean_q_read_np=22, mean_q_base_np=22,
                       mean_q_per_read_arith=30, mean_q_per_base_arith=30)
        with tempfile.TemporaryDirectory() as tmp, \
             patch('bactipipe.scripts.nano_qc.fastq_metrics', return_value=metrics), \
             patch('bactipipe.scripts.nano_qc.filtlong_version', return_value='test'), \
             patch('bactipipe.scripts.nano_qc.filtlong_with_metrics', return_value=metrics) as filt:
            qc_nano(fastq_file='input.fastq', output_fastq='P2641816.fastq', output_dir=tmp,
                    genome_size=2524806, qc_cap=self.resolve())
            command = filt.call_args.kwargs['filtlong_cmd']
            self.assertEqual(command[command.index('--target_bases') + 1], str(2737691 * 300))
            self.assertAlmostEqual(float(command[command.index('--min_mean_q') + 1]), 96.8377223398)
            self.assertEqual(command[command.index('--min_length') + 1], '1000')
            audit = json.loads((Path(tmp) / 'qc_cap.json').read_text())
            self.assertEqual(audit['target_bases'], 821307300)


    def test_execution_plan_separates_cap_from_assembly_estimate(self):
        import csv
        from bactipipe.genome_sizes import GenomeSizeCatalog
        from bactipipe.scripts.qc_plan import write_execution_plan
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'plan.tsv'
            resolution = GenomeSizeCatalog.from_package().resolve('Mannheimia haemolytica')
            write_execution_plan(path, [('P2641816', 'Mannheimia haemolytica', resolution)],
                                 platform='Nanopore', min_quality=15, min_read_length=1000,
                                 min_coverage=50, desired_coverage=300,
                                 qc_caps={'P2641816': self.resolve()})
            with path.open() as handle:
                row = next(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(int(row['genome_size_bp']), resolution.genome_size_bp)
            self.assertEqual(row['qc_cap_genome_size_bp'], '2737691')
            self.assertEqual(row['qc_target_bases'], '821307300')


if __name__ == '__main__':
    unittest.main()
