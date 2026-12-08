import ast
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bactipipe.lambda_control import pileup_metrics, assess_control, control_depth


class LambdaReadControlTests(unittest.TestCase):
    def metrics(self, reference, rows):
        return pileup_metrics([f'Lambda\t{i}\t{reference[i-1]}\t{depth}\t{bases}\tIII'
                               for i, depth, bases in rows], reference)

    def test_full_read_coverage_does_not_need_an_assembly(self):
        result = self.metrics('ACGT', [(i, 4, '..,,') for i in range(1, 5)])
        self.assertEqual(result['reference_coverage_percent'], 100)
        self.assertEqual(result['identity_percent'], 100)

    def test_missing_region_is_not_filled_from_reference(self):
        result = self.metrics('ACGT', [(1, 4, '..,,'), (2, 0, '*')])
        self.assertEqual(result['reference_coverage_percent'], 25)
        self.assertEqual(result['identity_percent'], 100)
        self.assertEqual(result['consensus'], 'ANNN')

    def test_min_depth_ties_ambiguity_and_zero_alignments(self):
        result = self.metrics('ACGT', [(1, 2, '..'), (2, 4, '..AA'), (3, 3, 'NNN'), (4, 0, '*')])
        self.assertEqual(result['reference_coverage_percent'], 0)
        self.assertIsNone(result['identity_percent'])

    def test_consensus_not_raw_read_identity(self):
        result = self.metrics('ACGT', [(i, 5, '....N') for i in range(1, 5)])
        self.assertEqual(result['identity_percent'], 100)
        result = self.metrics('ACGT', [(1, 5, '..TTT')])
        self.assertEqual(result['identity_percent'], 0)

    def test_deletion_and_insertion_penalize_identity(self):
        deleted = self.metrics('ACGT', [(1, 3, '..,'), (2, 3, '***'), (3, 3, '..,'), (4, 3, '..,')])
        self.assertEqual(deleted['identity_percent'], 75)
        self.assertEqual(deleted['reference_coverage_percent'], 75)
        inserted = self.metrics('AC', [(1, 3, '.+1T.+1t,+1T'), (2, 3, '..,')])
        self.assertAlmostEqual(inserted['identity_percent'], 200/3)
        self.assertEqual(inserted['reference_coverage_percent'], 100)
        self.assertEqual(inserted['consensus'], 'ATC')

    def test_strands_read_boundaries_and_indel_lengths(self):
        result = self.metrics('AC', [(1, 3, '^].$,+12ACGTACGTACGT.+12ACGTACGTACGT'), (2, 3, 'Cc.')])
        self.assertEqual(result['consensus_insertion_bases'], 12)
        self.assertEqual(result['reference_coverage_percent'], 100)
        self.assertEqual(self.metrics('A', [(1, 3, '.-2CG,.-2CG')])['identity_percent'], 100)

    def test_no_reference_skips_or_malformed_pileup(self):
        self.assertEqual(self.metrics('A', [(1, 4, '<>..')])['reference_coverage_percent'], 0)
        for rows in [[(1, 3, '..?')], [(1, 3, '.+4AC')], [(1, 3, '...'), (1, 3, '...')]]:
            with self.assertRaises(ValueError):
                self.metrics('A', rows)

    def test_missing_reads_replace_previous_pass_with_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'result.json').write_text('{"status":"Pass"}')
            result = assess_control(root/'missing.fastq', root)
            self.assertEqual(result['status'], 'Error')
            self.assertIsNone(result['identity_percent'])
            self.assertEqual(json.loads((root/'result.json').read_text())['status'], 'Error')

    def test_fixed_reference_depth_no_assembly_inflation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'depth.json'
            depth, verdict = control_depth(14579444, 50, audit_path=path)
            self.assertAlmostEqual(depth, 14579444/48502)
            self.assertEqual(verdict, 'Pass')
            self.assertEqual(json.loads(path.read_text())['reference_length_bp'], 48502)
            self.assertEqual(control_depth(48502, 50, audit_path=path)[1], 'Fail')

    def test_cli_callers_pass_reads_not_assembly_on_both_platforms(self):
        root = Path(__file__).parents[1]/'bactipipe/scripts'
        for name, variable, platform in [('run_nanopore_qc.py','control_reads','Nanopore'),
                                         ('run_illumina_qc.py','fastqs','Illumina')]:
            tree = ast.parse((root/name).read_text())
            calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                     and n.func.id == 'assess_control']
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0].args[0].id, variable)
            self.assertEqual(next(k.value.value for k in calls[0].keywords if k.arg=='platform'), platform)

    def test_actual_command_contract_and_consensus_threshold_verdicts(self):
        # Exercise tool plumbing with a synthetic pileup against the real pinned reference.
        import subprocess
        from bactipipe import lambda_control as module
        reference = ''.join((Path(module.__file__).parent/'data/lambda.fasta').read_text().splitlines()[1:])
        for mode, status in [('full','Pass'), ('partial','Fail'), ('different','Fail'), ('empty','Fail')]:
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp:
                reads = Path(tmp)/'reads.fastq'
                reads.write_text('@r\nACGT\n+\nIIII\n')
                def execute(command, **kwargs):
                    if command[1] == 'mpileup':
                        self.assertIn('0xF04', command)
                        limit = {'full':len(reference),'partial':100,'different':len(reference),'empty':0}[mode]
                        for i, ref in enumerate(reference[:limit], 1):
                            bases = ('CCC' if ref != 'C' else 'AAA') if mode == 'different' else '...'
                            kwargs['stdout'].write(f'Lambda\t{i}\t{ref}\t3\t{bases}\tIII\n')
                    return subprocess.CompletedProcess(command, 0, stdout='tool v1\n')
                with patch.object(module.subprocess, 'run', side_effect=execute):
                    result = assess_control([reads], Path(tmp)/'control', platform='Illumina')
                self.assertEqual(result['status'], status)
                self.assertEqual(result['method'], 'qc_reads_to_control_majority_consensus_v1')


if __name__ == '__main__':
    unittest.main()
