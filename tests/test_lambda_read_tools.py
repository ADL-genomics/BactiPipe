"""Small real-tool fixtures; skipped when the analytical tools are unavailable."""
import shutil
import tempfile
import unittest
from pathlib import Path

from bactipipe import lambda_control as control


@unittest.skipUnless(shutil.which('minimap2') and shutil.which('samtools'), 'mapping tools required')
class LambdaReadToolTests(unittest.TestCase):
    def test_illumina_pairs_consensus_variants_and_missing_sequence(self):
        reference = ''.join((Path(control.__file__).parent/'data/lambda.fasta').read_text().splitlines()[1:])
        for mode, expected in [('full','Pass'), ('partial','Fail'), ('mismatches','Fail'),
                               ('low_base_quality','Fail'), ('unmapped','Fail')]:
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                sequence = reference[:20000] if mode=='partial' else reference
                if mode == 'mismatches':
                    sequence = ''.join(('A' if b != 'A' else 'C') if i%40==0 else b for i,b in enumerate(sequence))
                if mode == 'unmapped':
                    sequence = 'A'*1000
                paths = [root/'r1.fastq', root/'r2.fastq']
                with paths[0].open('w') as r1, paths[1].open('w') as r2:
                    for i, start in enumerate(range(0, len(sequence)-249, 25)):
                        fragment = sequence[start:start+250]
                        for mate, handle, read in [(1,r1,fragment[:150]), (2,r2,fragment[-150:].translate(str.maketrans('ACGT','TGCA'))[::-1])]:
                            quality = '+' if mode=='low_base_quality' else 'I'
                            handle.write(f'@pair{i}/{mate}\n{read}\n+\n{quality*len(read)}\n')
                result = control.assess_control(paths, root/'result', platform='Illumina')
                self.assertEqual(result['status'], expected, result)
                if mode == 'full':
                    self.assertEqual(result['identity_percent'], 100)
                    self.assertGreater(result['reference_coverage_percent'], 99)
                elif mode == 'partial':
                    self.assertLess(result['reference_coverage_percent'], 50)
                elif mode == 'mismatches':
                    self.assertLess(result['identity_percent'], 99)
                    self.assertGreater(result['reference_coverage_percent'], 90)
                else:
                    self.assertEqual(result['reference_coverage_percent'], 0)
                    self.assertIsNone(result['identity_percent'])

    def test_nanopore_full_length_reads_do_not_need_flye(self):
        reference = ''.join((Path(control.__file__).parent/'data/lambda.fasta').read_text().splitlines()[1:])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reads = root/'reads.fastq'
            reads.write_text(''.join(f'@r{i}\n{reference}\n+\n'+('I'*len(reference))+'\n' for i in range(5)))
            result = control.assess_control(reads, root/'result', platform='Nanopore')
            self.assertEqual(result['status'], 'Pass', result)
            self.assertEqual(result['identity_percent'], 100)
            self.assertEqual(result['reference_coverage_percent'], 100)


if __name__ == '__main__':
    unittest.main()
