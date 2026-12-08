"""Small real subprocess fixtures: no tools, network or biological inputs."""
import json
import os
from pathlib import Path
import subprocess as native
import sys
import tempfile
import unittest
from unittest.mock import patch

from bactipipe import command_audit as audit


class CommandAuditTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.journal = self.root / 'audit.jsonl'
        self.env = patch.dict(os.environ, {audit.ENV: str(self.journal)})
        self.env.start()
        self.addCleanup(self.env.stop)
        identity = patch('bactipipe.reproducibility.database_identity', return_value={'version': 'fixture-only'})
        identity.start()
        self.addCleanup(identity.stop)

    def events(self, kind=None):
        rows = [json.loads(line) for line in self.journal.read_text().splitlines()]
        return [row for row in rows if row['event'] == kind] if kind else rows

    def test_run_keeps_output_and_logs_effective_streams_resources(self):
        result = audit.run([sys.executable, '-c', 'print("hello")'],
                           capture_output=True, text=True, check=True,
                           env={**os.environ, 'OMP_NUM_THREADS': '8', 'AWS_SECRET_ACCESS_KEY': 'NEVER_PRINT'})
        self.assertEqual(result.stdout, 'hello\n')
        start, end = self.events()
        self.assertEqual(start['streams']['stdout'], 'pipe')
        self.assertEqual(start['resources']['OMP_NUM_THREADS'], '8')
        self.assertEqual(start['command_id'], end['command_id'])
        self.assertEqual(end['returncode'], 0)
        self.assertNotIn('NEVER_PRINT', self.journal.read_text())
        self.assertIn('test_command_audit.py:test_run', start['origin'])

    def test_failure_timeout_and_missing_executable_preserve_exceptions(self):
        with self.assertRaises(native.CalledProcessError) as failed:
            audit.run([sys.executable, '-c', 'raise SystemExit(7)'], check=True)
        self.assertEqual(failed.exception.returncode, 7)
        with self.assertRaises(native.TimeoutExpired):
            audit.run([sys.executable, '-c', 'import time; time.sleep(10)'], timeout=.03)
        with self.assertRaises(FileNotFoundError):
            audit.run(['/definitely/not/a/tool'])
        self.assertEqual([row['outcome'] for row in self.events('command_end')],
                         ['CalledProcessError', 'TimeoutExpired', 'FileNotFoundError'])

    def test_check_false_and_check_output(self):
        self.assertEqual(audit.run([sys.executable, '-c', 'raise SystemExit(3)']).returncode, 3)
        self.assertEqual(audit.check_output([sys.executable, '-c', 'print(1)']), b'1\n')
        self.assertEqual(self.events('command_start')[-1]['streams']['stdout'], 'pipe')

    def test_popen_single_end_with_version_output(self):
        with audit.Popen([sys.executable, '--version'], stdout=audit.PIPE, text=True) as proc:
            output, _ = proc.communicate()
            proc.wait()
            proc.poll()
        self.assertEqual(len(self.events('command_end')), 1)
        self.assertEqual(self.events('command_end')[0]['version_output'], output)

    def test_popen_timeout_is_not_success_and_stream_redirection_recorded(self):
        target = self.root / 'out.txt'
        with target.open('w') as stream:
            with audit.Popen([sys.executable, '-c', 'import time; time.sleep(10)'], stdout=stream) as proc:
                try:
                    with self.assertRaises(native.TimeoutExpired): proc.communicate(timeout=.03)
                finally:
                    proc.kill()
                    proc.communicate()
        self.assertTrue(self.events('command_timeout'))
        self.assertEqual(self.events('command_start')[0]['streams']['stdout'], str(target))
        self.assertEqual(len(self.events('command_end')), 1)
        self.assertNotEqual(self.events('command_end')[0]['returncode'], 0)

    def test_secrets_redacted_in_arguments_nested_provenance_and_shell(self):
        argv = ['tool', '--token', 'sensitive-token', '--password=secret-value',
                'https://user:pass@example.invalid/data?signature=secret-query',
                'Authorization: Bearer sensitive-header']
        audit.record('test', argv=argv, data={'cmd': argv, 'api_key': 'sensitive-key'})
        audit.record('test', argv=audit.safe_argv('echo secret-shell'))
        text = self.journal.read_text()
        for secret in ('sensitive-token', 'secret-value', 'user:pass', 'secret-query',
                       'sensitive-header', 'sensitive-key', 'secret-shell'):
            self.assertNotIn(secret, text)
        self.assertIn('[REDACTED]', text)

    def test_no_global_monkeypatch_and_no_journal_without_opt_in(self):
        self.assertIsNot(native.run, audit.run)
        with patch.dict(os.environ, {}, clear=True):
            audit.run([sys.executable, '-c', 'pass'])
        self.assertFalse(self.journal.exists())

    def test_log_io_failure_does_not_change_tool_success(self):
        with patch.dict(os.environ, {audit.ENV: '/definitely/not/a/directory/audit.jsonl'}):
            self.assertEqual(audit.run([sys.executable, '-c', 'pass']).returncode, 0)

    def test_empty_environment_does_not_inherit_resource_metadata(self):
        with patch.dict(os.environ, {'OMP_NUM_THREADS': '16'}):
            audit.run([sys.executable, '-c', 'pass'], env={})
        self.assertEqual(self.events('command_start')[0]['resources'], {})

    def test_concurrent_workers_inherit_journal_and_append_complete_records(self):
        script = ('from bactipipe import command_audit as a; '
                  'import sys; [a.record("child", item=i) for i in range(8)]; '
                  'a.run([sys.executable,"-c","pass"])')
        workers = [native.Popen([sys.executable, '-c', script], stderr=native.DEVNULL) for _ in range(4)]
        for worker in workers: self.assertEqual(worker.wait(timeout=10), 0)
        self.assertEqual(len(self.events('child')), 32)
        self.assertEqual(len(self.events('command_start')), 4)
        self.assertEqual(len({r['pid'] for r in self.events()}), 4)

    def test_file_metadata_does_not_read_or_checksum_inputs(self):
        small = self.root / 'assembly.fasta'; small.write_text('>x\nACGT\n')
        large = self.root / 'reads.fastq'
        with large.open('wb') as stream: stream.truncate(1024 * 1024 + 1)
        with patch.object(Path, 'read_bytes', side_effect=AssertionError('Must not read input contents')):
            for path in (small, large, self.root, self.root / 'missing'):
                metadata = audit.file_identity(path)
                self.assertEqual(metadata['path'], str(path))
                self.assertNotIn('sha256', metadata)
                self.assertNotIn('checksum_status', metadata)
        self.assertEqual(audit.file_identity(small)['size_bytes'], small.stat().st_size)
        self.assertEqual(audit.file_identity(self.root / 'missing')['metadata_status'], 'unavailable')

    def test_start_nested_finish_provenance_and_incomplete(self):
        os.environ.pop(audit.ENV)
        path, owned = audit.start(self.root, 'identify', ['--outdir', str(self.root)])
        self.journal = Path(path)
        self.assertTrue(owned)
        self.assertNotIn('checksum_policy', self.events('execution_start')[0])
        self.assertEqual(self.journal.stat().st_mode & 0o777, 0o600)
        self.assertEqual(audit.start(self.root, 'nested', []), (str(self.journal.resolve()), False))
        (self.root / 'versions.json').write_text('{"samtools":"1.22"}')
        audit.finish(self.root, None, True)
        self.assertNotIn(audit.ENV, os.environ)
        self.assertEqual(self.events('execution_end')[0]['outcome'], 'failed_or_interrupted')
        self.assertEqual(self.events('provenance_snapshot')[0]['data']['samtools'], '1.22')

    def test_output_roots(self):
        self.assertEqual(audit.output_directory('qc-nanopore', ['-o', '/tmp', '--run_name=R']), Path('/tmp/R'))
        self.assertEqual(audit.output_directory('relate', ['--outdir=/tmp/output']), Path('/tmp/output'))
        self.assertEqual(audit.output_directory('detect', ['-r', 'R', '-a', 'A']), Path('Detect_R/A'))
        self.assertIsNone(audit.output_directory('qc-illumina', ['--help']))


if __name__ == '__main__':
    unittest.main()
