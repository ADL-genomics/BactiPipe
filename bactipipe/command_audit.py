"""Opt-in execution journal inherited by analytical worker processes.

This module is a subprocess-compatible adapter, not a global monkey patch.
It never changes tool arguments, streams, environment or return/exception policy.
"""
from __future__ import annotations

import fcntl
import hashlib
import inspect
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess as _sp
import sys
import time
from datetime import datetime, timezone
from uuid import uuid4

PREFIX = 'BACTIPIPE_COMMAND '
ENV = 'BACTIPIPE_COMMAND_AUDIT'
RESOURCE_KEYS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS')
_SECRET = re.compile(r'(?i)(?:password|passwd|secret|token|credential|api[-_]key|access[-_]key|authorization)')
_warned = False


def sanitize(value):
    text = str(value)
    # Signed URLs and URL credentials are not reproducibility inputs.
    text = re.sub(r'(https?://)[^\s/@]+:[^\s/@]+@', r'\1[REDACTED]@', text)
    text = re.sub(r'(https?://[^\s?]+)\?[^\s]+', r'\1?[REDACTED]', text)
    text = re.sub(r'(?i)(authorization\s*:\s*).*', r'\1[REDACTED]', text)
    text = re.sub(r'(?i)((?:password|passwd|secret|token|credential|api[-_]key|access[-_]key)[\w-]*\s*[=:]\s*)[^\s,;]+', r'\1[REDACTED]', text)
    return text


def safe_argv(command):
    if isinstance(command, (str, bytes)):
        # Arbitrary shell snippets cannot be reliably scrubbed/tokenized.
        return ['[shell command omitted; use explicit argument vectors]']
    values, hide = [], False
    for value in command:
        value = os.fsdecode(value)
        if hide:
            values.append('[REDACTED]'); hide = False
        elif value.startswith('-') and _SECRET.search(value):
            values.append(value.split('=', 1)[0] + ('=[REDACTED]' if '=' in value else ''))
            hide = '=' not in value
        else:
            values.append(sanitize(value))
    return values


def _clean(value):
    if isinstance(value, dict):
        return {str(k): ('[REDACTED]' if _SECRET.search(str(k)) else
                        safe_argv(v) if (str(k) in ('argv', 'command', 'cmd') or str(k).endswith('_argv')) and isinstance(v, (list, tuple)) else
                        _clean(v)) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    if isinstance(value, (str, Path)):
        return sanitize(value)
    return value


def record(event, **fields):
    global _warned
    target = os.environ.get(ENV)
    if not target:
        return
    payload = _clean(dict(schema=1, event=event, timestamp=datetime.now(timezone.utc).isoformat(),
                          pid=os.getpid(), **fields))
    try:
        data = (json.dumps(payload, sort_keys=True, default=str) + '\n').encode()
        with open(target, 'ab', buffering=0) as handle:
            fcntl.flock(handle, fcntl.LOCK_EX)
            handle.write(data)
            fcntl.flock(handle, fcntl.LOCK_UN)
        # stderr preserves CLI JSON/TSV stdout contracts.
        if event == 'command_start':
            line = f"{PREFIX}{payload['command_id']} [{payload['stage']}] {payload['command']}\n"
        elif event == 'command_end':
            line = f"{PREFIX}{payload['command_id']} exit={payload.get('returncode')} outcome={payload['outcome']} duration={payload['duration_seconds']:.3f}s\n"
        elif event in ('sample_provenance', 'provenance_snapshot'):
            line = f"{PREFIX}{event} sample={payload.get('sample', 'all')} file={payload.get('file', 'analysis_provenance.json')} (details in command journal)\n"
        else:
            line = PREFIX + json.dumps(payload, sort_keys=True, default=str) + '\n'
        os.write(2, line.encode())
    except (OSError, TypeError, ValueError):
        if not _warned:
            _warned = True
            try:
                os.write(2, b'WARNING: BactiPipe command journal could not be written; reproducibility record may be incomplete.\n')
            except OSError:
                pass


def file_identity(path):
    path = Path(path)
    result = {'path': str(path), 'sha256': None}
    try:
        stat = path.stat()
        result.update(size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
        if path.is_file() and stat.st_size <= 1024 * 1024:
            result['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
        else:
            result['checksum_status'] = 'not_computed_large_file_or_directory'
    except OSError:
        result['checksum_status'] = 'unavailable'
    return result


def start(directory, command, options):
    """Start one CLI execution. Nested BactiPipe calls share its journal."""
    existing = os.environ.get(ENV)
    if existing:
        return existing, False
    directory = Path(directory) / 'logs' / 'reproducibility'
    directory.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    path = directory / f'{stamp}__reproducibility__all__{uuid4().hex}.jsonl'
    path.touch(mode=0o600, exist_ok=False)
    os.environ[ENV] = str(path.resolve())
    from bactipipe.reproducibility import source_identity, database_identity
    record('execution_start', pipeline=source_identity(), workflow=command,
           argv=safe_argv(options), cwd=os.getcwd(), database=database_identity(),
           checksum_policy='Only files up to 1 MiB are hashed here; larger-file checksums remain unknown unless supplied by existing provenance.')
    return str(path), True


def output_directory(workflow, argv):
    """Locate public CLI output roots without consuming/reinterpreting tool flags."""
    if any(flag in argv for flag in ('-h', '--help', '--organism-list', '--list-organisms')):
        return None
    def option(*flags, default=None):
        for i, arg in enumerate(argv):
            for flag in flags:
                if arg == flag and i + 1 < len(argv): return argv[i+1]
                if arg.startswith(flag + '='): return arg.split('=', 1)[1]
        return default
    out = option('--outdir', '-o')
    run_name = option('--run_name', '--run-name', '-r')
    if workflow in ('qc-nanopore', 'qc-illumina'):
        return Path(out or os.getcwd()) / run_name if run_name else None
    if workflow in ('relate', 'detect'):
        accession = option('--accession', '-a', default='Unknown')
        return Path(out) if out else (Path(('Typing_' if workflow == 'relate' else 'Detect_') + run_name) / accession if run_name else None)
    if workflow == 'identify': return Path(out) if out else None
    if workflow == 'place-assembly':
        root = option('--cache-root')
        return Path(root) if root else None
    return None


def finish(directory, returncode, owned):
    if not owned:
        return
    # Snapshot existing compact provenance; never recurse into FASTQs/databases.
    for name in ('run_provenance.json', 'versions.json', 'sample_execution_plan.tsv',
                 'qc_cap_history.json', 'analysis_result.json', 'nanopore_assembly_resources.json',
                 'illumina_resources.json'):
        path = Path(directory) / name
        if path.is_file():
            record('provenance_file', identity=file_identity(path))
            if path.suffix == '.json' and path.stat().st_size <= 1024 * 1024:
                try:
                    record('provenance_snapshot', file=name, data=json.loads(path.read_text()))
                except (OSError, ValueError):
                    pass
    record('execution_end', returncode=returncode,
           outcome='completed' if returncode == 0 else 'failed_or_interrupted')
    os.environ.pop(ENV, None)


def _stream(value):
    if value is None: return 'inherited'
    if isinstance(value, int): return {-1:'pipe', -2:'stderr_to_stdout', -3:'devnull'}.get(value, 'file_descriptor')
    return str(getattr(value, 'name', 'stream'))


def _begin(command, kwargs):
    # Logging must never prevent the underlying analysis from running.
    try:
        return _begin_record(command, kwargs)
    except (OSError, ValueError, TypeError):
        record('audit_warning', reason='Command metadata could not be collected')
        return None


def _begin_record(command, kwargs):
    if not os.environ.get(ENV):
        return None
    argv = safe_argv(command)
    # Input paths may contain another tool name; they must not determine stage.
    tool_argv = argv
    if argv and Path(argv[0]).name in ('conda', 'mamba', 'micromamba') and len(argv) > 1 and argv[1] == 'run':
        i = 2
        while i < len(argv) and argv[i].startswith('-'):
            i += 2 if argv[i] in ('-n', '--name', '-p', '--prefix', '--cwd') else 1
        tool_argv = argv[i:]
    programs = tool_argv[:1]
    if programs and Path(programs[0]).name.startswith('python') and len(argv) > 1:
        programs += tool_argv[1:3] if len(tool_argv) > 1 and tool_argv[1] == '-m' else tool_argv[1:2]
    names = ' '.join(Path(arg).name.lower() for arg in programs)
    stage = 'other'
    for category, programs in (
        ('read_qc', ('filtlong', 'fastp')), ('assembly', ('flye', 'skesa', 'spades', 'unicycler')),
        ('assembly_qc', ('checkm',)), ('mapping', ('minimap2', 'samtools', 'bowtie2')),
        ('identification', ('speciesfinder', 'skani', 'kmerfinder', 'kraken', 'gtdbtk')),
        ('typing_detection', ('mlst', 'ska', 'amrfinder', 'abricate', 'virulencefinder', 'serotypefinder', 'seqsero', 'kleborate'))):
        if any(program in names for program in programs):
            stage = category; break
    frame = inspect.currentframe().f_back.f_back.f_back
    origin = f'{Path(frame.f_code.co_filename).name}:{frame.f_code.co_name}'
    env = os.environ if kwargs.get('env') is None else kwargs['env']
    started, ident = time.monotonic(), uuid4().hex
    cwd = str(kwargs.get('cwd') or os.getcwd())
    refs = []
    for arg in argv:
        if '[REDACTED]' not in arg and not arg.startswith('-') and ('/' in arg or '.' in arg):
            path = Path(arg) if Path(arg).is_absolute() else Path(cwd) / arg
            if path.exists() and len(refs) < 32:
                refs.append(file_identity(path))
    streams = {key: _stream(kwargs.get(key)) for key in ('stdin', 'stdout', 'stderr')}
    if kwargs.get('capture_output'):
        streams.update(stdout='pipe', stderr='pipe')
    if kwargs.get('input') is not None:
        streams['stdin'] = 'pipe'
    executable = kwargs.get('executable') or (argv[0] if argv else '')
    record('command_start', command_id=ident, stage=stage, origin=origin, argv=argv,
           command=shlex.join(argv), cwd=cwd, shell=bool(kwargs.get('shell', False)),
           executable=shutil.which(executable, path=env.get('PATH', os.defpath)) if executable else None,
           resources={key: env[key] for key in RESOURCE_KEYS if key in env},
           streams=streams,
           timeout_seconds=kwargs.get('timeout'), file_arguments=refs)
    return ident, started, argv


def _end(state, code=None, error=None, output=None):
    if state is None: return
    ident, started, argv = state
    extra = {}
    if output and any(arg in ('--version', '-version', '-v') for arg in argv):
        if isinstance(output, bytes): output = output.decode(errors='replace')
        extra['version_output'] = str(output)[:2000]
    record('command_end', command_id=ident, returncode=code, duration_seconds=time.monotonic()-started,
           outcome=type(error).__name__ if error else ('completed' if code == 0 else 'failed'), **extra)


def run(*args, **kwargs):
    state = _begin(args[0] if args else kwargs['args'], kwargs)
    try:
        result = _sp.run(*args, **kwargs)
    except BaseException as error:
        _end(state, getattr(error, 'returncode', None), error)
        raise
    _end(state, result.returncode, output=result.stdout or result.stderr)
    return result


def check_output(*args, **kwargs):
    state = _begin(args[0] if args else kwargs['args'], dict(kwargs, stdout=_sp.PIPE))
    try:
        result = _sp.check_output(*args, **kwargs)
    except BaseException as error:
        _end(state, getattr(error, 'returncode', None), error)
        raise
    _end(state, 0, output=result)
    return result


class Popen(_sp.Popen):
    def __init__(self, *args, **kwargs):
        self._audit_communicating = False
        self._audit_state = _begin(args[0] if args else kwargs['args'], kwargs)
        try:
            super().__init__(*args, **kwargs)
        except BaseException as error:
            _end(self._audit_state, error=error)
            self._audit_state = None
            raise

    def _audit_end(self, output=None):
        if self.returncode is not None and self._audit_state and not self._audit_communicating:
            state, self._audit_state = self._audit_state, None
            _end(state, self.returncode, output=output)

    def wait(self, *args, **kwargs):
        try:
            result = super().wait(*args, **kwargs)
        except _sp.TimeoutExpired as error:
            self._audit_timeout(error)
            raise
        self._audit_end()
        return result

    def _audit_timeout(self, error):
        if self._audit_state:
            record('command_timeout', command_id=self._audit_state[0],
                   timeout_seconds=error.timeout, outcome='still_running_until_terminated_or_reaped')

    def communicate(self, *args, **kwargs):
        self._audit_communicating = True
        try:
            result = super().communicate(*args, **kwargs)
        except _sp.TimeoutExpired as error:
            self._audit_timeout(error)
            raise
        finally:
            self._audit_communicating = False
        self._audit_end(result[0] or result[1])
        return result

    def poll(self):
        result = super().poll()
        self._audit_end()
        return result


def __getattr__(name):
    return getattr(_sp, name)
