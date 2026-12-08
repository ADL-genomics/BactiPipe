"""Small, mapping-bound Nanopore QC-cap history; never reads assembly FASTAs."""
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from bactipipe.illumina_parallel import atomic_json

HISTORY = 'qc_cap_history.json'


def read_history(path):
    try:
        data = json.loads(Path(path).read_text())
        if data.get('schema') == 1 and isinstance(data.get('samples'), dict):
            return data
    except (OSError, ValueError, TypeError, AttributeError):
        pass
    return {'schema': 1, 'samples': {}}


def mapping_identity(run, source, barcode, organism):
    return {'run': run, 'source': str(source).rstrip('/'),
            'barcode': barcode.replace('NB', 'barcode'),
            'organism': ' '.join(organism.replace('_', ' ').casefold().split())}


def eligible(record, minimum_completeness, maximum_contamination):
    try:
        length = float(record['assembly_length_bp'])
        completeness = float(record['completeness'])
        contamination = float(record['contamination'])
        return (not record.get('failed', True)
                and all(math.isfinite(v) for v in (length, completeness, contamination))
                and length > 0 and length.is_integer()
                and minimum_completeness <= completeness <= 100
                and 0 <= contamination <= maximum_contamination)
    except (KeyError, TypeError, ValueError):
        return False


def resolve(history, sample, identity, database_size, *, control=False,
            minimum_completeness=90, maximum_contamination=10):
    previous = history.get('samples', {}).get(sample, {})
    decision = {'genome_size_bp': database_size,
                'source': 'fixed_control' if control else ('database' if database_size else 'size_independent'),
                'previous_execution': None, 'identity': identity}
    if (not control and isinstance(previous, dict) and previous.get('identity') == identity
            and eligible(previous, minimum_completeness, maximum_contamination)):
        decision.update(genome_size_bp=int(previous['assembly_length_bp']),
                        source='previous_assembly', previous_execution=previous.get('execution'))
    return decision


def publish(path, previous, identities, checkm, failures, output_dir, execution):
    """Replace attempted samples only; failed/changed inputs cannot revive old sizes."""
    samples = dict(previous.get('samples', {}))
    for sample, identity in identities.items():
        audit = {}
        try:
            audit = json.loads((Path(output_dir) / 'qc_out' / sample / 'depth_metrics.json').read_text())
        except (OSError, ValueError):
            pass
        values = checkm.get(sample, (None, None))
        samples[sample] = {'identity': identity, 'execution': execution,
                           'assembly_length_bp': audit.get('assembly_length_bp'),
                           'completeness': values[0], 'contamination': values[1],
                           'failed': sample in failures}
    atomic_json(Path(path), {'schema': 1, 'updated_at': datetime.now(timezone.utc).isoformat(),
                             'samples': samples})
