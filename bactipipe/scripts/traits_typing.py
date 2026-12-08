"""Conventional MLST for the Mannheimia detect panel; no relatedness analysis."""
import json
import logging
import os
from pathlib import Path

from bactipipe.mlst_catalog import resolve_mlst, file_sha256
from bactipipe.scripts.type_genomes import run_mlst


def run_mannheimia_mlst(sample, fasta, out_root, db_root, logger_fn):
    output = Path(out_root) / 'raw' / 'mlst' / sample
    output.mkdir(parents=True, exist_ok=True)
    database = Path(db_root or '') / 'mlst_db'
    evidence = dict(sample=sample, assembly_sha256=file_sha256(fasta), status='unavailable')
    value = 'Unavailable'
    try:
        selection = resolve_mlst('Mannheimia haemolytica', database)
        evidence['selection'] = selection
        if selection.get('scheme'):
            logger = logging.getLogger('mannheimia.mlst.' + sample)
            temp = output / 'tmp'
            temp.mkdir(exist_ok=True)
            (output / 'results.txt').unlink(missing_ok=True)
            value = run_mlst(Path(fasta).resolve(), output.resolve(), database.resolve(), temp.resolve(),
                             logger, selection['scheme'], env_name=os.getenv('MLST_ENV', 'genepid'))
            evidence['status'] = 'assigned' if value.startswith('ST') and value[2:].isdigit() else 'unassigned_or_failed'
            if value == 'NA':
                value = 'Unavailable'
            elif value == 'Unknown':
                value = 'Unassigned'
            evidence['status'] = {'Unassigned': 'unassigned', 'Unavailable': 'unavailable'}.get(value, evidence['status'])
        else:
            evidence['reason'] = selection['status']
    except (OSError, ValueError, RuntimeError) as exc:
        evidence['reason'] = str(exc)
    evidence['result'] = value
    (output / 'typing.json').write_text(json.dumps(evidence, indent=2) + '\n')
    logger_fn(f'[{sample}] Conventional MLST: {value}')
    return dict(sample=sample, gene='MLST', category='Typing', result=value,
                note='Seven-gene sequence type', source='PubMLST', tool='mlst',
                database=evidence.get('selection', {}).get('scheme') or '', status=evidence['status'])
