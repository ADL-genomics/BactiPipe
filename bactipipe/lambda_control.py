"""Explicit Lambda control handling, separate from bacterial identification."""

import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
from bactipipe import command_audit as subprocess
import tempfile
from collections import Counter
from datetime import datetime, timezone

REFERENCE_SEQUENCE_SHA256 = "135c9042edbda8729c0bb550e2747fe968383904344123fad3e71a17b8559383"
MIN_IDENTITY = 99.0
MIN_COVERAGE = 90.0

CONTROL_IDENTIFICATION = "Control confirmation not assessed"


def is_lambda_control(expected_organism):
    """Use the declared organism, never infer a control from its sample filename."""
    return str(expected_organism or "").strip().casefold() == "lambda"


def control_summary_row(sample, quality, quality_verdict, organism, depth, minimum_depth, depth_verdict, evidence=None):
    evidence = evidence or {}
    status = evidence.get("status")
    hit = "Lambda" if status == "Pass" else "Lambda not confirmed" if status == "Fail" else CONTROL_IDENTIFICATION
    identity = evidence.get("identity_percent")
    return [sample, f"{quality:.2f}", quality_verdict, organism, hit,
            f"{identity:.6f}" if identity is not None else "N/A", depth, minimum_depth,
            depth_verdict, "Control" + status if status in {"Pass", "Fail", "Error"} else "Review"]


def percent_threshold(value):
    value = float(value)
    if not math.isfinite(value) or not 0 < value <= 100:
        raise ValueError("Control thresholds must be greater than zero and at most 100.")
    return value


def add_control_arguments(parser):
    parser.add_argument("--lambda-min-identity", type=percent_threshold, default=MIN_IDENTITY,
                        help="Minimum Lambda reference-alignment identity percent (default: 99).")
    parser.add_argument("--lambda-min-coverage", type=percent_threshold, default=MIN_COVERAGE,
                        help="Minimum Lambda reference genome coverage percent (default: 90).")


def alignment_metrics(lines, reference_length):
    """Count each reference position once, assigning overlapping HSPs by best score.

    Identity includes mismatches and alignment gaps. Coverage counts reference bases
    paired to unambiguous query bases, not deletions. Insertions are assigned to a
    neighbouring reference position and counted only with that position's HSP.
    """
    hsps = []
    for line in lines:
        if not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 10:
            raise ValueError("Invalid Lambda BLAST alignment record.")
        qid, sid, qs, qe, ss, se, evalue, score, qseq, sseq = fields
        start, end = int(ss), int(se)
        if not 1 <= start <= reference_length or not 1 <= end <= reference_length or len(qseq) != len(sseq):
            raise ValueError("Invalid Lambda alignment coordinates.")
        if sum(c != '-' for c in sseq) != abs(end-start)+1:
            raise ValueError("Lambda alignment reference span does not match its sequence.")
        score = float(score)
        if not math.isfinite(score):
            raise ValueError("Invalid Lambda alignment score.")
        hsps.append((score, qid, start, end, qseq.upper(), sseq.upper()))
    assigned = {}
    for score, qid, start, end, query, subject in sorted(hsps, key=lambda x: (-x[0], x[1:])):
        step = 1 if end >= start else -1
        pos = start
        columns = {}
        insertions = {}
        for q, s in zip(query, subject):
            if s == '-':
                anchor = pos if min(start,end) <= pos <= max(start,end) else end
                insertions[anchor] = insertions.get(anchor, 0) + 1
                continue
            callable_base = q in 'ACGT' and s in 'ACGT'
            columns[pos] = (int(callable_base and q == s), int(callable_base))
            pos += step
        for pos, (match, covered) in columns.items():
            if pos not in assigned:
                assigned[pos] = (match, covered, 1 + insertions.get(pos, 0))
    matches = sum(x[0] for x in assigned.values())
    covered = sum(x[1] for x in assigned.values())
    length = sum(x[2] for x in assigned.values())
    return {"identity_percent": 100 * matches / length if length else None,
            "reference_coverage_percent": 100 * covered / reference_length,
            "covered_reference_bases": covered, "matching_bases": matches,
            "alignment_columns": length, "alignment_count": len(hsps)}


def assess_assembly_control(assembly, output_dir, *, min_identity=MIN_IDENTITY, min_coverage=MIN_COVERAGE, report=lambda message: None):
    """Align an assembly to the pinned bundled control; retain small evidence files."""
    min_identity, min_coverage = percent_threshold(min_identity), percent_threshold(min_coverage)
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    result = {"schema_version": 1, "assessed_at": datetime.now(timezone.utc).isoformat(),
              "method": "BLASTn assembly-to-control; unique reference-position HSP selection",
              "minimum_identity_percent": min_identity, "minimum_coverage_percent": min_coverage,
              "status": "Error", "identity_percent": None, "reference_coverage_percent": None}
    try:
        reference = Path(__file__).parent / "data" / "lambda.fasta"
        payload = reference.read_bytes()
        sequence = ''.join(line.strip() for line in payload.decode().splitlines() if not line.startswith('>')).upper()
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        if len(sequence) != 48502 or digest != REFERENCE_SEQUENCE_SHA256:
            raise ValueError("Bundled Lambda reference failed length/checksum validation.")
        result["reference"] = {"name": "Bundled Lambda control", "accession": None, "length_bp": len(sequence),
                               "sequence_sha256": digest, "fasta_sha256": hashlib.sha256(payload).hexdigest(),
                               "ncbi_comparison_accession": "NC_001416.1", "ncbi_comparison_differences": 4}
        assembly = Path(assembly)
        result["assembly_sha256"] = hashlib.sha256(assembly.read_bytes()).hexdigest()
        version = subprocess.run(["blastn", "-version"], capture_output=True, text=True, timeout=30, check=True)
        result["tool_version"] = version.stdout.splitlines()[0]
        command = ["blastn", "-query", str(assembly), "-subject", str(reference), "-task", "blastn",
                   "-dust", "no", "-soft_masking", "false", "-evalue", "1e-10",
                   "-outfmt", "6 qseqid sseqid qstart qend sstart send evalue bitscore qseq sseq"]
        result["command"] = command
        with (root / "alignments.tsv").open('w') as out, (root / "alignment.log").open('w') as err:
            subprocess.run(command, stdout=out, stderr=err, timeout=120, check=True)
        with (root / "alignments.tsv").open() as handle:
            result.update(alignment_metrics(handle, len(sequence)))
        identity = result["identity_percent"]
        result["identity_pass"] = identity is not None and identity >= min_identity
        result["coverage_pass"] = result["reference_coverage_percent"] >= min_coverage
        result["status"] = "Pass" if result["identity_pass"] and result["coverage_pass"] else "Fail"
        result["reason"] = "Lambda confirmed against the bundled control reference." if result["status"] == "Pass" else "Lambda reference identity and/or genome coverage did not meet the control thresholds."
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        result["reason"] = f"Lambda reference confirmation could not be completed: {exc}"
    temporary = root / "result.json.tmp"
    temporary.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    os.replace(temporary, root / "result.json")
    with (root / "metrics.tsv").open('w') as handle:
        keys = ['status','identity_percent','reference_coverage_percent','covered_reference_bases',
                'minimum_identity_percent','minimum_coverage_percent','reason']
        writer = csv.DictWriter(handle,fieldnames=keys,delimiter='\t',extrasaction='ignore')
        writer.writeheader(); writer.writerow(result)
    report("Lambda control evidence: " + json.dumps(result, sort_keys=True))
    return result


# Read-mapping policy is versioned independently of the saved pass thresholds.
MIN_MAPPING_QUALITY = 20
MIN_BASE_QUALITY = 20
MIN_CONSENSUS_DEPTH = 3


def _pileup_votes(bases, reference_base):
    """Decode samtools pileup, including strand, indels and read boundaries."""
    votes, insertions = Counter(), Counter()
    i = 0
    while i < len(bases):
        token = bases[i]
        if token == '^':
            i += 2  # next character is mapping quality, not a base
            continue
        if token == '$':
            i += 1
            continue
        if token not in '.,ACGTNacgtn*#<>':
            raise ValueError('Invalid control pileup token')
        base = reference_base if token in '.,' else ('-' if token in '*#' else token.upper())
        i += 1
        insertion = ''
        while i < len(bases) and bases[i] in '+-':
            sign = bases[i]
            i += 1
            start = i
            while i < len(bases) and bases[i].isdigit():
                i += 1
            if start == i:
                raise ValueError('Invalid pileup indel length')
            length = int(bases[start:i])
            allele = bases[i:i+length].upper()
            if len(allele) != length:
                raise ValueError('Truncated pileup indel')
            i += length
            if sign == '+':
                insertion = allele
        if base not in '<>':  # reference skips are not evidence of deletion
            votes[base] += 1
            if base in 'ACGT':
                insertions[insertion] += 1
    return votes, insertions


def pileup_metrics(lines, reference_sequence, *, evidence_handle=None):
    """Unbiased majority consensus: never fill uncovered positions from reference.

    Coverage requires >=3 quality-qualified observations and a strict majority
    A/C/G/T call. Consensus deletions and insertions count against identity;
    deleted/ambiguous/uncovered positions do not count as covered sequence.
    """
    length = len(reference_sequence)
    consensus = ['N'] * length
    seen = set()
    covered = matches = columns = depth_sum = deletions = inserted = 0
    if evidence_handle:
        evidence_handle.write('reference_position\treference_base\tqualified_depth\tconsensus\tinsertion\n')
    for line in lines:
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 6:
            raise ValueError('Incomplete Lambda pileup row')
        position, depth = int(fields[1]), int(fields[3])
        if not 1 <= position <= length or position in seen:
            raise ValueError('Invalid or duplicate Lambda pileup position')
        seen.add(position)
        ref = reference_sequence[position-1]
        if fields[2].upper() != ref:
            raise ValueError('Lambda pileup reference mismatch')
        votes, insertions = _pileup_votes(fields[4], ref) if depth else (Counter(), Counter())
        total = sum(votes.values())
        depth_sum += sum(votes[b] for b in 'ACGT')
        call, insertion = 'N', ''
        if total >= MIN_CONSENSUS_DEPTH:
            winner, count = votes.most_common(1)[0]
            if count > total / 2 and winner in 'ACGT-':
                call = winner
                columns += 1
                matches += call == ref
                covered += call in 'ACGT'
                deletions += call == '-'
                if call in 'ACGT' and insertions:
                    allele, support = insertions.most_common(1)[0]
                    if allele and support > total / 2 and set(allele) <= set('ACGT'):
                        insertion = allele
                        columns += len(allele)
                        inserted += len(allele)
        consensus[position-1] = call + insertion
        if evidence_handle:
            evidence_handle.write(f'{position}\t{ref}\t{total}\t{call}\t{insertion}\n')
    return dict(identity_percent=100*matches/columns if columns else None,
                reference_coverage_percent=100*covered/length,
                covered_reference_bases=covered, matching_bases=matches,
                alignment_columns=columns, consensus_deletion_bases=deletions,
                consensus_insertion_bases=inserted, mapped_mean_depth=depth_sum/length,
                consensus=''.join(consensus))


def control_depth(total_bases, minimum_depth, *, audit_path):
    """Lambda yield depth uses its fixed reference, never a truncated assembly."""
    from .assembly_depth import assembly_depth
    value, verdict = assembly_depth(total_bases, Path(__file__).parent/'data/lambda.fasta',
                                    minimum_depth, audit_path=audit_path)
    path = Path(audit_path)
    audit = json.loads(path.read_text())
    audit['method'] = 'qc_retained_bases / lambda_reference_length_bp'
    audit['reference_length_bp'] = audit.pop('assembly_length_bp')
    audit['reference_sha256'] = audit.pop('assembly_sha256')
    audit.pop('assembly_contigs')
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(audit, indent=2)+'\n')
    temporary.replace(path)
    return value, verdict


def assess_control(reads, output_dir, *, platform='Nanopore', threads=2,
                   min_identity=MIN_IDENTITY, min_coverage=MIN_COVERAGE, report=lambda message: None):
    """Confirm Lambda from QC reads only. Technical errors never reuse old metrics."""
    min_identity, min_coverage = percent_threshold(min_identity), percent_threshold(min_coverage)
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    result = dict(schema_version=2, assessed_at=datetime.now(timezone.utc).isoformat(),
                  method='qc_reads_to_control_majority_consensus_v1',
                  minimum_identity_percent=min_identity, minimum_coverage_percent=min_coverage,
                  minimum_mapping_quality=MIN_MAPPING_QUALITY, minimum_base_quality=MIN_BASE_QUALITY,
                  minimum_consensus_depth=MIN_CONSENSUS_DEPTH, consensus_fraction='strictly >0.5',
                  status='Error', identity_percent=None, reference_coverage_percent=None,
                  identity_pass=False, coverage_pass=False, platform=platform)
    try:
        # These are mutable current-execution products, not iteration archives.
        # Never leave an old consensus downloadable after a failed assessment.
        for name in ('consensus.fasta', 'read_evidence.tsv'):
            (root/name).unlink(missing_ok=True)
        preset = {'nanopore':'map-ont', 'illumina':'sr'}[platform.lower()]
        paths = [Path(reads)] if isinstance(reads, (str, Path)) else [Path(p) for p in reads]
        if len(paths) not in (1, 2) or (preset == 'map-ont' and len(paths) != 1):
            raise ValueError('Expected one Nanopore FASTQ or one/two Illumina FASTQs')
        inputs = []
        for path in paths:
            with path.open('rb') as handle:
                compressed = handle.read(2) == b'\x1f\x8b'
            opener = gzip.open if compressed else open
            with opener(path, 'rb') as handle:
                header, seq, plus, qual = [handle.readline().rstrip(b'\r\n') for _ in range(4)]
            if not header.startswith(b'@') or not plus.startswith(b'+') or not seq or len(seq) != len(qual):
                raise ValueError('Lambda confirmation requires QC FASTQ reads, not an assembly')
            digest = hashlib.sha256()
            with path.open('rb') as handle:
                for chunk in iter(lambda: handle.read(1024*1024), b''):
                    digest.update(chunk)
            if not path.stat().st_size:
                raise ValueError('Empty Lambda QC FASTQ')
            inputs.append(dict(path=str(path), sha256=digest.hexdigest(), bytes=path.stat().st_size))
        result['inputs'] = inputs
        payload = (Path(__file__).parent/'data/lambda.fasta').read_bytes()
        sequence = ''.join(line.strip() for line in payload.decode().splitlines() if not line.startswith('>')).upper()
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        if len(sequence) != 48502 or digest != REFERENCE_SEQUENCE_SHA256:
            raise ValueError('Bundled Lambda reference failed length/checksum validation')
        result['reference'] = dict(name='Bundled Lambda control', accession=None, length_bp=len(sequence),
                                   sequence_sha256=digest, fasta_sha256=hashlib.sha256(payload).hexdigest())
        result['tool_versions'] = {}
        for tool in ('minimap2', 'samtools'):
            version = subprocess.run([tool, '--version'], capture_output=True, text=True, check=True, timeout=30)
            result['tool_versions'][tool] = version.stdout.splitlines()[0]
        cpus = max(1, min(int(threads), 4))
        with tempfile.TemporaryDirectory(prefix='.mapping-', dir=root) as tmp:
            work = Path(tmp)
            reference, sam, bam = work/'reference.fasta', work/'reads.sam', work/'reads.bam'
            reference.write_bytes(payload)  # faidx must not write into installed package
            commands = [
                ['minimap2', '-t', str(cpus), '-ax', preset, '--secondary=no', str(reference), *map(str, paths)],
                ['samtools', 'sort', '-@', str(max(0, cpus-1)), '-m', '256M', '-o', str(bam), str(sam)],
                ['samtools', 'faidx', str(reference)],
                ['samtools', 'mpileup', '-aa', '-B', '-A', '-d', '0', '-q', str(MIN_MAPPING_QUALITY),
                 '-Q', str(MIN_BASE_QUALITY), '--ff', '0xF04', '-f', str(reference), str(bam)],
            ]
            result['commands'] = commands
            with (root/'alignment.log').open('w') as log:
                with sam.open('w') as output:
                    subprocess.run(commands[0], stdout=output, stderr=log, check=True, timeout=900)
                for command in commands[1:3]:
                    subprocess.run(command, stdout=subprocess.DEVNULL, stderr=log, check=True, timeout=900)
                with (work/'pileup.tsv').open('w') as output:
                    subprocess.run(commands[3], stdout=output, stderr=log, check=True, timeout=900)
            with (work/'pileup.tsv').open() as lines, (root/'read_evidence.tsv').open('w') as evidence:
                measured = pileup_metrics(lines, sequence, evidence_handle=evidence)
            consensus = measured.pop('consensus')
            (root/'consensus.fasta').write_text('>Lambda_read_consensus_N_unassessed_dash_deletion\n'+consensus+'\n')
            result.update(measured)
        result['identity_pass'] = result['identity_percent'] is not None and result['identity_percent'] >= min_identity
        result['coverage_pass'] = result['reference_coverage_percent'] >= min_coverage
        result['status'] = 'Pass' if result['identity_pass'] and result['coverage_pass'] else 'Fail'
        result['reason'] = ('Lambda confirmed from QC reads against the bundled control reference.' if result['status']=='Pass'
                            else 'Lambda read-consensus identity and/or genome coverage did not meet the control thresholds.')
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        result['status'] = 'Error'
        result['reason'] = f'Lambda read-mapping confirmation could not be completed: {exc}'
    temporary = root/'result.json.tmp'
    temporary.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    temporary.replace(root/'result.json')
    with (root/'metrics.tsv').open('w') as handle:
        keys = ['status','identity_percent','reference_coverage_percent','covered_reference_bases',
                'minimum_identity_percent','minimum_coverage_percent','reason']
        writer = csv.DictWriter(handle, fieldnames=keys, delimiter='\t', extrasaction='ignore')
        writer.writeheader(); writer.writerow(result)
    report('Lambda control evidence: '+json.dumps(result, sort_keys=True))
    return result
