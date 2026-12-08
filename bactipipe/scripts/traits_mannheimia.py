"""Curated M. haemolytica gene presence and length assessment.

The small reference collection is searched directly with BLASTN (also used by
ABRicate). Keeping every alignment avoids ABRicate's overlapping-hit pruning
before alternate allele lengths can be assessed. No translation/function calls.
"""
from __future__ import annotations

import csv
import hashlib
import json
from bactipipe import command_audit as subprocess
from collections import defaultdict
from importlib.resources import files
from pathlib import Path
from Bio import SeqIO

from bactipipe.scripts.core import env_cmd

FULL = "Present-full-length"
PARTIAL = "Present-partial"
ABSENT = "Absent"
FIELDS = "qseqid sseqid pident length qlen slen qstart qend sstart send bitscore qseq sseq".split()
POLICY = {
    "full_length_min_coverage": 95.0,
    "full_length_min_length_ratio": 0.95,
    "full_length_end_tolerance_nt": 9,
    "lktC_full_length_reference_min_nt": 501,
    "fragment_min_coverage": 20.0,
    "capsule_type_min_identity": 95.0,
    "capsule_type_min_coverage": 95.0,
    "iga1_full_length_reference_min_nt": 4287,
    "iga1_partial_min_coverage": 40.0,
}


def database_path():
    return Path(str(files("bactipipe.data").joinpath("mannheimia_vf")))


def load_database(root=None):
    root = Path(root) if root is not None else database_path()
    manifest = json.loads((root / "manifest.json").read_text())
    for name, expected in manifest["files"].items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != expected:
            raise RuntimeError(f"Mannheimia database checksum mismatch: {name}")
    references = json.loads((root / "references.json").read_text())
    return root, manifest, {r["id"]: r for r in references}


def is_reportable(reference):
    return "_candidate_" not in reference["gene"]


def assess_alignment(hit, reference):
    """Require both ends and near-complete nucleotide length on one contig."""
    qlen = int(hit["qlen"])
    start, end = sorted((int(hit["qstart"]), int(hit["qend"])))
    # Count reference positions actually represented by assembly nucleotides;
    # a long internal deletion must not masquerade as full query coverage.
    represented = sum(q != "-" and s in "ACGT" for q, s in zip(hit["qseq"].upper(), hit["sseq"].upper()))
    coverage = 100 * (end - start + 1) / qlen
    length_ratio = represented / qlen
    eligible = reference["gene"] != "lktC" or qlen >= POLICY["lktC_full_length_reference_min_nt"]
    if reference['gene'] == 'iga1':
        eligible = qlen >= POLICY['iga1_full_length_reference_min_nt']
    full = (eligible and coverage >= POLICY["full_length_min_coverage"]
            and length_ratio >= POLICY["full_length_min_length_ratio"]
            and start - 1 <= POLICY["full_length_end_tolerance_nt"]
            and qlen - end <= POLICY["full_length_end_tolerance_nt"])
    return {"status": FULL if full else PARTIAL, "coverage": coverage,
            "matched_length": represented, "reference_length": qlen,
            "length_ratio": length_ratio, "full_length_reference": eligible}


def summarize_alignments(hits, references, *, sample, min_id, min_cov, database_release=None):
    if database_release is None:
        _, manifest, _ = load_database()
        database_release = manifest["release"]
    genes = {}
    candidates = defaultdict(list)
    fragments = defaultdict(list)
    for reference in references.values():
        if is_reportable(reference):
            genes.setdefault(reference["gene"], reference)
    for hit in hits:
        reference = references[hit["qseqid"]]
        if not is_reportable(reference):
            continue
        assessment = assess_alignment(hit, reference)
        if float(hit["pident"]) < min_id:
            continue
        if assessment["coverage"] >= POLICY["fragment_min_coverage"]:
            fragments[reference["id"]].append((hit, reference, assessment))
        if assessment["coverage"] < min_cov:
            continue
        candidates[reference["gene"]].append((hit, reference, assessment))
    # Complementary fragments support presence, never full length. Repeated
    # copies of the same short segment must not inflate union coverage.
    for ref_id, parts in fragments.items():
        ref = references[ref_id]
        if candidates[ref["gene"]] or len(parts) < 2:
            continue
        positions = set()
        for hit, _, _ in parts:
            positions.update(range(int(hit["qstart"]), int(hit["qend"]) + 1))
        coverage = 100 * len(positions) / ref["length"]
        if coverage < min_cov:
            continue
        hit, _, assessment = max(parts, key=lambda part: float(part[0]["bitscore"]))
        combined = dict(assessment, status=PARTIAL, coverage=coverage,
                        fragments=[{key: h[key] for key in ("sseqid", "qstart", "qend", "sstart", "send", "pident")} for h, _, _ in parts])
        # Fragment summary values are conservative; exact values are in JSON.
        combined.update(identity=min(float(h["pident"]) for h, _, _ in parts),
                        matched_length="", length_ratio="")
        candidates[ref["gene"]].append((hit, ref, combined))
    rows = []
    for gene, representative in sorted(genes.items()):
        row = dict(sample=sample, gene=gene, base_gene=gene,
                   category=representative["category"], note=representative["note"],
                   source="Mannheimia curated", database=f"mannheimia_vf/{database_release}",
                   tool="blastn", status=ABSENT)
        if candidates[gene]:
            hit, ref, assessment = max(candidates[gene], key=lambda item: (
                item[2]["status"] == FULL, float(item[0]["pident"]),
                item[2]["coverage"], float(item[0]["bitscore"])))
            sstart, send = int(hit["sstart"]), int(hit["send"])
            row.update(assessment)
            row.update(identity=float(hit["pident"]), coverage=round(assessment["coverage"], 3),
                       length=abs(send - sstart) + 1, contig=hit["sseqid"],
                       start=min(sstart, send), end=max(sstart, send),
                       strand="+" if send >= sstart else "-", accession=ref["accession"],
                       reference_id=ref["id"])
            if assessment.get("fragments"):
                row.update(identity=assessment["identity"], length="", start="", end="", strand="",
                           contig=",".join(sorted({h["sseqid"] for h in assessment["fragments"]})))
        rows.append(row)
    return rows


def summarize_panel(hits, references, *, sequences, sample, min_id, min_cov, database_release):
    """Retain baseline thresholds; use a documented lower presence threshold for IgA1 remnants."""
    from .mannheimia_genotype import verify_marker_rows
    hits = list(hits)
    rows = summarize_alignments(hits, references, sample=sample, min_id=min_id,
                                min_cov=min_cov, database_release=database_release)
    iga_refs = {k: r for k, r in references.items() if r['gene'] == 'iga1'}
    if iga_refs:
        if any(r['length'] < POLICY['iga1_full_length_reference_min_nt'] for r in iga_refs.values()):
            raise ValueError('IgA1 reference collection contains truncated alleles')
        iga = summarize_alignments([h for h in hits if h['qseqid'] in iga_refs], iga_refs,
                    sample=sample, min_id=min_id,
                    min_cov=POLICY['iga1_partial_min_coverage'], database_release=database_release)[0]
        rows = [iga if row['gene'] == 'iga1' else row for row in rows]
    return verify_marker_rows(rows, sequences)


def capsule_call(rows):
    types = sorted({r["gene"][len("capsule_"):-len("_marker")]
                    for r in rows if r["gene"].startswith("capsule_")
                    and r["gene"].endswith("_marker") and r["status"] == FULL
                    and r["identity"] >= POLICY["capsule_type_min_identity"]
                    and r["coverage"] >= POLICY["capsule_type_min_coverage"]})
    return {"status": "type-associated marker" if len(types) == 1 else "unresolved",
            "types": types, "interpretation": "Genotype marker only; not a capsule expression or serology result."}


def run_mannheimia(*, sample, fasta, out_root, min_id, min_cov, logger_fn, database_root=None):
    root, manifest, references = load_database(database_root)
    output = Path(out_root) / "raw" / "mannheimia_vf" / sample
    output.mkdir(parents=True, exist_ok=True)
    result_path = output / "result.json"
    result_path.unlink(missing_ok=True)
    command = env_cmd("blastn") + [
        "-query", str(root / "references.fasta"), "-subject", str(Path(fasta).resolve()),
        "-task", "blastn", "-strand", "both", "-dust", "no", "-evalue", "1e-10",
        "-perc_identity", str(min_id), "-max_target_seqs", "1000000", "-max_hsps", "50",
        "-outfmt", "6 " + " ".join(FIELDS),
    ]
    logger_fn(f"[{sample}] Mannheimia curated database {manifest['release']}: BLASTN gene/length search")
    with (output / "alignments.tsv").open("w") as stdout, (output / "blastn.log").open("w") as stderr:
        subprocess.run(command, stdout=stdout, stderr=stderr, text=True, check=True)
    with (output / "alignments.tsv").open() as handle:
        rows = summarize_panel(csv.DictReader(handle, fieldnames=FIELDS, delimiter="\t"),
                                    references, sample=sample, min_id=min_id, min_cov=min_cov,
                                    sequences={r.id: str(r.seq) for r in SeqIO.parse(fasta, 'fasta')},
                                    database_release=manifest["release"])
    from .mannheimia_genotype import genotype_call, POLICY as GENOTYPE_POLICY
    result_path.write_text(json.dumps({
        "sample": sample, "database": manifest, "policy": POLICY,
        "thresholds": {"min_identity": min_id, "min_coverage": min_cov},
        "assembly_sha256": hashlib.sha256(Path(fasta).read_bytes()).hexdigest(),
        "command": command, "genes": rows, "capsule": capsule_call(rows),
        "genotype": genotype_call(rows) if any(r['gene'] == 'genotype2_G_marker' for r in rows) else None,
        "genotype_policy": GENOTYPE_POLICY if any(r['gene'] == 'genotype2_G_marker' for r in rows) else None,
        "interpretation": "Absent means no qualifying assembly match. Full-length is a nucleotide-length assessment; toxin function and expression are not assessed.",
    }, indent=2) + "\n")
    return rows
