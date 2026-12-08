# Lambda read-based confirmation

Explicit Lambda controls use the pinned bundled 48,502-bp reference. Both QC
commands map their selected FASTQs directly to this reference: Minimap2 `map-ont`
for Nanopore and `sr` for Illumina (paired or single end). An optional de novo
assembly is supporting evidence, not the source of identity or genome coverage.

Samtools pileup uses mapping/base quality >=20, excludes secondary/supplementary,
duplicate, QC-failed and unmapped alignments, retains paired-overlap correction,
disables BAQ, and does not cap depth. Consensus calls require >=3 qualified
observations and a strict majority. Unassessed positions stay N; no reference
sequence is substituted into gaps. Consensus deletions are represented as dashes.

- Identity: matching consensus bases / assessed alignment columns. Confident
  substitutions, deletions and majority insertions reduce identity.
- Genome coverage: confidently called A/C/G/T reference positions / 48,502.
  Deletions, unresolved mixtures and insufficiently supported positions are not
  covered. Coverage can never exceed 100%.
- Yield depth: all QC-retained bases / 48,502, independent of assembly size.
  The ordinary platform/run depth requirement and read-quality requirement remain.

The default confirmation requirements remain identity >=99% and coverage >=90%,
with existing CLI options `--lambda-min-identity` and `--lambda-min-coverage`.
These are provisional laboratory thresholds, not newly validated by this change.
The technical consensus policy is saved as `qc_reads_to_control_majority_consensus_v1`.
Failed execution is Error, not a measured biological failure or a recycled Pass.
Unmapped/insufficient evidence is Fail. Control failures must not be ignored when
interpreting the run; this change does not relabel other samples' individual metrics.

Evidence under `qc_out/<sample>/lambda_control/` includes `result.json` (schema 2),
`metrics.tsv`, `read_evidence.tsv`, `consensus.fasta` and `alignment.log`. It records
input/reference checksums, tool versions and thresholds. SAM/BAM/pileup and temporary
indexes are removed after assessment. Existing schema-1 assembly/BLAST reports
remain historical evidence; they are not silently recomputed or reinterpreted.

Regression tests: `tests/test_lambda_read_control.py` and
`tests/test_lambda_read_tools.py` (the latter needs Minimap2 and Samtools), plus
the existing control report/status tests in `tests/test_lambda_control.py`.
