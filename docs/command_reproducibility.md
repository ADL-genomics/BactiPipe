# BactiPipe command reproducibility records

Analytical CLI executions retain a schema-1 JSON Lines journal under
`<output>/logs/reproducibility/`. QC uses the run output directory; relate/detect
use their selected output directory. Each invocation has a timestamp and unique
identifier. Ordinary help/version/database-management commands do not create a
journal. Nested analytical processes inherit the parent journal through
`BACTIPIPE_COMMAND_AUDIT`; workers append with an exclusive file lock.

## What is recorded

- Pipeline version and available source-lock/tree identity, initial CLI arguments,
  effective parsed options, and the existing database identity inventory.
- External commands at BactiPipe's invocation boundary: exact argument vectors,
  shell-escaped display command, calling function, working directory, resolved
  executable, stream redirections, timeout and selected thread environment values.
- Command IDs linking start/end events, UTC timestamps, monotonic durations,
  exit codes, launch errors and timeouts. An unfinished start is incomplete,
  not evidence of success. Popen timeouts are observations, not proof that a
  process has terminated; the eventual exit is recorded separately when reaped.
  A command's exit is not the sample QC verdict: some version/help probes or
  retryable attempts legitimately return nonzero within a successful workflow.
- Read-selection/filtering decisions, Nanopore yield-cap basis, available resource
  allocation, and reuse decisions. Reuse records describe the existing validation
  policy; they do not claim an unverified resume file was checksum-verified.
- Existing per-sample identification provenance (including original assembly
  SHA-256, candidate database identity, tool versions and effective thresholds),
  tool version query output, final reported-tool summaries and compact existing
  provenance files. The database collection inventory is not a list of tools
  actually invoked: use command events and per-sample provenance for that.

Human-readable command/event lines are also written to stderr with the
`BACTIPIPE_COMMAND` prefix. stdout is left for normal CLI results. Capture stderr
when retaining a standalone text transcript. The web worker captures these lines
in its normal execution log; Illumina worker command lines are forwarded live.
Large provenance snapshots remain in JSONL rather than bloating the text log.

Coverage includes QC/filtering, assembly, mapping/Lambda checks, CheckM,
SpeciesFinder/ANI, optional phylogenetic follow-up, and relate/detect tool calls.
The adapter does not monkey-patch Python's global subprocess module or change
analytical arguments, subprocess environments, return codes, stream contents or
exception policy. It observes existing commands, not an additional analytical pass.

## Interpretation and limits

These records support reproduction; they are not a self-contained replay script.
Restore the same inputs/databases, install the recorded tool versions, translate
machine-specific paths, and preserve flags, redirected inputs/outputs and thread
settings. Implicit third-party defaults belong to that tool version. Algorithms
may still vary with platform, scheduling and stochastic behavior.

The command logger does not compute input-file checksums or emit checksum-status
placeholders. File arguments retain their paths and available size/mtime metadata;
the focus is commands, options, versions, outcomes and analysis policies. Existing
scientific provenance is preserved, including any checksums it already contains.
Archive-integrity checks remain unchanged. Directory size/mtime is not a content
identity. Reference manifests and original data must be retained separately;
the journal cannot recover deleted inputs.

The logger captures commands BactiPipe launches, not every internal command of
a third-party executable. Direct library/script use without an initialized
journal is not automatically traced. Arbitrary shell-command strings are omitted
rather than claiming they can be safely redacted. Recognized secret arguments,
credential-bearing URLs, signed query strings and secret metadata keys are
redacted. Only named resource environment variables are recorded, never the full
environment. Journals contain internal paths and sample identifiers and must
remain private.

Logging failures warn without replacing a tool's result. Hard termination may
leave unmatched command starts or no execution-end record. No historical commands
or durations are reconstructed. Selected-sample output replacement preserves the
current journal, including commands recorded after the initial result-tree copy.

## Web publication

The web integration archives content-addressed JSONL records alongside immutable
execution logs at `logs/executions/` in the run's local/S3 results. They appear
as **Reproducibility record (JSONL)** in **Execution logs**, available only to
Admin users. QC retries, downstream cohorts and independent species investigations
retain their own executions, including failed executions. This does not change
PDF content, QC thresholds or scientific decisions.

An S3 publication outage leaves the local record for recovery; it must not be
treated as a published archive. Species-investigation publication errors are
logged and retain the local journal. Abrupt host termination can still prevent
final publication; the local incremental record is the recovery source.
