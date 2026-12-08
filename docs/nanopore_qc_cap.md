# Nanopore iteration-aware QC cap

The retained-read target remains 300 × a genome-size estimate. For a matching
run, source directory, sample identifier, barcode and entered organism, a prior
assembly length is preferred over the controlled organism catalogue estimate.
The previous sample must have completed successfully, have a positive finite
assembly length, and meet the current CheckM completeness and contamination
limits. Missing CheckM values are not passing. Otherwise the catalogue is used;
Unknown organisms without an eligible previous assembly remain uncapped.
Lambda always uses its fixed 48,502 bp reference, never a bacterial assembly.

This changes the QC cap only. Flye's existing known/unknown assembly planning is
unchanged. Final reported depth remains retained QC bases divided by the current
assembly length; it may be slightly above or below 300X.

`qc_cap_history.json` is a compact run-level snapshot, written after the final QC
summary. A failed attempted sample replaces its earlier entry with an ineligible
record; untouched samples survive selected-sample updates. Each record includes
its mapping identity, execution identifier, assembly length and CheckM metrics.
`qc_out/<sample>/qc_cap.json` records the cap actually applied, with the selected
source, prior execution identifier and target bases. The execution-plan TSV
separates the catalogue/assembly estimate from the QC-cap estimate.

The CLI reads history from the output run directory by default. To use a prior
run directory's history while producing fresh outputs, pass
`--previous-qc-cap-history /path/to/previous/run/qc_cap_history.json`.
Run name and sample mapping must still match. `--update-existing --only-sample`
passes the existing history into its isolated retry and publishes the updated
history with the merged results. Existing cached QC outputs are not implicitly
rerun just because the cap policy changed.

Historical results lacking this mapping-bound record use the catalogue for the
first execution after this change. That execution establishes history for the
next iteration; the implementation does not guess historical barcode mappings
or infer completeness from a successful assembly exit code.
