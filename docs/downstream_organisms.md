# Downstream organism catalogue

`bactipipe/downstream_organisms.py` defines exact species identities, registered
worksheet abbreviations and legacy relate presets. Both command organism lists
use the same short names; detection databases and typing schemes are selected by
separate adapters. A listed species need not have every typing scheme available.

Examples: `S_aureus` means `Staphylococcus_aureus`, `S_capitis` means
`Staphylococcus_capitis`, and `M_haemolytica` means `Mannheimia_haemolytica`.
Full names, spaces/underscores, case variants and registered dotted abbreviations
are accepted. New abbreviations must be explicitly registered and unique.
Unlisted species use their full names; unknown abbreviations are not expanded.
Subspecies are retained. Genus-only detection does not imply a species.

Relate adapters preserve configured MLST/cgMLST/serotyping presets. Other full
species names use the installed exact-name MLST catalogue. Detect adapters resolve
AMRFinder options against the installed tool list, choose reviewed VirulenceFinder
databases, the curated Mannheimia panel, or the existing VFDB fallback. The E. coli
combined detection policy remains unchanged. Species labels never add database
coverage or prove a negative finding.

Manifest execution uses canonical identities while retaining the original name
in the historical signature contract. Primary conversion carries an internal
`organism_name` annotation alongside compatible legacy keys. Equivalent labeling
alone preserves IDs and results; mixed-species groups are split and changed tool
selection is not disguised as an alias. No historical reports or databases are
rewritten. Exact species names are independent of the upstream QC planning list.
