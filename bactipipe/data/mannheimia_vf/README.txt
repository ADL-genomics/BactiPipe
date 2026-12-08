Mannheimia haemolytica curated reference collection, 1.1.0 (stable)

Released 2026-12-05 after reference and laboratory regression checks of
1.1.0-draft.2. The original 1.0.0 sequences are retained; nine references add
adhesin G, IgA1 protease and two regional genotype markers. The manifest retains the previous release's
checksum and all collection provenance. Database versions are independent of
the BactiPipe software version; future reference-content changes require a new
database release. Stable denotes a frozen database release, not clinical validation.

116 nucleotide references with source annotations in
references.json. The 30 named targets comprise lktA/B/C/D,
capsule-associated genes/typing markers, adhesin_G, iga1 and G1/G2 regions.
The remaining annotation candidates
are retained for audit and excluded from diagnostic gene calls.

Source collection: 236 GenBank records and 382 RefSeq genomes, collected
2026-12-04. The expansion retained complete annotated CDS and removed exact
sequence duplicates. manifest.json records the original collection/build
identities and hashes of the packaged data. No clinical-validation claim.

Capsule markers: Iguchi et al., Scientific Reports (2025),
https://doi.org/10.1038/s41598-025-97176-z ; supplementary full-length FASTA:
https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-025-97176-z/MediaObjects/41598_2025_97176_MOESM3_ESM.fas
Original supplementary identifiers, source URLs and provenance are retained.
The article states CC BY-NC-ND 4.0. These source data are not relicensed under
the software's MIT license. Review rights before external redistribution.

Call policy: qualifying single BLASTN alignments must meet detect's identity
and coverage thresholds (defaults 90%/60%). Present-full-length additionally
requires >=95% reference coverage, >=95% reference positions represented by
ACGT in the assembly, and no more than 9 nt missing at either reference end.
Otherwise a qualifying alignment is Present-partial. Absent means no
qualifying assembly match, including fragments below the search thresholds.
Separate fragments/contigs are not joined into a full-length gene.
Complementary fragments each covering >=20% of an allele at the selected
identity can establish Present-partial when their union reaches the selected
coverage. Their union coverage, minimum identity and contigs are reported;
individual fragment coordinates are retained in the raw JSON.
Full-length is relative to an annotated allele, allowing small endpoint
differences. It does not establish protein function, expression, or absence
of frameshifts/internal stops. This workflow intentionally does not translate
genes or predict these effects.

Known alternate-start lktC annotations of 405/456 nt remain in the collection
but cannot establish full length; a qualifying 501/504 nt allele is required.
The best full-length hit is preferred, then identity, coverage and bitscore.
Capsule type association requires a full-length marker at >=95% identity and
coverage. Multiple competing types or no marker leave type unresolved;
A14/A16 remains a group. These are genotype markers, not serological calls.
Organism selection must be based on independent identification: homologous
leukotoxin genes also occur in related species. This is not a species test.

BLASTN is used from the existing ABRICATE_ENV (default genepid). Direct
search of this small FASTA retains alternate overlapping alleles for length
assessment without installing mutable or platform-specific index files.
Raw alignments, per-sample JSON, input checksum, command and policy are saved
under raw/mannheimia_vf/<sample>. Standard detect TSV/PDF reports preserve the
same functional categories used for other organisms.

Main cohort TSV/PDF and web sample reports show conventional seven-gene MLST,
Predicted capsule type, Predicted genotype (G1/G2/Ambiguous/ND), the four
leukotoxin genes and iga1. The whole-gene adhesin_G assessment is retained only
in detailed outputs; its regional marker remains in use for G2 typing.
Individual capsule and genotype-marker calls remain in the
per-sample .vf.tsv and detailed JSON. Type results are A1, A2, etc., A14/A16,
Ambiguous (competing qualifying markers), or ND (Not detected: no qualifying marker).
ND does not establish absence of a capsule.
This summary does not assert whole-locus completeness or capsule expression.
PDF gene cells use F = Present-full-length, P = Present-partial, - = Absent;
detailed TSVs continue to use the full status labels.

Genotype assignment uses separate B1 and adhesin G marker regions with
paired-primer verification, not presence or completeness of the adhesin G gene.
The marker policy is recorded in genotype_policy.json. Both markers yield
Ambiguous; neither yields ND. IgA1 presence uses 40% reference coverage to retain
known partial remnants; full-length assessment still requires a complete
reference and the general endpoint/length criteria. No SNP analysis is performed.
Marker methods: https://doi.org/10.1371/journal.pone.0325338

Validation: all 81 labeled reference genomes concordant, including 20 held-out
genomes; the unassigned outlier remains ND. Original leukotoxin/capsule calls
are unchanged across the laboratory regression panel. validation.json records
the evidence summary identity. These checks do not establish clinical sensitivity
or specificity. MLST uses the independently installed PubMLST catalog and retains
its checksum, source and access limitations in raw/mlst/<sample>/typing.json.
