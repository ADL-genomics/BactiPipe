"""Published genotype-marker regions, independent of whole-gene integrity.

The paired-primer rule is deliberately explicit: one mismatch per primer,
five exact 3-prime bases, same contig and inward orientation. It is stricter
than the 2025 paper's in-silico PCR settings, and is validated separately.
"""
from Bio.Seq import Seq

MARKERS = {'genotype1_B1_marker': 'G1', 'genotype2_G_marker': 'G2'}
PRIMERS = {
    'genotype1_B1_marker': ('ACTAATCTGAAGAGCGGCGT', 'TTGGTGGTTGCTGCTTGTAC'),
    'genotype2_G_marker': ('GCACATTAAAATATAGCAGCTTTG', 'CTAAGCCAGAGTGATCCG'),
}
POLICY = dict(marker_min_identity=95, marker_min_coverage=95,
              primer_max_mismatches=1, primer_exact_3prime_bases=5,
              maximum_product_nt=5000, requires_full_length_adhesin_G=False,
              method='Marker BLAST alignment plus paired-primer verification',
              source_doi='10.1371/journal.pone.0325338')


def primer_sites(sequence, primer):
    offset = 0
    while True:
        tail = sequence.find(primer[-5:], offset)
        if tail < 0:
            return
        offset = tail + 1
        pos = tail - len(primer) + 5
        if pos >= 0 and sum(a != b for a, b in zip(sequence[pos:pos + len(primer)], primer)) <= 1:
            yield pos


def amplicons(sequence, gene):
    sequence = sequence.upper()
    forward, reverse = PRIMERS[gene]
    reverse_complement = str(Seq(sequence).reverse_complement())
    for strand, oriented, opposite in ((1, sequence, reverse_complement), (-1, reverse_complement, sequence)):
        reverse_sites = [len(oriented) - p - len(reverse) for p in primer_sites(opposite, reverse)]
        for start in primer_sites(oriented, forward):
            for stop in reverse_sites:
                end = stop + len(reverse)
                if start + len(forward) < stop and end - start <= POLICY['maximum_product_nt']:
                    yield dict(strand=strand, start=start + 1 if strand == 1 else len(sequence) - end + 1,
                               end=end if strand == 1 else len(sequence) - start,
                               length=end-start)


def verify_marker_rows(rows, sequences):
    """Never infer a genotype from a partial CDS or a homologous B1 BLAST hit."""
    for row in rows:
        gene = row['gene']
        if gene not in MARKERS:
            continue
        products = []
        if (row['status'] == 'Present-full-length' and row['identity'] >= POLICY['marker_min_identity']
                and row['coverage'] >= POLICY['marker_min_coverage']):
            for product in amplicons(sequences[row['contig']], gene):
                if row['start'] - 9 <= product['start'] and product['end'] <= row['end'] + 9:
                    products.append(product)
        row['alignment_status'] = row['status']
        row['status'] = 'Detected' if products else 'Not detected'
        row['primer_products'] = products
        row['assessment_kind'] = 'genotype_marker'
    return rows


def genotype_call(rows):
    present = {MARKERS[r['gene']] for r in rows
               if r['gene'] in MARKERS and r.get('status') == 'Detected'}
    return 'Ambiguous' if len(present) > 1 else next(iter(present)) if present else 'ND'
