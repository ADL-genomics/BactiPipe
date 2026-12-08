import csv
import io
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from openpyxl import Workbook
from bactipipe.downstream_organisms import (
    ORGANISMS, DETECT_OPTIONS, canonical_name, display_name, relate_token, worksheet_names,
)
from bactipipe.downstream_manifest import _parse_rows, DownstreamManifestError
from bactipipe.primary_downstream import primary_downstream_tsv
from bactipipe.scripts.traits_organisms import virulence_databases, amrfinder_organism
from bactipipe.mlst_catalog import resolve_mlst, same_mlst_selection


def manifest(name, command='detect', other=''):
    return _parse_rows([
        ['cohort_id', 'command', 'organism', 'other_organism', 'sample_id'],
        ['c1', command, name, other, 'S1'], ['c1', command, name, other, 'S2'],
    ])[0]


class OrganismCatalogueTests(unittest.TestCase):
    def test_every_registered_species_roundtrips_on_both_commands(self):
        self.assertEqual(len(worksheet_names()), len(set(worksheet_names())))
        for entry in ORGANISMS:
            for command in ('relate', 'detect'):
                for value in (entry.short, entry.name, display_name(entry.name),
                              '  ' + entry.short.lower().replace('_', '   ') + '  '):
                    self.assertEqual(canonical_name(value, command), entry.name, value)
                    self.assertEqual(manifest(value, command).organism, entry.name, value)

    def test_genus_does_not_become_a_species_and_subspecies_survive(self):
        self.assertEqual(manifest('Other', other='Staphylococcus').organism, 'Staphylococcus')
        self.assertEqual(canonical_name('Staphylococcus', 'relate'), 'Staphylococcus')
        self.assertEqual(canonical_name('S. capitis'), 'Staphylococcus_capitis')
        self.assertNotEqual(canonical_name('S_equi_subsp_equi'), canonical_name('S_equi_subsp_zooepidemicus'))
        self.assertEqual(manifest('Other', 'relate', 'Novelgenus novelspecies').organism, 'Novelgenus_novelspecies')
        with self.assertRaisesRegex(DownstreamManifestError, 'abbreviation'):
            manifest('Other', other='S. unfamiliar')

    def test_species_specific_tool_selection(self):
        for value in ('S_capitis', 'Staphylococcus capitis', 'Staphylococcus', 'S_epidermidis'):
            self.assertIsNone(virulence_databases(value))
            self.assertIsNone(amrfinder_organism(value, ['Staphylococcus_aureus']))
        self.assertIn('s.aureus_toxin', virulence_databases('S_aureus'))
        self.assertEqual(amrfinder_organism('S_aureus', ['Staphylococcus_aureus']), 'Staphylococcus_aureus')
        self.assertEqual(virulence_databases('E_coli'), virulence_databases('Escherichia'))
        self.assertEqual(virulence_databases('E_cecorum'), 'virulence_ent')

    def test_relate_presets_and_unlisted_mlst_species(self):
        with TemporaryDirectory() as tmp:
            for old, new, scheme in [('salmonella', 'S_enterica', 'senterica'),
                                     ('ecoli', 'E_coli', 'ecoli'),
                                     ('klebsiella', 'K_pneumoniae', 'kpneumoniae')]:
                self.assertEqual(resolve_mlst(new, tmp)['scheme'], scheme)
                self.assertEqual(resolve_mlst(old, tmp)['scheme'], scheme)
            self.assertEqual(relate_token('S_agalactiae'), 'Streptococcus agalactiae')
            self.assertEqual(relate_token('B_subtilis'), 'Bacillus subtilis')
            self.assertNotEqual(relate_token('K_quasipneumoniae'), 'klebsiella')

    def test_original_signature_contract_unchanged(self):
        for command, name in [('relate', 'salmonella'), ('relate', 'ecoli'),
                              ('detect', 'Staphylococcus'), ('detect', 'Staphylococcus_aureus')]:
            cohort = manifest(name, command)
            payload = dict(schema_version=1, cohort_id=cohort.cohort_id, command=command,
                           organism=name, options=cohort.options,
                           samples=[sample.__dict__ for sample in cohort.samples])
            old_signature = sha256(json.dumps(payload, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
            self.assertEqual(cohort.signature, old_signature)
        self.assertEqual(manifest('S_aureus').signature, manifest('Staphylococcus_aureus').signature)
        self.assertEqual(manifest('S_enterica', 'relate').signature, manifest('salmonella', 'relate').signature)

    def test_mlst_resume_ignores_only_equivalent_name_changes(self):
        old = dict(organism='ecoli', scheme='ecoli', status='configured')
        self.assertTrue(same_mlst_selection(old, {**old, 'organism': 'Escherichia_coli'}))
        self.assertFalse(same_mlst_selection(old, {**old, 'scheme': 'ecoli_2'}))
        self.assertFalse(same_mlst_selection(old, {**old, 'organism': 'Salmonella_enterica'}))

    def test_primary_species_labels_preserve_equivalent_legacy_ids_and_signatures(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / 'primary.xlsx'
            workbook = Workbook(); sheet = workbook.active
            sheet.append(['Accession Number', 'Bacteria Species', 'R/D*'])
            sheet.append(['P1-1', 'Staphylococcus capitis', 'D'])
            sheet.append(['P1-2', 'Staphylococcus capitis', 'D'])
            workbook.save(path)
            tsv = primary_downstream_tsv(path, detect_organisms=DETECT_OPTIONS)
            rows = list(csv.reader(io.StringIO(tsv), delimiter='\t'))
            cohort = _parse_rows(rows)[0]
            old_key = ('P1', 'detect', 'Other', 'Staphylococcus', ())
            self.assertEqual(cohort.cohort_id, 'P1-detect-' + sha256(repr(old_key).encode()).hexdigest()[:10])
            self.assertEqual(cohort.organism, 'Staphylococcus_capitis')
            # Removing the new explicit label reproduces the old manifest contract.
            index = rows[0].index('organism_name')
            old = _parse_rows([row[:index] + row[index+1:] for row in rows])[0]
            self.assertEqual(cohort.signature, old.signature)
            sheet.cell(2, 2, 'S_capitis'); sheet.cell(3, 2, 'S_capitis'); workbook.save(path)
            renamed = _parse_rows(csv.reader(io.StringIO(primary_downstream_tsv(path, detect_organisms=DETECT_OPTIONS)), delimiter='\t'))[0]
            self.assertEqual(renamed.cohort_id, cohort.cohort_id)
            self.assertEqual(renamed.signature, cohort.signature)
            sheet.cell(3, 2, 'Staphylococcus epidermidis'); workbook.save(path); workbook.close()
            split = _parse_rows(csv.reader(io.StringIO(primary_downstream_tsv(path, detect_organisms=DETECT_OPTIONS)), delimiter='\t'))
            self.assertEqual(len(split), 2)
            self.assertEqual(len({c.cohort_id for c in split}), 2)
            self.assertEqual({c.organism for c in split}, {'Staphylococcus_capitis', 'Staphylococcus_epidermidis'})

    def test_conflicting_species_annotation_is_rejected(self):
        with self.assertRaisesRegex(DownstreamManifestError, 'conflicts'):
            _parse_rows([['cohort_id', 'command', 'organism', 'organism_name', 'sample_id'],
                         ['c', 'detect', 'Staphylococcus', 'Salmonella_enterica', 'S1']])
