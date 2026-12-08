import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from Bio.Seq import Seq
from bactipipe.primary_downstream import organism_token, conversion_identity
from bactipipe.scripts import traits_mannheimia as mh, traits_report, traits_typing
from bactipipe.scripts.mannheimia_genotype import PRIMERS, verify_marker_rows, genotype_call
from bactipipe.scripts.traits_presentation import report_panel_rows
from bactipipe.scripts.traits_organisms import has_curated_mannheimia


def marker(gene, *, sequence=None, contig='c', status=mh.FULL):
    forward, reverse = PRIMERS[gene]
    sequence = sequence or forward + 'A' * 80 + str(Seq(reverse).reverse_complement())
    row = dict(gene=gene, contig=contig, status=status, start=1, end=len(sequence),
               identity=100, coverage=100, database='mannheimia_vf/test')
    return row, sequence


class RevampTests(unittest.TestCase):
    def test_g2_marker_independent_of_partial_or_absent_adhesin(self):
        for status in (mh.PARTIAL, mh.ABSENT):
            row, seq = marker('genotype2_G_marker')
            rows = [dict(gene='adhesin_G', status=status), row]
            verify_marker_rows(rows, {'c': seq})
            self.assertEqual(genotype_call(rows), 'G2')
            self.assertEqual(rows[0]['status'], status)

    def test_primer_specificity_reverse_and_incomplete_markers(self):
        row, seq = marker('genotype1_B1_marker')
        verify_marker_rows([row], {'c': str(Seq(seq).reverse_complement())})
        self.assertEqual(row['status'], 'Detected')
        row, seq = marker('genotype1_B1_marker')
        changed = list(seq);i=len(PRIMERS[row['gene']][0])-1
        changed[i] = 'A' if changed[i] != 'A' else 'C'
        verify_marker_rows([row], {'c': ''.join(changed)})
        self.assertEqual(row['status'], 'Not detected')
        row, seq = marker('genotype2_G_marker', status=mh.PARTIAL)
        row.update(start='', end='')
        verify_marker_rows([row], {'c': seq})
        self.assertEqual(genotype_call([row]), 'ND')

    def test_conflicting_markers_and_primers_on_other_contig(self):
        g1, s1 = marker('genotype1_B1_marker', contig='c1')
        g2, s2 = marker('genotype2_G_marker', contig='c2')
        rows=verify_marker_rows([g1,g2], {'c1':s1,'c2':s2})
        self.assertEqual(genotype_call(rows), 'Ambiguous')
        g2, s2 = marker('genotype2_G_marker')
        verify_marker_rows([g2], {'c':'A'*len(s2),'other':s2})
        self.assertEqual(genotype_call([g2]), 'ND')

    def test_names_exact_species_and_cache_identity(self):
        for name in ('Mannheimia_haemolytica', ' MANNHEIMIA   HAEMOLYTICA ', 'Mannheimia haemolytica strain X1'):
            self.assertEqual(organism_token(name,'detect'),('Mannheimia_haemolytica',''))
            self.assertTrue(has_curated_mannheimia(name))
        for name in ('Mannheimia', 'Mannheimia glucosida', 'Mannheimia haemolytica complex', 'Mannheimia haemolytica / glucosida'):
            self.assertFalse(has_curated_mannheimia(name))
        self.assertNotEqual(conversion_identity(['Salmonella']),conversion_identity(['Salmonella','Mannheimia_haemolytica']))

    def test_compact_genotype_and_mlst_survive_tsv_without_marker_rows(self):
        a,seq=marker('genotype2_G_marker');verify_marker_rows([a],{'c':seq})
        rows=[a,dict(gene='adhesin_G',category='Adherence',status=mh.PARTIAL,database='mannheimia_vf/test')]
        typed=dict(sample='S',gene='MLST',category='Typing',result='ST1',source='PubMLST')
        merged=dict(vf=rows,amr=[],typing=[typed])
        displayed=report_panel_rows(merged)
        self.assertEqual({r['gene'] for r in displayed},{'MLST','Predicted genotype'})
        self.assertEqual(next(r['result'] for r in displayed if r['gene']=='Predicted genotype'),'G2')
        with TemporaryDirectory() as tmp:
            traits_report.write_sample_tsvs('S',merged,tmp)
            with (Path(tmp)/'S.typing.tsv').open() as handle:
                saved=list(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual(saved[0]['result'],'ST1')
            path=traits_report.write_consolidated_tsv({'S':merged},tmp,'matrix.tsv')
            text=Path(path).read_text()
            self.assertIn('ST1',text);self.assertIn('G2',text);self.assertNotIn('genotype2_G_marker',text)
            self.assertNotIn('adhesin_G', text)
            with (Path(tmp)/'S.vf.tsv').open() as handle:
                detailed = list(csv.DictReader(handle, delimiter='\t'))
            self.assertEqual(next(r['status'] for r in detailed if r['gene']=='adhesin_G'), mh.PARTIAL)
            _, grouped = traits_report._vf_rows_from_merged({'S': merged}, ['S'])
            self.assertFalse(any(r[0]=='adhesin_G' for group in grouped.values() for r in group))
            self.assertEqual(rows[1]['status'], mh.PARTIAL)

    def test_adhesin_display_filter_preserves_other_databases(self):
        legacy = dict(gene='adhesin_G', category='Adherence', database='vfdb', status=mh.FULL)
        for state in (mh.FULL, mh.PARTIAL, mh.ABSENT):
            curated = dict(legacy, database='mannheimia_vf/1.1.0', status=state)
            self.assertEqual(report_panel_rows(dict(vf=[curated, legacy])), [legacy])

    def test_unavailable_mlst_is_not_negative_or_old_sequence_type(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'S.fasta';p.write_text('>s\nACGT\n')
            with patch.object(traits_typing,'resolve_mlst',return_value={'status':'catalog_unavailable','scheme':None}):
                row=traits_typing.run_mannheimia_mlst('S',p,tmp,tmp,lambda x:None)
            self.assertEqual(row['result'],'Unavailable')

    def test_mlst_tool_failure_is_distinct_from_unassigned_profile(self):
        for tool_value, expected in [('NA', 'Unavailable'), ('Unknown', 'Unassigned'), ('ST1', 'ST1')]:
            with self.subTest(value=tool_value), TemporaryDirectory() as tmp:
                p = Path(tmp) / 'S.fasta'; p.write_text('>s\nACGT\n')
                def run(*args, **kwargs):
                    # A failed tool can leave a partial results file.
                    (Path(tmp) / 'raw/mlst/S/results.txt').write_text('partial output')
                    return tool_value
                with patch.object(traits_typing, 'resolve_mlst', return_value={'scheme':'test'}), \
                     patch.object(traits_typing, 'run_mlst', side_effect=run):
                    row = traits_typing.run_mannheimia_mlst('S', p, tmp, tmp, lambda x: None)
                self.assertEqual(row['result'], expected)


if __name__ == '__main__':unittest.main()
