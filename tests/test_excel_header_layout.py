import io
import unittest

from openpyxl import Workbook
from bactipipe.scripts.utils import excel_reader


class ExcelHeaderLayoutTests(unittest.TestCase):
    def parse(self, header_rows, *, reorder=False):
        workbook = Workbook()
        sheet = workbook.active
        sheet['A1'] = 'Run metadata'
        rows = header_rows + [
            ['A01', 'Lambda', 'Lambda', 'Lambda', '--', 'A01'],
            ['A02', 'S02', 'Bovine', 'Unknown', '--', 'A02'],
            [None] * 6,
            ['A03', 'Footer', '', 'Reagent', '', 'A03'],
        ]
        for i, row in enumerate(rows, 10):
            if reorder:
                row = [row[j] for j in [5, 3, 2, 1, 0, 4]]
            for j, value in enumerate(row, 2):
                sheet.cell(i, j, value)
        stream = io.BytesIO()
        workbook.save(stream)
        stream.seek(0)
        return excel_reader(stream, platform='illumina')

    def test_single_row_preserves_first_sample_for_both_names_and_column_orders(self):
        for index in ['Index Well', 'UD Set A Index Well']:
            for reorder in [False, True]:
                with self.subTest(index=index, reorder=reorder):
                    rows = self.parse([['Well', 'Accession \nNumber', 'Host and Source',
                                        'Bacteria Species', 'gDNA Prep ID', index]], reorder=reorder)
                    self.assertEqual(rows, ['Lambda\tLambda', 'S02\tUnknown'])

    def test_two_row_legacy_header_and_blank_second_row(self):
        top = ['Well', 'Accession Number', 'Host and Source', 'Bacteria Species',
               'gDNA Prep ID', 'UD Set A Index Well']
        for headers in [[top, [None]*6],
                        [[None, top[1], None, top[3], None, top[5]],
                         [top[0], None, top[2], None, top[4], None]]]:
            with self.subTest(headers=headers):
                self.assertEqual(self.parse(headers), ['Lambda\tLambda', 'S02\tUnknown'])

    def test_required_header_is_still_required(self):
        with self.assertRaisesRegex(ValueError, 'Could not locate the header block'):
            self.parse([['Well', 'Accession Number', 'Host and Source',
                         'Bacteria Species', 'gDNA Prep ID', 'Not an index header']])


if __name__ == '__main__':
    unittest.main()
