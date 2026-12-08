from bactipipe.scripts.qc_plan import insufficient_assembly_input


def test_sparse_input_explanation():
    reason = insufficient_assembly_input('Trimmed Reads: 7\nTrimmed Total Bases: 51,195\n', 2123709, 50)
    assert '7 reads / 51,195' in reason
    assert '106,185,450' in reason
    assert 'assembled-genome depth is unavailable' in reason


def test_missing_unknown_or_sufficient_not_reclassified():
    for text, size, depth in [('Trimmed Total Bases: 200', None, 50),
                              ('', 200, 50), ('Trimmed Total Bases: 10,000', 200, 50),
                              ('Trimmed Total Bases: nan', 200, 50)]:
        assert insufficient_assembly_input(text, size, depth) is None
