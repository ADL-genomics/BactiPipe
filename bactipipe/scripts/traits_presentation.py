"""Compact report rows; detailed gene calls remain unchanged."""
from bactipipe.scripts.traits_mannheimia import capsule_call
from bactipipe.scripts.mannheimia_genotype import MARKERS, genotype_call


CAPSULE_GENES = {"nmaA", "nmaB", "wbrA", "wbrB", "wza", "wzf", "wzm", "wzt"}
PDF_STATUS_MARKS = {"Present-full-length": "F", "Present-partial": "P", "Absent": "-"}
MANNHEIMIA_DETAIL_ONLY_GENES = frozenset({'adhesin_G'})


def summary_vf_rows(rows):
    """Summarize curated Mannheimia calls without changing detailed evidence."""
    kept, capsule, markers = [], [], []
    for row in rows:
        gene = row.get("gene", "")
        if (row.get('database', '').startswith('mannheimia_vf/')
                and gene in MANNHEIMIA_DETAIL_ONLY_GENES):
            continue
        if row.get('database', '').startswith('mannheimia_vf/') and gene in MARKERS:
            markers.append(row)
        elif (row.get("database", "").startswith("mannheimia_vf/")
                and (gene.startswith("capsule_") or gene in CAPSULE_GENES)):
            capsule.append(row)
        else:
            kept.append(row)
    if any(r['gene'] == 'genotype2_G_marker' for r in markers):
        metadata = {k: markers[0][k] for k in ('sample', 'cohort_id', 'organism', 'source', 'database', 'tool') if k in markers[0]}
        kept.append(dict(metadata, gene='Predicted genotype', category='Typing',
                         result=genotype_call(markers), note='G1/G2 marker regions'))
    if not capsule:
        return kept
    # Per-sample TSV readers supply strings; the caller's JSON uses numbers.
    evidence = [{**row, "identity": float(row.get("identity") or 0),
                 "coverage": float(row.get("coverage") or 0)} for row in capsule]
    call = capsule_call(evidence)
    types = call["types"]
    value = types[0].replace("_", "/") if len(types) == 1 else "Ambiguous" if types else "ND"
    metadata = {key: capsule[0][key] for key in ("sample", "cohort_id", "organism", "source", "database", "tool")
                if key in capsule[0]}
    kept.append({**metadata, "gene": "Predicted capsule type", "category": "Capsule", "result": value,
                 "note": "Marker-supported genotype"})
    return kept


def report_panel_rows(merged):
    rows = list(merged.get('typing') or []) + summary_vf_rows(merged.get('vf') or [])
    if any(r.get('database', '').startswith('mannheimia_vf/') and r.get('gene') == 'Predicted genotype' for r in rows):
        order = ['MLST', 'Predicted capsule type', 'Predicted genotype', 'lktA', 'lktB', 'lktC', 'lktD', 'iga1']
        rows.sort(key=lambda r: order.index(r['gene']) if r.get('gene') in order else len(order))
    return rows
