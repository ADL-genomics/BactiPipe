"""Shared species vocabulary, independent of tool/database option names.

Abbreviations are registered explicitly, never expanded by guessing a genus.
Legacy relate presets remain command-specific aliases, not taxonomy assertions
for genus-only detect requests.
"""
from dataclasses import dataclass
import re

from .organism_names import expected_organism_name


@dataclass(frozen=True)
class Organism:
    name: str
    short: str
    relate: str = ''


# Exact identities shared by both commands. Tool availability is resolved later.
ORGANISMS = tuple(Organism(*row) for row in (
    ('Acinetobacter_baumannii', 'A_baumannii', 'abaumannii'),
    ('Bacillus_subtilis', 'B_subtilis'),
    ('Bordetella_pertussis', 'B_pertussis'),
    ('Burkholderia_cepacia', 'B_cepacia'),
    ('Burkholderia_mallei', 'B_mallei'),
    ('Burkholderia_pseudomallei', 'B_pseudomallei'),
    ('Campylobacter_coli', 'C_coli'),
    ('Campylobacter_fetus', 'C_fetus', 'cfetus'),
    ('Campylobacter_jejuni', 'C_jejuni', 'cjejuni'),
    ('Citrobacter_freundii', 'C_freundii'),
    ('Clostridioides_difficile', 'C_difficile'),
    ('Clostridium_perfringens', 'C_perfringens', 'clostridium'),
    ('Corynebacterium_diphtheriae', 'C_diphtheriae'),
    ('Enterobacter_asburiae', 'E_asburiae'),
    ('Enterobacter_cloacae', 'E_cloacae'),
    ('Enterococcus_cecorum', 'E_cecorum'),
    ('Enterococcus_faecalis', 'E_faecalis'),
    ('Enterococcus_faecium', 'E_faecium'),
    ('Enterococcus_lactis', 'E_lactis'),
    ('Escherichia_coli', 'E_coli', 'ecoli'),
    ('Haemophilus_influenzae', 'H_influenzae'),
    ('Klebsiella_oxytoca', 'K_oxytoca'),
    ('Klebsiella_pneumoniae', 'K_pneumoniae', 'klebsiella'),
    ('Klebsiella_quasipneumoniae', 'K_quasipneumoniae'),
    ('Klebsiella_variicola', 'K_variicola'),
    ('Listeria_monocytogenes', 'L_monocytogenes', 'listeria'),
    ('Mannheimia_haemolytica', 'M_haemolytica'),
    ('Neisseria_gonorrhoeae', 'N_gonorrhoeae'),
    ('Neisseria_meningitidis', 'N_meningitidis'),
    ('Ornithobacterium_rhinotracheale', 'O_rhinotracheale', 'orhinotracheale'),
    ('Pasteurella_multocida', 'P_multocida', 'pmultocida'),
    ('Pseudomonas_aeruginosa', 'P_aeruginosa'),
    ('Salmonella_enterica', 'S_enterica', 'salmonella'),
    ('Serratia_marcescens', 'S_marcescens'),
    ('Staphylococcus_aureus', 'S_aureus', 'saureus'),
    ('Staphylococcus_capitis', 'S_capitis'),
    ('Staphylococcus_epidermidis', 'S_epidermidis', 'sepidermidis'),
    ('Staphylococcus_pseudintermedius', 'S_pseudintermedius', 'spseudintermedius'),
    ('Streptococcus_agalactiae', 'S_agalactiae'),
    ('Streptococcus_equi_subsp._equi', 'S_equi_subsp_equi'),
    ('Streptococcus_equi_subsp._zooepidemicus', 'S_equi_subsp_zooepidemicus', 'szooepidemicus'),
    ('Streptococcus_pneumoniae', 'S_pneumoniae'),
    ('Streptococcus_pyogenes', 'S_pyogenes'),
    ('Vibrio_cholerae', 'V_cholerae'),
    ('Vibrio_parahaemolyticus', 'V_parahaemolyticus'),
    ('Vibrio_vulnificus', 'V_vulnificus'),
))

# Reviewed snapshot used only for stable primary-sheet conversion, not menus or
# execution. Execution still probes the installed AMRFinder supported options.
DETECT_OPTIONS = (
    'Acinetobacter_baumannii', 'Bordetella_pertussis', 'Burkholderia_cepacia',
    'Burkholderia_mallei', 'Burkholderia_pseudomallei', 'Campylobacter',
    'Citrobacter_freundii', 'Clostridioides_difficile', 'Corynebacterium_diphtheriae',
    'Enterobacter_asburiae', 'Enterobacter_cloacae', 'Enterococcus_faecalis',
    'Enterococcus_faecium', 'Escherichia', 'Haemophilus_influenzae',
    'Klebsiella_oxytoca', 'Klebsiella_pneumoniae', 'Listeria', 'Mannheimia_haemolytica',
    'Neisseria_gonorrhoeae', 'Neisseria_meningitidis', 'Pseudomonas_aeruginosa',
    'Salmonella', 'Serratia_marcescens', 'Staphylococcus_aureus',
    'Staphylococcus_pseudintermedius', 'Streptococcus_agalactiae',
    'Streptococcus_pneumoniae', 'Streptococcus_pyogenes', 'Vibrio_cholerae',
    'Vibrio_parahaemolyticus', 'Vibrio_vulnificus',
)


def name_key(value):
    return ' '.join(str(value or '').replace('_', ' ').replace('.', '').split()).casefold()


_NAMES = {}
_RELATE = {}
for _entry in ORGANISMS:
    for _alias in (_entry.name, _entry.short):
        _key = name_key(_alias)
        if _key in _NAMES and _NAMES[_key] != _entry:
            raise ValueError(f'Ambiguous organism alias: {_alias}')
        _NAMES[_key] = _entry
    if _entry.relate:
        _RELATE[name_key(_entry.relate)] = _entry


def canonical_name(value, command=''):
    """Keep an exact species or an explicitly unspecified genus, never guess."""
    text = ' '.join(str(value or '').replace('_', ' ').split())
    entry = _NAMES.get(name_key(text))
    if entry is None and command == 'relate':
        entry = _RELATE.get(name_key(text))
    if entry:
        return entry.name
    normalized = expected_organism_name(text)
    entry = _NAMES.get(name_key(normalized))
    if entry:
        return entry.name
    # Arbitrary full species remain available to the installed MLST catalogue.
    # Do not strip uncertain qualifiers or manufacture a species from a genus.
    return normalized[:1].upper() + normalized[1:].replace(' ', '_')


def display_name(value, command=''):
    return canonical_name(value, command).replace('_', ' ')


def worksheet_names():
    return tuple(entry.short for entry in sorted(ORGANISMS, key=lambda entry: entry.name.casefold()))


def relate_token(value):
    canonical = canonical_name(value, 'relate')
    entry = _NAMES.get(name_key(canonical))
    return entry.relate if entry and entry.relate else canonical.replace('_', ' ')


def detect_tool_name(value):
    canonical = canonical_name(value, 'detect')
    # Reviewed tool group identifiers, not identities to show to users.
    return {'Escherichia_coli': 'Escherichia',
            'Listeria_monocytogenes': 'Listeria',
            'Salmonella_enterica': 'Salmonella'}.get(canonical, canonical)


def resolve_manifest_name(value, command):
    """Canonicalize new short worksheet values without rewriting old contracts.

    Existing full names/presets retain their input spelling in the signature.
    Execution and display always resolve through canonical_name.
    """
    entry = _NAMES.get(name_key(value))
    if entry and name_key(value) == name_key(entry.short):
        return entry.relate if command == 'relate' and entry.relate else entry.name
    return str(value).strip()


def is_unregistered_abbreviation(value):
    text = ' '.join(str(value or '').replace('_', ' ').split())
    return bool(re.match(r'^[A-Za-z]\.?(?:\s|$)', text)) and name_key(text) not in _NAMES


def equivalent_detection_profiles(left, right):
    """Conservative compatibility check for primary-sheet label refinements."""
    from .scripts.traits_organisms import amrfinder_organism, virulence_databases, has_curated_mannheimia
    def profile(value):
        return (amrfinder_organism(value, DETECT_OPTIONS), virulence_databases(value),
                has_curated_mannheimia(value), detect_tool_name(value) == 'Escherichia')
    a, b = canonical_name(left), canonical_name(right)
    # Only refine within the same genus; never make arbitrary equal-tool species
    # interchangeable or turn an unspecified organism into a named one.
    if a.split('_')[0] != b.split('_')[0]:
        return False
    return profile(left) == profile(right)
