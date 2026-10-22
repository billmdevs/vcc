"""LG1 (10-22): the shared-response plan for unmatched lines; the shipped rule must be unchanged by default."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import final_pipeline as fp  # noqa: E402

MODELS = """ModelID,StrippedCellLineName,OncotreeLineage,OncotreePrimaryDisease,SampleCollectionSite
ACH-1,MOLM13,Myeloid,Acute Myeloid Leukemia,haematopoietic_and_lymphoid_tissue
ACH-2,U87MG,CNS/Brain,Diffuse Glioma,central_nervous_system
ACH-3,ABMT0009,,Non-Cancerous,cartilaginous endplate
ACH-4,HT29,Bowel,Colorectal Adenocarcinoma,large_intestine
ACH-5,K562,Myeloid,Myeloproliferative Neoplasms,pleural_effusion
ACH-6,ODDBLOOD,,Non-Cancerous,haematopoietic_and_lymphoid_tissue
"""


@pytest.fixture
def record(tmp_path, monkeypatch):
    path = tmp_path / 'Model.csv'
    path.write_text(MODELS)
    monkeypatch.setattr(fp, 'DEPMAP_MODELS', path)
    lines = {'D': ('MOLM13', 'ACH-1', 0.91), 'E': ('U87MG', 'ACH-2', 0.87), 'F': ('ABMT0009', 'ACH-3', 0.81),
             'B': ('HT29', 'ACH-4', 0.88), 'A': ('K562', 'ACH-5', 0.89), 'G': ('ODDBLOOD', 'ACH-6', 0.85),
             'X': ('U87MG', 'ACH-2', 0.50)}
    return {'identify': {c: {'depmap_top': {'line': n, 'model': m, 'r': r}} for c, (n, m, r) in lines.items()},
            'args': {'depmap_min_r': 0.8}, 'matches': {}}


def plan(record, unmatched):
    text, why = fp.shared_response_plan(record, list('DEFBAGX'), 0.5, 0.4, unmatched)
    return dict(item.split(':', 1) for item in text.split(',')), why


def test_default_is_the_shipped_rule(record):
    p, _ = plan(record, '')
    assert p == {'D': 'none:0.0', 'E': 'none:0.0', 'F': 'none:0.0', 'B': 'epithelial:0.4', 'A': 'family=K562:0.5',
                 'G': 'none:0.0', 'X': 'none:0.0'}


def test_both(record):
    p, why = plan(record, 'both')
    assert p['D'] == f'{fp.BLOOD_GENERIC}:0.4'
    assert p['E'] == 'epithelial:0.4'
    assert p['F'] == 'epithelial:0.4'           # no DepMap lineage, not a blood site -> adherent rule
    assert p['G'] == f'{fp.BLOOD_GENERIC}:0.4'  # no lineage but a haematopoietic site -> blood
    assert p['B'] == 'epithelial:0.4' and p['A'] == 'family=K562:0.5'   # matched / carcinoma rules unchanged
    assert p['X'] == 'none:0.0'                 # identity below depmap_min_r -> blind default
    assert 'LG1' in why['D']['reason']


def test_halves(record):
    pa, _ = plan(record, 'adherent')
    pb, _ = plan(record, 'blood')
    assert pa['D'] == 'none:0.0' and pa['E'] == 'epithelial:0.4' and pa['F'] == 'epithelial:0.4'
    assert pb['D'] == f'{fp.BLOOD_GENERIC}:0.4' and pb['E'] == 'none:0.0' and pb['F'] == 'none:0.0'


def test_unknown_option(record):
    with pytest.raises(ValueError):
        plan(record, 'everything')
