"""Public batch-mixture confounding must not become a predicted perturbation."""
import importlib.util
from pathlib import Path
import json
import numpy as np
import polars as pl


def test_batch_matched_null_removes_mixture_bias_without_changing_gene_coverage(tmp_path, monkeypatch):
    script = Path(__file__).parents[1] / 'scripts/data/orion_matched_reference.py'
    spec = importlib.util.spec_from_file_location('matched_reference', script)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    monkeypatch.setattr(Path, 'home', classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(module, 'DATA_ROOT', tmp_path / 'data')  # the script reads signatures under the data root
    raw = tmp_path / 'raw'; (raw/'data').mkdir(parents=True); (raw/'metadata').mkdir()
    (raw/'metadata/gene_metadata.parquet').write_bytes(b'fixture metadata identity')
    monkeypatch.setattr(module, 'ORION', raw)
    monkeypatch.setattr(module, 'token_map', lambda: ({0:0,1:1}, np.array(['G1','G2'])))
    # Different GEM compositions; a biologically null target appears mainly in
    # the G1-rich batch, while controls are balanced over batches.
    for batch, expression, n_target in [(1,[80.,20.],18),(2,[20.,80.],2)]:
        name = f'HCT116_Batch{batch}'
        labels = ['non-targeting']*10 + ['T']*n_target
        frame = pl.DataFrame({'gene_token_id':[[0,1]]*len(labels),
            'gene_expression':[expression]*len(labels), 'gene_target':labels,
            'sample':[name]*len(labels)})
        frame.write_parquet(raw/'data'/f'{name}.parquet')
    signatures = tmp_path/'data/signatures'; signatures.mkdir(parents=True)
    pl.DataFrame({'gene':['G1']}).write_parquet(signatures/'xatlas_hct116.de.parquet')
    target_file=tmp_path/'targets.json'; target_file.write_text(json.dumps(['T']))
    root = module.build(target_file, tmp_path/'work')
    matched=pl.read_parquet(root/'matched.de.parquet')
    global_effect=pl.read_parquet(root/'global.de.parquet')
    assert matched['gene'].to_list()==['G1']
    np.testing.assert_allclose(matched['log2_fold_change'], [0.], atol=1e-6)
    np.testing.assert_allclose(global_effect['log2_fold_change'], [np.log2(.74/.5)], rtol=1e-6)
    assert matched['p_adj'].is_nan().all() and not matched['sig'].any()
    # A completed extraction is reusable without interpreting a stale filename.
    assert module.build(target_file, tmp_path/'work') == root
