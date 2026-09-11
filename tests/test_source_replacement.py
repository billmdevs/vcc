import numpy as np
import polars as pl
import pytest
from vcc26.backbone.replacement import SourceReplacementLibrary


def write_source(path, targets, values):
    pl.DataFrame({'target':targets,'gene':['G']*len(targets),'log2_fold_change':values,
                  'sig':[False]*len(targets)}).write_parquet(path)


def test_targeted_replacement_preserves_unmeasured_targets_and_measured_zeros(tmp_path):
    write_source(tmp_path/'replogle_k562_gwps.de.parquet',['T','U'],[1.,1.])
    write_source(tmp_path/'xatlas_hct116.de.parquet',['T','U'],[3.,3.])
    write_source(tmp_path/'xatlas_hct116_matched.de.parquet',['T'],[0.])
    m=SourceReplacementLibrary(['replogle_k562_gwps','xatlas_hct116'],['T','U'],tmp_path,
        source='xatlas_hct116',replacement='xatlas_hct116_matched',held_out='H1',
        corpus_weights={'xatlas_hct116':2.})
    options={'shrink':1.,'require_significance':False,'max_genes':0}
    np.testing.assert_allclose(m.predict('T',np.array(['G']),np.array([100.]),**options),[1/3])
    np.testing.assert_allclose(m.predict('U',np.array(['G']),np.array([100.]),**options),[7/3])
    with pytest.raises(ValueError,match='Held-out context'):
        SourceReplacementLibrary(['replogle_k562_gwps','xatlas_hct116'],['T'],tmp_path,
            source='xatlas_hct116',replacement='xatlas_hct116_matched',held_out='HCT116')
    with pytest.raises(ValueError,match='same registered biological context'):
        SourceReplacementLibrary(['replogle_k562_gwps'],['T'],tmp_path,
            source='replogle_k562_gwps',replacement='xatlas_hct116_matched')
