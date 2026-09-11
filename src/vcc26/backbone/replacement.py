"""Replace one source only where a targeted re-extraction measured that target."""
from pathlib import Path
import polars as pl
from vcc26.backbone.library import CONTEXTS, TransferLibrary, assert_held_out


class SourceReplacementLibrary:
    def __init__(self, corpora, targets, sig_dir, *, source, replacement,
                 held_out=None, corpus_weights=None):
        if source not in CONTEXTS or replacement not in CONTEXTS or source not in corpora or CONTEXTS[source] != CONTEXTS[replacement]:
            raise ValueError('A replacement must refer to the same registered biological context')
        if held_out:
            assert_held_out([*corpora,replacement],held_out)
        weights=corpus_weights or {}
        self.base=TransferLibrary(corpora,targets,sig_dir,held_out=held_out,corpus_weights=weights)
        alternate=[replacement if c==source else c for c in corpora]
        updated_weights={replacement if c==source else c:w for c,w in weights.items()}
        self.updated=TransferLibrary(alternate,targets,sig_dir,held_out=held_out,corpus_weights=updated_weights)
        measured=(pl.scan_parquet(Path(sig_dir)/f'{replacement}.de.parquet')
                  .filter(pl.col('target').is_in(targets)&pl.col('log2_fold_change').is_finite())
                  .select('target').unique().collect()['target'].to_list())
        self.measured=set(measured)
        self.by_target={**self.base.by_target,**self.updated.by_target}

    def predict(self,target,genes,ctrl_cpm,**kwargs):
        library=self.updated if target in self.measured else self.base
        return library.predict(target,genes,ctrl_cpm,**kwargs)
