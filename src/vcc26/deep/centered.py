"""Remove a source-estimated generic offset while retaining target differences."""
from pathlib import Path
import json
import numpy as np


class CenteredLibrary:
    def __init__(self,base,model,*,strength=1.):
        self.base=base;self.strength=strength;root=Path(model)
        self.corpora=json.loads((root/'metadata.json').read_text())['corpora']
        a=np.load(root/'model.npz');self.genes=a['genes'];self.mean=a['mean']
    def predict(self,target,genes,ctrl_cpm,**kwargs):
        shrink=kwargs.pop('shrink',.9)
        raw=self.base.predict(target,genes,ctrl_cpm,shrink=1.,require_significance=False,max_genes=0)
        idx=np.searchsorted(self.genes,genes);valid=idx<len(self.genes)
        valid[valid]&=self.genes[idx[valid]]==genes[valid]
        valid&=np.asarray(ctrl_cpm)>=.5
        valid&=np.asarray(genes)!=target
        raw[valid]-=self.strength*self.mean[idx[valid]]
        return shrink*raw
