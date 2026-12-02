"""Apply public-screen supervised translators as a denoised response expert."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json
import numpy as np
from vcc26.backbone.library import TransferLibrary


class CrossScreenLibrary:
    def __init__(self,base,model,*,residual=.5):
        self.base=base;self.root=Path(model);meta=json.loads((self.root/'metadata.json').read_text())
        self.corpora=meta['corpora'];self.residual=residual;self.models=[];self.libraries={}
        for source,report in meta['reports'].items():
            dest=report['destination'];model=np.load(self.root/f'{source}_to_{dest}.npz')
            self.models.append((source,model))
            self.libraries[source]=TransferLibrary([source],list(base.by_target),DATA_ROOT/'signatures')
        self.cache={}

    def predict(self,target,genes,ctrl_cpm,**kwargs):
        shrink=kwargs.pop('shrink',.9)
        raw=self.base.predict(target,genes,ctrl_cpm,shrink=1.,require_significance=False,max_genes=0)
        predictions=np.zeros(len(genes));counts=np.zeros(len(genes))
        for source,m in self.models:
            library=self.libraries[source]
            if target not in library.by_target:continue
            x=library.predict(target,m['input_genes'],np.full(len(m['input_genes']),100.),shrink=1.,require_significance=False,max_genes=0,cpm_gate=0.)
            x-=m['xmean'];j=np.searchsorted(m['input_genes'],target)
            if j<len(x) and m['input_genes'][j]==target:x[j]=0
            x=np.clip(x,-3,3)
            y=((x@m['basis'])/m['scale'])@m['weights']+m['ymean']
            idx=np.searchsorted(m['output_genes'],genes);valid=idx<len(m['output_genes'])
            valid[valid]&=m['output_genes'][idx[valid]]==genes[valid]
            predictions[valid]+=y[idx[valid]];counts[valid]+=1
        valid=counts>0;predictions[valid]/=counts[valid]
        result=raw.copy();result[valid]=self.residual*raw[valid]+(1-self.residual)*predictions[valid]
        cis=np.flatnonzero(np.asarray(genes)==target)
        if len(cis):result[cis]=raw[cis]
        result[np.asarray(ctrl_cpm)<.5]=0
        return shrink*result
