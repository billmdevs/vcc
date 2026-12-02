"""Nonlinear effect calibration learned solely from public source screens."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json
import numpy as np
import lightgbm as lgb
from vcc26.backbone.library import TransferLibrary


class ResponseCalibratorLibrary:
    def __init__(self,base,model,*,residual=.5):
        root=Path(model);meta=json.loads((root/'metadata.json').read_text());self.corpora=meta['corpora'];self.base=base;self.residual=residual
        self.model=lgb.Booster(model_file=str(root/'model.txt'));self.stats=[];self.libraries=[]
        for source in self.corpora:
            self.stats.append(np.load(root/f'{source}.npz'))
            self.libraries.append(TransferLibrary([source],list(base.by_target),DATA_ROOT/'signatures'))
    def predict(self,target,genes,ctrl_cpm,**kwargs):
        shrink=kwargs.pop('shrink',.9)
        raw=self.base.predict(target,genes,ctrl_cpm,shrink=1.,require_significance=False,max_genes=0)
        total=np.zeros(len(genes));count=np.zeros(len(genes))
        for i,(library,s) in enumerate(zip(self.libraries,self.stats)):
            if target not in library.by_target:continue
            a=library.predict(target,s['genes'],np.full(len(s['genes']),100.),shrink=1.,require_significance=False,max_genes=0,cpm_gate=0.)
            clipped=np.clip(a,-3,3);norm=np.sqrt(np.mean(clipped**2))
            features=np.column_stack([clipped,abs(clipped),s['mean'],s['std'],np.full(len(a),norm),np.full(len(a),i)])
            predicted=self.model.predict(features,num_threads=2)
            idx=np.searchsorted(s['genes'],genes);valid=idx<len(s['genes']);valid[valid]&=s['genes'][idx[valid]]==genes[valid]
            total[valid]+=predicted[idx[valid]];count[valid]+=1
        valid=count>0;total[valid]/=count[valid]
        result=raw.copy();result[valid]=self.residual*raw[valid]+(1-self.residual)*total[valid]
        cis=np.flatnonzero(np.asarray(genes)==target)
        if len(cis):result[cis]=raw[cis]
        result[np.asarray(ctrl_cpm)<.5]=0
        return result*shrink
