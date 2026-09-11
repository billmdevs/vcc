"""Established signature transfer augmented by public donor-adjusted T-cell effects."""
from pathlib import Path
import numpy as np
from vcc26 import challenge
from vcc26.backbone.library import TransferLibrary

DATA=Path.home()/'vcc-data'
class HybridPredictor:
    def __init__(self,config,held_out=None):
        self.config=config;self.held_out=held_out
        if held_out and held_out.lower().startswith('tcell') and config.get('mix',0)>0:
            raise ValueError('T-cell source cannot predict a held-out T-cell condition')
        self.references=[]
        for condition in config.get('conditions',['Rest','Stim8hr','Stim48hr']):
            with np.load(DATA/f'campaign/20260911/tcell_de/{condition}.npz') as f:
                self.references.append({k:f[k] for k in f.files})
        self.genes=challenge.axis();self.index={g:i for i,g in enumerate(self.genes)}

    def predict(self,targets,target_p):
        base=np.zeros((len(targets),len(self.genes)));base_measured=np.zeros_like(base,dtype=bool)
        library=TransferLibrary(self.config.get('corpora',['replogle_k562_gwps','xatlas_hct116']),targets,DATA/'signatures',held_out=self.held_out)
        for i,t in enumerate(targets):
            frame=library.by_target.get(t)
            if frame is None:continue
            for g,effect in zip(frame['gene'],frame['lfc']):
                j=self.index.get(g)
                if j is not None:base[i,j]=effect;base_measured[i,j]=True
        sums=np.zeros_like(base);weight=np.zeros_like(base);variance=np.zeros_like(base);squares=np.zeros_like(base)
        for ref in self.references:
            rows={t:i for i,t in enumerate(ref['targets'])};cols=np.array([self.index.get(g,-1) for g in ref['genes']]);validcols=cols>=0
            for i,t in enumerate(targets):
                if t not in rows:continue
                r=rows[t];lfc=ref['lfc'][r];se=ref['se'][r]
                valid=validcols & np.isfinite(lfc) & np.isfinite(se) & (se>0)
                effect=lfc[valid].astype(float)
                # Optional continuous uncertainty moderation, with a heavy-tailed floor.
                strength=self.config.get('se_moderation',0.)
                if strength:
                    reliability=np.maximum(0.,1-se[valid]**2/np.maximum(effect**2,1e-12))
                    effect*=1-strength+strength*reliability
                sums[i,cols[valid]]+=effect;weight[i,cols[valid]]+=1
                variance[i,cols[valid]]+=se[valid].astype(float)**2
                squares[i,cols[valid]]+=effect**2
        tc=sums/np.maximum(weight,1);mix=self.config.get('mix',.5)
        wb=(1-mix)*base_measured;wt=mix*(weight>0)
        if self.config.get('confidence_weighted',False):
            # Conditions share donors: do not divide sampling variance by their count.
            uncertainty=variance/np.maximum(weight,1)+np.maximum(squares/np.maximum(weight,1)-tc**2,0)
            reliability=tc**2/(tc**2+uncertainty+self.config.get('context_sd',.1)**2)
            wt=wt*reliability
        combined=(wb*base+wt*tc)/np.maximum(wb+wt,1e-15)
        # Missing reference measurements are not zero effects. An explicit prior
        # can nevertheless attenuate effects supported only by the new context;
        # unlike changing its averaging weight, this survives normalization.
        unique_scale=float(self.config.get('unique_tcell_scale',1.0))
        if not 0 <= unique_scale <= 1:
            raise ValueError('unique_tcell_scale must be between zero and one')
        combined[(~base_measured)&(weight>0)]*=unique_scale
        if self.config.get('neighbor_scale',0):
            from vcc26.transfer import tss_table,neighbor_lfc
            # Distance-bin parameters are learned only from public source signatures.
            from vcc26.transfer import neighbor_bins
            tss=tss_table();bins=neighbor_bins(self.config.get('corpora',['replogle_k562_gwps','xatlas_hct116']),tss)
            prior=neighbor_lfc(targets,self.genes,tss,bins,window=self.config.get('neighbor_window',2000))
            alpha=self.config['neighbor_scale'];mask=prior!=0
            combined[mask]=(1-alpha)*combined[mask]+alpha*prior[mask]
        combined[:,target_p*1e6<.5]=0
        return np.clip(combined*self.config.get('scale',.9),-8,8)
