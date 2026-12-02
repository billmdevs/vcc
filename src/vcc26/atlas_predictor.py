"""One prediction path for atlas validation and challenge submissions."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import numpy as np
from vcc26 import challenge
from vcc26.atlas import Screen
from vcc26.spectral import SpectralModel,inverse_effect,masked_mean
from vcc26.transfer import source_lfc

ROOT=DATA_ROOT/'campaign/20260911/spectral'

def context_group(name):
    name=name.lower()
    if name.startswith('tcell'):return 'tcell'
    for key in ['hct116','hek293t','k562','rpe1','jurkat','hepg2','h1']:
        if key in name:return key
    return name

class AtlasPredictor:
    def __init__(self, config, held_out=None):
        self.config=dict(config);self.screens={};self.models={}
        self.genes=challenge.axis();self.index=np.arange(len(self.genes))
        for source in config['sources']:
            if held_out and context_group(source)==context_group(held_out):
                raise ValueError(f'Source {source} leaks held-out context {held_out}')
            self.screens[source]=Screen.load(source)
            with np.load(ROOT/(source+'.npz')) as f:
                self.models[source]=SpectralModel(f['basis'],f['reliability'],f['training_targets'].tolist())

    def predict(self, targets, target_p):
        method=self.config.get('method','raw_lfc');xs=[];present=[];measured=[]
        for name,screen in self.screens.items():
            lfc,ok=source_lfc(screen,targets,self.index,min_cells=50)
            if method!='raw_lfc':
                effects=np.zeros_like(lfc);rows=np.flatnonzero(ok)
                effects[rows]=screen.effects([targets[i] for i in rows],self.index)[0]
                rank=self.config.get('rank',64)
                den=self.models[name].predict(effects,rank=rank)
                if method=='delta':lfc=den
                else:
                    reconstructed=inverse_effect(screen.control_proportions(self.index),den)
                    residual=self.config.get('residual',0.)
                    lfc=(1-residual)*reconstructed+residual*lfc
            reliable = screen.measured & (screen.control_proportions(self.index) > self.config.get('source_min_cpm', 5.0) / 1e6)
            lfc[:, ~reliable] = 0.0
            xs.append(lfc);present.append(ok);measured.append(reliable)
        combined=masked_mean(xs,present,measured,self.config.get('weights'))
        if method=='delta':combined=inverse_effect(target_p,combined)
        return np.clip(combined*self.config.get('scale',1.),-8,8)
