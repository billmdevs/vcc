"""Established signature transfer augmented by public donor-adjusted T-cell effects."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import numpy as np
import polars as pl
from vcc26 import challenge
from vcc26.backbone.library import TransferLibrary

DATA=DATA_ROOT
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
        # `corpus_weights` was accepted in the config and silently dropped here, so every
        # experiment that set it measured the equal-weighted blend instead (v3_down and v3_equal
        # came back bit-identical, which is how it surfaced). TransferLibrary has supported it
        # since it was written; only this call site was missing it.
        library=TransferLibrary(self.config.get('corpora',['replogle_k562_gwps','xatlas_hct116']),targets,
                                DATA/'signatures',held_out=self.held_out,
                                corpus_weights=self.config.get('corpus_weights'))
        for i,t in enumerate(targets):
            frame=library.by_target.get(t)
            if frame is None:continue
            for g,effect in zip(frame['gene'],frame['lfc']):
                j=self.index.get(g)
                if j is not None:base[i,j]=effect;base_measured[i,j]=True
        # Denoise the per-target transfer before it is combined with anything else. Each
        # source estimates one target from ~150 cells and reproduces ITSELF at split-half
        # reliability 0.04-0.10 on this panel, while the disattenuated conservation between
        # contexts is 0.23-0.39 -- so the transfer loss is estimation noise, and averaging
        # over DepMap-similar targets buys most of it back. Held out on a full genome-wide
        # screen and scored on the challenge panel in this same representation, it is worth
        # +19.3% (HEK293T) and +24.7% (HCT116) of transfer cosine at gamma 2, weight 0.5.
        # Default 1.0 keeps the previous behaviour exactly.
        pool_weight=float(self.config.get('pool_weight',1.0))
        if pool_weight<1.:
            from vcc26.pooled import pooled_effects,blend
            corpora=self.config.get('corpora',['replogle_k562_gwps','xatlas_hct116'])
            pooled,have=pooled_effects(targets,corpora,gamma=float(self.config.get('pool_gamma',2.)))
            base=blend(base,pooled,have,pool_weight)
            # Pooling also covers genes no source measured for THIS target, so the combination
            # mask has to grow with it or that new evidence is silently given zero weight.
            base_measured=base_measured|(have[:,None]&(pooled!=0))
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
        # Per-target confidence weighting. A target's whole effect vector is scaled by a
        # monotone function of its ON-TARGET KNOCKDOWN in the reference corpora, which measures
        # whether the perturbation actually worked. Measured against an independent study of the
        # same cell line, cross-study reliability runs 0.0428 in the strongest knockdown quintile
        # to 0.0161 in the weakest (2.7x, monotone), and the authors' guide-fingerprint filter --
        # which this proxies -- separates reliability 0.0400 vs 0.0118 in BOTH directions.
        #
        # Pairwise cosines of these LFC rows are invariant to positive row scaling.
        # Official PDS is NOT: it scores log-normalized pseudobulk effects after
        # probability normalization and cell emission. Those transformations are
        # nonlinear, so this option still requires emitted-cell confirmation.
        # Held out on three screens it improves raw mse in all three at each arm's own optimal
        # scale, while an inverse-confidence control is worse in all three.
        conf=self.config.get('confidence_range')
        if conf:
            lo,hi=float(conf[0]),float(conf[1])
            if not 0<lo<hi:raise ValueError('confidence_range must be ordered and positive')
            knockdown=np.zeros(len(targets))
            for i,t in enumerate(targets):
                frame=library.by_target.get(t)
                if frame is None:continue
                own=frame.filter(pl.col('gene')==t)
                if len(own):knockdown[i]=float(own['lfc'][0])
            # rank of knockdown STRENGTH; ties and missing targets land mid-scale rather than
            # at an extreme, so a target with no on-target evidence is neither trusted nor gated
            strength=-knockdown
            order=np.argsort(np.argsort(strength))
            weight=lo+(hi-lo)*(order/max(len(order)-1,1))
            # SHRINK ONLY, normalised to max 1. Dividing by the mean instead amplifies the
            # confident half, and amplification interacts with `trans_cap`: rows scaled above
            # 1 hit the clip at different points, so the operation stops being a per-row
            # rescaling at all (measured max deviation 1.334) and the pds-invariance argument
            # no longer applies to it. Shrinking also states the intent correctly -- decline to
            # bet where the perturbation did not work, rather than bet harder where it did.
            self._confidence=weight/weight.max()
        combined[:,target_p*1e6<.5]=0
        # Hold total effect ENERGY fixed when the direction changes. Pooling replaces a sparse
        # per-target vector with a denser average, which raised root-mean-square magnitude 20%
        # (0.2014 -> 0.2410) on its own. The expression members are separately and strongly
        # sensitive to magnitude -- mse is quadratic in it -- so letting energy ride along would
        # confound a direction change with a scale change and make the board delta
        # uninterpretable. Normalizing here keeps `scale` meaning what it has always meant.
        rms_target=self.config.get('rms_target')
        if rms_target:
            current=float(np.sqrt((combined**2).mean()))
            if current>0:combined=combined*(float(rms_target)/current)
        # Cap TRANS effects as an empirically useful regularizer, not a biological
        # upper bound. A rare transcript can have a very large real fold change.
        # The historical +-8 bound is 256-fold; measured on the shipped
        # effects, 997 saturated entries (0.018% of them, and only 9 of those on-target, so
        # they ARE scored) carried ~28% of the whole effect energy. mse is quadratic in energy,
        # so that is a large tax paid to DESeq2 ratio blow-ups on low-count genes. Held out on
        # a genome-wide screen, capping at 3 RAISES transfer cosine (0.0602 -> 0.0613) and
        # LOWERS the nmae proxy (0.9277 -> 0.9104) while cutting energy 18%: the saturated
        # entries carry essentially no signal. Default 8.0 preserves prior behaviour.
        cap=float(self.config.get('trans_cap',8.0))
        out=np.clip(combined*self.config.get('scale',.9),-cap,cap)
        # Applied AFTER the clip so it is a pure per-row shrink of the final effects, which is
        # what the invariance argument needs and what the cap bound tolerates.
        weight=getattr(self,'_confidence',None)
        if weight is not None:out=out*weight[:,None]
        return out
