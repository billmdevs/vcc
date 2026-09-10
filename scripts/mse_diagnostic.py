"""Audit expression alignment without confusing an oracle proxy with scored MSE.

The official error is a noise-corrected PANEL ratio. Median per-target cosine,
or its square, cannot establish an attainable competition score. Scaling the
latent effect also changes sampling corrections and is not the same operation
as scaling a realized pooled expression vector.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

TS=5e4

def profile(counts):
    total=np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    return np.log1p(TS*total/total.sum()) if total.sum()>0 else np.zeros_like(total)

def group_profiles(adata,control='non-targeting'):
    labels=adata.obs['target_gene'].astype(str).to_numpy();x=sp.csr_matrix(adata.X)
    out={t:profile(x[labels==t]) for t in np.unique(labels)}
    return out,out.get(control)

def main():
    p=argparse.ArgumentParser();p.add_argument('prediction');p.add_argument('--fixture',required=True);p.add_argument('--score-directory');p.add_argument('--output')
    a=p.parse_args();real=ad.read_h5ad(Path(a.fixture)/'evaluation.h5ad');pred=ad.read_h5ad(a.prediction)
    if not np.array_equal(real.var_names,pred.var_names):raise ValueError('Prediction/reference gene axes differ')
    true,control=group_profiles(real);guess,_=group_profiles(pred)
    if control is None:raise ValueError('Missing evaluation control')
    rows=[];index={g:i for i,g in enumerate(real.var_names)}
    for t in sorted(set(true)&set(guess)-{'non-targeting'}):
        d=guess[t]-control;D=true[t]-control;keep=np.ones(len(d),bool)
        if t in index:keep[index[t]]=False
        d=d[keep];D=D[keep];weight=1/len(d);dot=float(d@D)*weight
        nd2=float(d@d)*weight;nD2=float(D@D)*weight
        cosine=dot/np.sqrt(nd2*nD2) if nd2*nD2>0 else 0.
        rows.append({'target':t,'pred_energy':nd2,'real_energy':nD2,'dot':dot,'cosine':cosine})
    dot=sum(r['dot'] for r in rows);pred_energy=sum(r['pred_energy'] for r in rows);real_energy=sum(r['real_energy'] for r in rows)
    alpha=max(0.,dot/pred_energy) if pred_energy else 0.
    proxy=(real_energy-2*alpha*dot+alpha*alpha*pred_energy)/real_energy if real_energy else None
    result={'n_targets':len(rows),'median_cosine':float(np.median([r['cosine'] for r in rows])),
            'pooled_cosine':dot/np.sqrt(pred_energy*real_energy) if pred_energy*real_energy else 0.,
            'oracle_nonnegative_scale_uncorrected_profiles':alpha,
            'oracle_uncorrected_panel_error_ratio':proxy,
            'interpretation':'Descriptive held-out proxy only. Not a bound on noise-corrected competition MSE; do not use an assumed 0.99 baseline or squared median cosine as a score ceiling.'}
    if a.score_directory:
        f=pd.read_csv(Path(a.score_directory)/'agg_results.csv');m=f[f.statistic=='mean'].iloc[0]
        result['official_raw_panel_mse']=float(m['expr_mse_unbiased_capped_norm'])
        result['official_mean_numerator']=float(m['expr_mse_unbiased_capped'])
        result['official_mean_denominator']=float(m['expr_distance_unbiased'])
        result['ratio_check']=result['official_mean_numerator']/result['official_mean_denominator']
    print(json.dumps(result,indent=2))
    if a.output:Path(a.output).write_text(json.dumps({'summary':result,'per_target':rows},indent=2))
    return 0

if __name__=='__main__':raise SystemExit(main())
