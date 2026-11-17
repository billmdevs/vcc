"""Conditional paired-target uncertainty with official fixed-anchor scoring.
This resamples targets in public fixtures, retaining the gallery, measured DE
statistics and reference anchors. It is NOT uncertainty for a new cell context,
new experimental batch, or the private leaderboard. Selection used seed zero;
this exploratory interval does not adjust for that selection.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import json
from pathlib import Path
import numpy as np
import pandas as pd
import polars as pl
from cell_eval2.score import _replicate_entries
from cell_eval2.scoring import score_one
from ward_official import LOC,DATA
from vcc26.provenance import atomic_json,file_identity
METRICS=['de_wilcoxon_lfc_nmae','de_wilcoxon_direction_fidelity_yield_raw','de_wilcoxon_direction_reach_raw','de_wilcoxon_sig_jaccard']

def locate(work,tag,seed,expected):
 hits=[]
 for p in work.glob(f'arms/{tag}_seed{seed}-*'):
  if (p/'result.json').exists() and abs(json.loads((p/'result.json').read_text())['overall']-expected)<1e-12:hits.append(p)
 if not hits:raise ValueError(f'No verified result for {work} {tag} {seed}')
 return sorted(hits)[-1]

def main():
 root=DATA/'campaign/20261001_blog_review/ward';out=root/'calls_confirmation';original=json.loads((root/'official/results.json').read_text());channels=json.loads((root/'channels/results.json').read_text());confirm=json.loads((out/'results.json').read_text());records=original+channels+confirm;summary=[];rng=np.random.default_rng(20261001);ndraw=3000
 for ctx,(_,scorer,previous) in LOC.items():
  previous=DATA/previous;bundle=DATA/scorer/'baseline_tile/bundle';base=pl.read_csv(bundle/'baseline_agg.csv').filter(pl.col('statistic')=='mean').row(0,named=True);base.pop('statistic');entries=_replicate_entries(base,pl.read_parquet(bundle/'anchor_agg.parquet'))
  pairs=[];paths=[];values=[]
  for seed in [0,1]:
   bb=next(r for r in records if r['context']==ctx and r.get('seed')==seed and r['variant']=='baseline');cc=next(r for r in records if r['context']==ctx and r.get('seed')==seed and r['variant']=='calls_only')
   assert abs(bb['pds']-cc['pds'])<1e-10 and bb['mse']==cc['mse']==0
   work=root/'channels'/ctx if seed==0 else out/ctx
   bp=locate(previous,'baseline',seed,bb['overall']);cp=locate(work,'calls_only',seed,cc['overall']);paths.extend([file_identity(p/'score/results.csv') for p in [bp,cp]])
   bf=pd.read_csv(bp/'score/results.csv').pivot(index='perturbation',columns='metric',values='value');cf=pd.read_csv(cp/'score/results.csv').pivot(index='perturbation',columns='metric',values='value');assert set(bf.index)==set(cf.index);cf=cf.loc[bf.index]
   pairs.append((bf[METRICS].to_numpy(),cf[METRICS].to_numpy()));values.append(dict(seed=seed,baseline=bb['overall'],candidate=cc['overall'],delta=cc['overall']-bb['overall']))
  def score(means):return np.array([sum(score_one(float(v),entries[m].base,entries[m].scoring) for v,m in zip(row,METRICS))/6 for row in means])
  observed=np.mean([float(score(np.nanmean(c,axis=0)[None,:])[0]-score(np.nanmean(b,axis=0)[None,:])[0]) for b,c in pairs]);assert abs(observed-np.mean([v['delta'] for v in values]))<1e-10
  ix=rng.integers(len(pairs[0][0]),size=(ndraw,len(pairs[0][0])));draws=np.mean([score(np.nanmean(c[ix],axis=1))-score(np.nanmean(b[ix],axis=1)) for b,c in pairs],axis=0)
  row=dict(context=ctx,targets=len(pairs[0][0]),paired_seeds=values,delta_mean=float(observed),conditional_target_interval95=np.quantile(draws,[.025,.975]).tolist(),source_scores=paths);summary.append(row)
 atomic_json(out/'uncertainty.json',dict(script=file_identity(__file__),bootstrap_draws=ndraw,scope=__doc__,contexts=summary));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
