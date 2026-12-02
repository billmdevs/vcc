"""Effect cosine by corpus subset across fixtures, coverage-controlled.

Produced the 2026-10-01 result that the H1/HepG2 corpus gains are an essential-gene
artifact: `replogle_rpe1` and `replogle_k562_essential` win on those fixtures and cover
ZERO of the 300 challenge targets. Each arm is scored on one fixed target set so that
coverage differences cannot be read as accuracy differences.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import sys, itertools, numpy as np
sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from evidence_weighted_transfer import truth, load, combine, TS
from pathlib import Path
C=['replogle_k562_gwps','xatlas_hct116','replogle_rpe1','replogle_k562_essential']
ARMS={'H1':'20260930/bundle_shipped/arms/sh_g09_a100-76adc2788be4',
      'HEK293T (actual panel)':'20261001/confirm_kolf_norm_hek200/HEK293T/arms/baseline_seed0-4aa900bbdd24',
      'HepG2':'20261001/confirm_kolf_norm_hepg2/hepg2/arms/baseline_seed0-982b8035add8'}
D=DATA_ROOT/'campaign'
for name,rel in ARMS.items():
    try: targets,genes,real_lfc,real_u,cpm=truth(D/rel)
    except Exception as e: print(f'{name}: SKIP {e}'); continue
    scale=np.log(2.)*cpm/(TS+cpm)
    cache={}
    for c in C:
        try: cache[c]=load(c,targets,genes)
        except Exception: pass
    ok=[c for c in C if c in cache]
    base=cache.get('replogle_k562_gwps')
    mask=base[2].any(1) if base is not None else np.ones(len(targets),bool)
    def cos_on(pred):
        a,b=pred[mask]*scale[mask],real_u[mask]
        n=np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1); g=n>0
        return float(np.divide((a*b).sum(1),n,out=np.zeros(g.size),where=g)[g].mean()),int(g.sum())
    out=[]
    for r in range(1,len(ok)+1):
        for combo in itertools.combinations(ok,r):
            cu,n=cos_on(combine([cache[c] for c in combo],0.)); out.append((cu,n,combo))
    out.sort(reverse=True)
    print(f'\n### {name}  ({len(targets)} targets, scored on {mask.sum()} gwps-covered)')
    for cu,n,combo in out[:6]:
        tag='  <-- SHIPPED' if list(combo)==C[:2] else ''
        print(f'  {cu:7.4f} n={n:3d}  {"+".join(x.replace("replogle_","R.").replace("xatlas_","X.") for x in combo)}{tag}')
    sh=[o for o in out if list(o[2])==C[:2]]
    nx=[o for o in out if 'xatlas_hct116' not in o[2] and o[1]==(sh[0][1] if sh else 0)]
    if sh and nx:
        print(f'  shipped {sh[0][0]:.4f} -> best without X.hct116 at same n: {max(nx)[0]:.4f}  ({max(nx)[0]-sh[0][0]:+.4f})')
