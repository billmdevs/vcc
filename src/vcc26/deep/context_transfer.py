"""Explicit context boundaries for transfer features used by learned models."""
import numpy as np


def transfer_features(data, destination, targets, *, source_contexts, forbidden_contexts=()):
    sources=set(source_contexts)
    forbidden=set(forbidden_contexts)
    if sources & forbidden:
        raise ValueError('Held-out response context appears in allowed feature sources')
    if not sources<=set(data):raise ValueError('Unknown transfer source context')
    width=next(iter(data.values()))['mean'].shape[1]
    out=np.zeros((len(targets),width),np.float32);coverage=np.zeros(len(targets),np.float32)
    for source in sorted(sources-{destination}):
        d=data[source];lookup={t:i for i,t in enumerate(d['targets'])}
        rows=np.array([lookup.get(t,-1) for t in targets]);valid=rows>=0
        out[valid]+=d['mean'][rows[valid]];coverage+=valid
    return out/np.maximum(coverage,1)[:,None],coverage>0
