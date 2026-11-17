"""Export the batch-controlled guide mean without a learned denoiser.

This is the necessary attribution control for the learned KOLF source model.
It uses public source responses, never target-context treatment labels.
"""
import argparse
from pathlib import Path
import numpy as np
from vcc26.atlas import profile
from vcc26.provenance import atomic_json, file_identity


def main(a):
    axes = np.load(a.model / 'axes.npz')
    effects = np.load(a.model / 'deploy_profiles.npy', mmap_mode='r')
    batches = axes['deploy_batch']
    controls = axes['control_p']
    lfc = np.empty_like(effects)
    for batch in np.unique(batches):
        rows = batches == batch
        p = controls[batch]
        q = np.maximum(np.expm1(profile(p)[None, :] + a.profile_scale * effects[rows]), 0)
        q /= np.maximum(q.sum(1, keepdims=True), 1e-12)
        with np.errstate(divide='ignore', invalid='ignore'):
            v = np.log2(q / np.maximum(p[None, :], 1e-15))
        v = np.clip(np.nan_to_num(v, nan=0, posinf=3, neginf=-3), -3, 3)
        v[:, p == 0] = 0
        lfc[rows] = v
    a.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out, targets=axes['deploy_targets'], genes=axes['genes'], lfc=lfc)
    atomic_json(a.out.with_suffix('.json'), dict(source=file_identity(a.model / 'axes.npz'), effects=file_identity(a.model / 'deploy_profiles.npy'), learned=False, profile_scale=a.profile_scale, note='Source guide means with matched batch controls; cap 3. No learned operator.'))
    print('EXPORTED', a.out, lfc.shape, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--model', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--profile-scale', type=float, default=1.0)
    main(p.parse_args())
