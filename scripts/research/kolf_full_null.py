"""Audit the frozen full-axis model using within-batch target permutations.

Hyperparameters stay fixed. Challenge targets are never used to fit the true or
null operators. Conditional target bootstraps hold the reference gallery fixed.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse, json, time
from pathlib import Path
import numpy as np
import torch
from vcc26.challenge import panel
from vcc26.provenance import atomic_json, stable_seed, file_identity
from kolf_full_denoise import metrics
from kolf_guide_negative_control import per_target


def main(a):
    a.out.mkdir(parents=True, exist_ok=True)
    axes = np.load(a.model / 'axes.npz')
    e = np.load(a.model / 'guide_effects.npy', mmap_mode='r')
    ts, genes, batches = (axes[k] for k in ['targets', 'genes', 'batches'])
    selected = json.loads((a.model / 'selected.json').read_text())
    test = np.isin(ts, panel())
    valid = np.array([stable_seed(20261001, 'guide-regression-validation', str(t)) % 5 == 0 for t in ts]) & ~test
    train = ~(valid | test)
    torch.set_num_threads(8)
    torch.set_float32_matmul_precision('highest')
    g = len(genes)
    xx = torch.zeros((g, g), device='cuda')
    training = []
    for b in np.unique(batches):
        rows = train & (batches == b)
        v = e[rows].copy()
        v -= v.mean((0, 1))
        training.append(v)
        z = torch.as_tensor(v, device='cuda')
        for j in range(3):
            x = (z[:, (j + 1) % 3] + z[:, (j + 2) % 3]) * .5
            xx.addmm_(x.T, x)
        del z, x
    xx.diagonal().add_(selected['ridge'] * torch.trace(xx) / g)
    chol = torch.linalg.cholesky(xx)
    del xx
    inputs = [(e[test, (j + 1) % 3] + e[test, (j + 2) % 3]) * .5 for j in range(3)]
    truth = [e[test, j] for j in range(3)]
    w = torch.as_tensor(np.load(a.model / 'weights.npy'), device='cuda')
    predictions = [(1 - selected['mix']) * x + selected['mix'] * (torch.as_tensor(x, device='cuda') @ w).cpu().numpy() for x in inputs]
    real = [dict(baseline=metrics(x, y, genes, ts[test], batches[test]), candidate=metrics(q, y, genes, ts[test], batches[test])) for x, y, q in zip(inputs, truth, predictions)]
    del w
    rng = np.random.default_rng(20261001)
    exclude = np.isin(genes, ts[test])
    delta = np.zeros(int(test.sum()))
    for b in np.unique(batches[test]):
        rows = batches[test] == b
        delta[rows] = np.mean([per_target(q[rows][:, ~exclude], y[rows][:, ~exclude]) - per_target(x[rows][:, ~exclude], y[rows][:, ~exclude]) for x, y, q in zip(inputs, truth, predictions)], axis=0)
    boots = np.zeros(5000)
    for b in np.unique(batches[test]):
        rows = np.flatnonzero(batches[test] == b)
        boots += delta[rng.choice(rows, size=(5000, len(rows)), replace=True)].sum(1) / len(delta)
    result = dict(model=file_identity(a.model / 'selected.json'), code=file_identity(__file__), actual=real, within_batch_target_pds_delta=float(delta.mean()), conditional_95=np.quantile(boots, [.025, .975]).tolist(), null_models=[], note='Training target pairs shuffled within library; fixed ridge/mix; guide replication within one study, not cross-context proof.')
    atomic_json(a.out / 'results.json', result)
    for iteration in range(a.permutations):
        xy = torch.zeros((g, g), device='cuda')
        for v in training:
            z = torch.as_tensor(v, device='cuda')
            perm = torch.as_tensor(rng.permutation(len(v)), device='cuda')
            for j in range(3):
                x = (z[:, (j + 1) % 3] + z[:, (j + 2) % 3]) * .5
                y = z[perm, j]
                xy.addmm_(x.T, y)
            del z, x, y
        w = torch.cholesky_solve(xy, chol)
        del xy
        scores = []
        for x, y in zip(inputs, truth):
            q = (1 - selected['mix']) * x + selected['mix'] * (torch.as_tensor(x, device='cuda') @ w).cpu().numpy()
            scores.append(metrics(q, y, genes, ts[test], batches[test]))
        del w
        result['null_models'].append(scores)
        atomic_json(a.out / 'results.json', result)
        print('NULL', iteration, json.dumps(scores), flush=True)
    print('COMPLETE', result['within_batch_target_pds_delta'], result['conditional_95'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--model', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--permutations', type=int, default=4)
    main(p.parse_args())
