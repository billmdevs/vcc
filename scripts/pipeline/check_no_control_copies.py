"""Arc 10-26 condition for resampling generators: no unmodified control cell may be submitted. Counts emitted cells
whose count vector equals a released control cell exactly (and, as a near-copy diagnostic, cells whose CPM profile
equals one to 1e-6), per context. Reads the prediction in row chunks (backed), so it works on the full 15 GB file.
    check_no_control_copies.py <prediction.h5ad> [--contexts D,E,F] [--chunk 20000] [--strict] [--out report.json]
Controls come from the challenge bundle (VCC_CHALLENGE_DIR). Exit 1 if any exact copy is found; with --strict also if any
cell's CPM profile equals a control's (a rescaled but otherwise unmodified control), and if any context's emitted cell
count is not the panel size x 400.
"""
import argparse
import hashlib
import json
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

from vcc26 import challenge


def row_keys(X, scale_cpm=False):
    X = sp.csr_matrix(X, dtype=np.float64)
    X.sort_indices()
    keys = []
    tot = np.asarray(X.sum(axis=1)).ravel()
    for i in range(X.shape[0]):
        s, e = X.indptr[i], X.indptr[i + 1]
        idx, val = X.indices[s:e], X.data[s:e]
        keep = val != 0
        idx, val = idx[keep], val[keep]
        if scale_cpm:
            val = np.round(val / max(tot[i], 1e-12) * 1e6, 6)
        h = hashlib.sha1(idx.astype(np.int64).tobytes() + val.astype(np.float64).tobytes()).hexdigest()
        keys.append(h)
    return keys


def main():
    p = argparse.ArgumentParser()
    p.add_argument('prediction')
    p.add_argument('--contexts', default='')
    p.add_argument('--chunk', type=int, default=20000)
    p.add_argument('--strict', action='store_true')
    p.add_argument('--out', default='')
    a = p.parse_args()
    contexts = a.contexts.split(',') if a.contexts else list(challenge.contexts())
    pred = ad.read_h5ad(a.prediction, backed='r')
    ctx_col = pred.obs['context'].astype(str).to_numpy() if 'context' in pred.obs else None
    axis = np.asarray(challenge.axis()).astype(str)
    if list(pred.var_names.astype(str)) != list(axis):
        raise SystemExit('prediction genes are not the challenge axis')
    out, bad = {}, 0
    for c in contexts:
        ctrl = sp.csr_matrix(challenge.controls(c))
        exact, near = set(row_keys(ctrl)), set(row_keys(ctrl, scale_cpm=True))
        rows = np.flatnonzero(ctx_col == c) if ctx_col is not None else np.arange(pred.n_obs)
        n_exact = n_near = 0
        for lo in range(0, len(rows), a.chunk):
            sel = rows[lo:lo + a.chunk]
            X = pred.X[sel[0]:sel[-1] + 1] if np.all(np.diff(sel) == 1) else pred[sel].X
            ke, kn = row_keys(X), row_keys(X, scale_cpm=True)
            n_exact += sum(k in exact for k in ke)
            n_near += sum(k in near for k in kn)
        out[c] = {'cells': int(len(rows)), 'controls': int(ctrl.shape[0]), 'exact_copies': n_exact, 'cpm_copies': n_near}
        bad += n_exact + (n_near if a.strict else 0)
        if a.strict and len(rows) != 400 * len(challenge.panel()):
            out[c]['cell_count_error'] = f'{len(rows)} cells, expected {400 * len(challenge.panel())}'
            bad += 1
        print(c, json.dumps(out[c]), flush=True)
    print('RESULT', json.dumps(out), flush=True)
    if a.out:
        from pathlib import Path
        Path(a.out).write_text(json.dumps({'prediction': a.prediction, 'strict': a.strict, 'contexts': out,
                                           'pass': bad == 0}, indent=1))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
