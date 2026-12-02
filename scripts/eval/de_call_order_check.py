"""Which genes we call and in what order: fid / reach / jac on the H1 fixture's official DE table (review #6, 10-19).

The 10-17 replay (`de_ranking_replay.py`) re-ranked our EMITTED post-l1opt fold changes, whose magnitudes already carry
l1opt's expression-dependent shrink, so its |lfc| x sqrt(CPM) arm largely reproduced the current order. Production
selects and orders each target's calls by the PRE-l1opt `call_lfc` (top 4,000 tested genes by |call_lfc|; the emitter
grades p-values in that order). This replays that rule and its variants on the H1 head with the official member
formulas (`de_ranking_replay.members`), calls fixed at 4,000, signs as production emits them:

  * call selection by |call_lfc| x CPM^alpha (Wilcoxon power rises with expression);
  * cis-first ordering: genes within 10 kb of the target predicted DOWN go to the front (CRISPRi spreading);
  * the shared response as production adds it (`build_s12_effects.add_generic`: generic added to the call ranking,
    per-cell signs from the blend), with Codex's H1 generics -- same line other lab (Whitehead H1, as A's Nadig-Jurkat)
    at 0.5 and the similarity-weighted pooled estimate (as B/C's) at 0.4 -- and the same call set REORDERED so the
    entries whose sign the generic flipped go last (reach only: set and signs unchanged).
fid / jac depend on the call set and signs; reach also on the order. nmae is not affected by any arm here.
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import sys

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from cis_boost_effects import neighbours  # noqa: E402
from de_ranking_replay import ANCHOR, members  # noqa: E402
from percell_finish import H1_HEAD  # noqa: E402

REAL = DATA_ROOT / 'campaign/20261006/cclamp_h1/arms/x20_a12-49935e9f5d77/score/de_real.parquet'
GEN = DATA_ROOT / 'campaign/20261008/codex_generic_h1/generics.npz'
N_CALL = 4000


def main():
    head = np.load(H1_HEAD)
    targets, genes = head['targets'].astype(str), head['genes'].astype(str)
    C = head['call_lfc'].astype(np.float64)
    gen = np.load(GEN)
    assert (gen['genes'].astype(str) == genes).all()
    gi = {g: i for i, g in enumerate(genes)}
    cis = neighbours(targets, genes, 10_000)
    cz = np.load(DATA_ROOT / 'campaign/20261019/h1_consensus.npz')
    assert (cz['genes'].astype(str) == genes).all() and (cz['targets'].astype(str) == targets).all()
    net = cz['net'].astype(np.float64)        # sources agreeing with our sign at |z| > 2 minus those opposing
    jz = cz['stouffer'].astype(np.float64)    # continuous joint evidence aligned with our sign (Stouffer)
    real = pl.read_parquet(REAL, columns=['target', 'feature', 'log2_fold_change', 'p_adj', 'ref_mean']).filter(
        (pl.col('ref_mean') > 5.0) & (pl.col('target') != pl.col('feature')) & pl.col('feature').is_in(list(gi)))
    per = {t[0] if isinstance(t, tuple) else t: df for t, df in real.partition_by('target', as_dict=True).items()}

    def shr(v, s):
        v = v / max(np.linalg.norm(v), 1e-12)
        return C + s * np.linalg.norm(C, axis=1, keepdims=True) * v[None, :]

    arms = {}                       # name -> (rank score matrix, sign matrix, optional reorder key)
    arms['current (|call_lfc|)'] = (np.abs(C), np.sign(C), None)
    for al in (0.15, 0.25, 0.35, 0.5):
        arms[f'|call_lfc| x cpm^{al:g}'] = ('cpm', al, None)
    arms['cis-down first'] = (np.abs(C), np.sign(C), 'cis')
    arms['consensus first (within calls)'] = (np.abs(C), np.sign(C), ('cons', None))
    flip = np.where(net <= -2, -np.sign(C), np.sign(C))
    arms['sign flipped where net <= -2'] = (np.abs(C), flip, None)
    arms['flip net<=-2 + consensus first'] = (np.abs(C), flip, ('cons', None))
    arms['cpm^0.35 + consensus first'] = ('cpm-cons', 0.35, None)
    arms['joint-z first (within calls)'] = (np.abs(C), np.sign(C), ('jz', None))
    arms['cpm^0.35 + joint-z first'] = ('cpm-jz', 0.35, None)
    for g in (0.25, 0.5):
        arms[f'cpm^0.35 x (1+{g:g} z+) select + joint-z first'] = ('cpm-jzsel', (0.35, g), None)
    for name, key, s in (('SHR same-line 0.5', 'whitehead_h1', 0.5), ('SHR pooled 0.4', 'similarity_weighted', 0.4)):
        Bl = shr(gen[key].astype(np.float64), s)
        arms[name] = (np.abs(Bl), np.sign(Bl), None)
        arms[name + ', flipped last'] = (np.abs(Bl), np.sign(Bl), ('flip', np.sign(Bl) != np.sign(C)))
        arms[name + ', cis first + flipped last'] = (np.abs(Bl), np.sign(Bl), ('cisflip', np.sign(Bl) != np.sign(C)))

    acc = {k: {'fid': [], 'reach': [], 'jac': []} for k in arms}
    for ti, t in enumerate(targets):
        df = per.get(t)
        if df is None:
            continue
        cols = np.array([gi[g] for g in df['feature'].to_list()])
        sig = (df['p_adj'].to_numpy() < 0.05)
        lref = df['log2_fold_change'].to_numpy().astype(np.float64)
        cpm = df['ref_mean'].to_numpy().astype(np.float64)
        n_call = min(N_CALL, len(cols))
        for k, (score, sign, how) in arms.items():
            if isinstance(score, str):                     # CPM-weighted selection
                al, gam = (sign if isinstance(sign, tuple) else (sign, 0.0))
                sc = np.abs(C[ti, cols]) * cpm ** al * (1.0 + gam * np.clip(jz[ti, cols], 0, 4))
                sg = np.sign(C[ti, cols])
                if score == 'cpm-cons':
                    how = ('cons', None)
                elif score in ('cpm-jz', 'cpm-jzsel'):
                    how = ('jz', None)
            else:
                sc, sg = score[ti, cols].copy(), sign[ti, cols]
            order = np.argsort(-sc, kind='stable')
            if how is not None:
                called = np.zeros(len(cols), bool)
                called[order[:n_call]] = True
                front = np.zeros(len(cols))
                if how == 'cis' or (isinstance(how, tuple) and how[0] == 'cisflip'):
                    front += 2.0 * (cis[ti, cols] & (sg < 0) & called)
                if isinstance(how, tuple) and how[0] == 'jz':
                    front += np.clip(jz[ti, cols], -3, 6) / 10.0 * called
                elif isinstance(how, tuple) and how[0] == 'cons':
                    # flipped signs agree with the sources by construction: rank by consensus with OUR emitted sign
                    agree_net = net[ti, cols] * np.where(sg == np.sign(C[ti, cols]), 1.0, -1.0)
                    front += np.clip(agree_net, -3, 6) / 10.0 * called
                elif isinstance(how, tuple):
                    front -= 1.0 * (how[1][ti, cols] & called)
                # within the call set: front key first, then the original score; uncalled genes keep their order after
                key = np.where(called, 10.0 + front, 0.0)
                order = np.lexsort((-sc, -key))
            f, rc, j = members(sig, lref, sg, order, n_call)
            if f is not None:
                acc[k]['fid'].append(f)
            if rc is not None:
                acc[k]['reach'].append(rc)
            acc[k]['jac'].append(j)

    base = None
    print(f'{"arm":44s} {"fid":>7s} {"reach":>7s} {"jac":>7s} | {"fid_sc":>7s} {"reach_sc":>8s} {"jac_sc":>7s} | {"d overall":>9s}')
    for k in arms:
        m = {x: float(np.mean(v)) for x, v in acc[k].items()}
        sc = {x: (m[x] - ANCHOR[x][0]) / (ANCHOR[x][1] - ANCHOR[x][0]) for x in m}
        tot = sum(sc.values())
        base = tot if base is None else base
        print(f'{k:44s} {m["fid"]:7.4f} {m["reach"]:7.4f} {m["jac"]:7.4f} | {sc["fid"]:+7.4f} {sc["reach"]:+8.4f} '
              f'{sc["jac"]:+7.4f} | {(tot - base) / 6:+9.4f}')
    print('scaled with the board anchors; d overall = change in the six-member mean vs current (nmae unaffected)')


if __name__ == '__main__':
    main()
