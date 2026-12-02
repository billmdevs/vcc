"""Add a context's estimated SHARED response to the production per-cell (DE) head only.

Why. The pooled channel is centred because pds rewards only what distinguishes perturbations, and
that is right for pds. The four DE members are per-gene tests, and the shared response carries
signs a centred head throws away. Measured end to end with the official scorer (journal 10-17):
H1 oracle shared response +0.030, a same-line other-lab estimate +0.015..+0.018, a pooled
estimate +0.004; Nadig-Jurkat's generic on held-out Nadig targets +0.015 (selected strength
0.5); an epithelial generic from four other epithelial families on held-out HepG2 +0.010..+0.013
(selected 0.4, reproduced on a second seed). The two earlier board tests do not isolate it: S7
used PIE's estimate in a REPLACEMENT form, S12 bundled a transported pooled+per-cell program for A.

Form. Codex's `add_generic` (scripts/pipeline/build_s12_effects.py), the form those fixtures validated:
`call = call + strength * |call| * g_hat` per row, and the per-cell lfc takes the SIGN of the new
call with its original MAGNITUDE. The own-target row is left untouched.

Isolation. Only `cell/{A,B,C}.npz` are written. The pooled head is not read or copied here; the
renderer pins every group sum with carrier cells, so pds and mse are fixed by construction, and
`build_streaming.py` with the same bulk inputs and alphas must reproduce the incumbent's B/claim.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from build_jurkat_s10_effects import GENERIC, load_npz, sha256  # noqa: E402
from build_s12_effects import add_generic, epithelial_direction  # noqa: E402
from crossfamily_generic_official import family_means  # noqa: E402
from vcc26.provenance import atomic_json, file_identity  # noqa: E402

DATA = DATA_ROOT
BASE_CELL = DATA / 'campaign/20261009/cell/mu075_se2_cpca_l1opt_k115'   # G4 / CLAIM097-100 per-cell head


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--base-cell', type=Path, default=BASE_CELL)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--a-strength', type=float, default=0.5, help='Nadig-Jurkat generic on context A')
    p.add_argument('--bc-strength', type=float, default=0.4, help='epithelial generic on contexts B and C')
    p.add_argument('--plan', default='',
                   help="ctx:generic:strength,... for any context set (the final phase). generic is 'nadig_jurkat' "
                        "(the validated Nadig holdout generic), 'epithelial', 'family=<FAMILY>' (that cell line's own "
                        "screens' mean response, e.g. family=K562), 'families=<F1>+<F2>+...' (mean of those families' "
                        "means), or 'none'. Default: A/B/C as shipped on 10-18")
    a = p.parse_args()

    out = a.out / 'cell'
    out.mkdir(parents=True, exist_ok=True)
    first = sorted(a.base_cell.glob('*.npz'))[0]                # any context: the gene axis is shared
    genes = load_npz(first)['genes'].astype(str)
    with np.load(GENERIC) as f:
        if not np.array_equal(f['genes'].astype(str), genes):
            raise ValueError('Nadig generic axis differs from the production per-cell head')
        nadig = f['generic'].astype(np.float64)
    epithelial = epithelial_direction(genes)

    plan = {'A': (nadig, a.a_strength, 'nadig_jurkat'),
            'B': (epithelial, a.bc_strength, 'epithelial'),
            'C': (epithelial, a.bc_strength, 'epithelial')}
    if a.plan:
        fam_genes, fam = None, None
        plan = {}
        for item in a.plan.split(','):
            ctx, rest = item.split(':', 1)
            label, strength = rest.rsplit(':', 1)
            if label == 'nadig_jurkat':
                vec = nadig
            elif label == 'epithelial':
                vec = epithelial
            elif label.startswith('family='):
                if fam is None:
                    fam_genes, fam = family_means()
                pos = {g: i for i, g in enumerate(genes)}
                vec = np.zeros(len(genes))
                src = fam[label.split('=', 1)[1]]
                for g, v in zip(fam_genes, src):
                    if g in pos:
                        vec[pos[g]] = v
            elif label.startswith('families='):
                # LG1 (10-22): mean of several families' mean responses, e.g. families=K562+TCELL+JURKAT (blood)
                if fam is None:
                    fam_genes, fam = family_means()
                pos = {g: i for i, g in enumerate(genes)}
                vec = np.zeros(len(genes))
                src = np.mean([fam[name] for name in label.split('=', 1)[1].split('+')], axis=0)
                for g, v in zip(fam_genes, src):
                    if g in pos:
                        vec[pos[g]] = v
            elif label.startswith('file='):
                # 10-31 (fixture evaluation): a generic direction from a file, 'file=<npz>[#key]' with 'genes' and
                # the vector under <key> (default 'generic'); genes the file lacks are 0. Default plans never use it.
                spec = label.split('=', 1)[1]
                path_, _, key = spec.partition('#')
                with np.load(path_) as fz:
                    fg, fv = fz['genes'].astype(str), fz[key or 'generic'].astype(np.float64)
                pos = {g: i for i, g in enumerate(genes)}
                vec = np.zeros(len(genes))
                for g, v in zip(fg, fv):
                    if g in pos:
                        vec[pos[g]] = v
            elif label == 'none':
                vec = None
            else:
                raise ValueError(f'unknown generic {label}')
            plan[ctx] = (vec, float(strength), label)
    report = {'base_cell': str(a.base_cell), 'nadig_generic': file_identity(GENERIC), 'contexts': {}}
    for ctx, (direction, strength, label) in plan.items():
        src = a.base_cell / f'{ctx}.npz'
        base = load_npz(src)
        if direction is None or strength <= 0:              # no shared response for this context: copy unchanged
            dst = out / f'{ctx}.npz'
            np.savez_compressed(dst, **base)
            report['contexts'][ctx] = {'generic': 'none', 'strength': 0.0, 'base_sha256': sha256(src),
                                       'out_sha256': sha256(dst)}
            print(f'{ctx}: no shared response (copied)', flush=True)
            continue
        if not np.array_equal(base['genes'].astype(str), genes):
            raise ValueError(f'{ctx}: gene axis differs')
        targets = base['targets'].astype(str)
        calls = base.get('call_lfc', base['lfc']).astype(np.float64)
        cell, new_calls, info = add_generic(base['lfc'].astype(np.float64), calls, direction, strength,
                                            targets, genes)
        if info['own_gene_max_abs_change'] != 0.0:
            raise AssertionError(f'{ctx}: own-target rows changed')
        if np.abs(np.abs(cell) - np.abs(base['lfc'])).max() > 1e-9:
            raise AssertionError(f'{ctx}: per-cell magnitudes changed; this form flips signs only')
        dst = out / f'{ctx}.npz'
        np.savez_compressed(dst, **{**{k: v for k, v in base.items() if k not in ('lfc', 'call_lfc')},
                                    'lfc': cell, 'call_lfc': new_calls})
        report['contexts'][ctx] = {'generic': label, 'strength': strength, **info,
                                   'base_sha256': sha256(src), 'out_sha256': sha256(dst)}
        print(f'{ctx}: {label} @ {strength}  sign flips on live entries {info["sign_flip_fraction_live"]:.4f}  '
              f'generic nonzero {info["direction_nonzero"]}', flush=True)
    atomic_json(a.out / 'config.json', report)
    print('wrote', a.out)


if __name__ == '__main__':
    main()
