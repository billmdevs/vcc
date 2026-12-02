"""2nd-place-style delta predictor: ESM-2 embedding + context control profile -> response.

The 2025 runner-up took $50k with a streamlined fully connected network on pseudobulk, taking
ESM-2 embeddings of the perturbed gene plus aggregated control expression, predicting the DELTA
rather than the absolute profile. We have never used protein embeddings. Arc's precomputed
`ESM2_pert_features.pt` covers 19,790 symbols at 5,120 dims.

Two decisions come from this round's measurements rather than from the paper:

1. **The loss carries a contrastive term.** `pds_cosine` is a retrieval score -- is a
   perturbation's predicted effect nearer its own truth than other perturbations' -- and a pure
   MSE objective drives every prediction toward the conditional mean, which maximises accuracy
   and annihilates retrieval. That is exactly how co-dependency pooling failed this round
   (between-target cosine 0.026 -> 0.589, pds -0.155, -0.0334 on the board). An InfoNCE term over
   cosine similarity is a differentiable surrogate for pds, which is what 1st place's fused
   PDS+DES+MAE loss was doing.
2. **The response is predicted in a learned low-rank basis.** Three contexts and ~42k
   (target, context) pairs cannot support a dense G-dimensional head; a K-program basis keeps the
   parameter count near the data.

Context conditioning is the target context's own control profile, so the model can be applied to
an unseen context from its 18,400 released NTC cells -- the same conditioning route STATE and
X-Cell use, and the only one available to us zero-shot.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse, csv, sys, time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from mse_optimize import halves, ATLAS, bulk                 # noqa: E402
from vcc26.evalx.local_suite import suite                    # noqa: E402

ESM = DATA_ROOT / 'raw/state_subsets/ESM2_pert_features.pt'
SCREENS = ['orion_hct116', 'orion_hek293t', 'replogle_k562_gwps']


def control_profile(name, mask):
    import scipy.sparse as sp
    ctrl = sp.load_npz(ATLAS / name / 'controls.npz')
    return bulk(np.asarray(ctrl.sum(axis=0)).ravel()[mask])


class Net(nn.Module):
    """transfer + learned correction, and the correction starts at exactly zero.

    ESM-2 alone lost to plain transfer by a wide margin (held-out pds 0.605 against 0.699),
    which is the expected ordering: a protein sequence is much weaker evidence about a gene's
    transcriptional consequences than a MEASUREMENT of that same perturbation in another cell
    type. The runner-up used ESM-2 alongside public Perturb-seq, not instead of it. So the
    transferred effect is an input and a skip connection, the head's last layer is zero-init,
    and the model therefore begins at the transfer baseline and can only earn its way above it.
    """
    def __init__(self, n_genes, d_esm=5120, d_gene=256, d_ctx=128, d_tr=128, k=128):
        super().__init__()
        self.gene = nn.Sequential(nn.Linear(d_esm, 512), nn.GELU(), nn.Linear(512, d_gene))
        self.ctx = nn.Sequential(nn.Linear(n_genes, 512), nn.GELU(), nn.Linear(512, d_ctx))
        self.tr = nn.Sequential(nn.Linear(n_genes, 512), nn.GELU(), nn.Linear(512, d_tr))
        self.head = nn.Sequential(nn.Linear(d_gene + d_ctx + d_tr, 512), nn.GELU(),
                                  nn.Linear(512, k))
        self.basis = nn.Parameter(torch.randn(k, n_genes) * 0.01)
        # Zero the GAIN only (ReZero/LayerScale style). Zero-initialising the gain AND the
        # head's last layer makes the correction a product of two zeros, whose gradient with
        # respect to BOTH factors is zero -- the output then sits frozen at the transfer
        # baseline forever, which is exactly what it did for 300 epochs before this was fixed.
        self.gain = nn.Parameter(torch.zeros(1))

    def forward(self, esm, ctx, transfer):
        h = self.head(torch.cat([self.gene(esm), self.ctx(ctx), self.tr(transfer)], dim=-1))
        return transfer + self.gain * (h @ self.basis)


def contrastive(pred, truth, temperature=0.1):
    """InfoNCE over cosine similarity: a prediction must be nearer its OWN truth than others'.

    This is the differentiable stand-in for pds. Without it the MSE term alone is minimised by
    predicting the batch mean for everything.
    """
    p = F.normalize(pred, dim=-1)
    t = F.normalize(truth, dim=-1)
    logits = (p @ t.T) / temperature
    return F.cross_entropy(logits, torch.arange(len(p), device=p.device))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--held-out', default='orion_hek293t')
    ap.add_argument('--epochs', type=int, default=30)
    ap.add_argument('--lam', type=float, default=1.0, help='weight on the contrastive term')
    ap.add_argument('--batch', type=int, default=256)
    ap.add_argument('--lr', type=float, default=1e-3)
    a = ap.parse_args()
    print('EXPLORATORY: held-context metrics are inspected each epoch. Do not use best-epoch values as independent confirmation; use bounded_residual.py for source-only checkpoint selection.', flush=True)
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'

    genes = np.array([r[0] for r in csv.reader(open(DATA_ROOT / 'challenge2026/gene_names.csv'))])
    if str(genes[0]).lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    with np.load(DATA_ROOT / 'submissions/20260912_deseq_confident/effects/A.npz',
                 allow_pickle=True) as f:
        panel = set(f['targets'].astype(str).tolist())
    mask = np.ones(len(genes), dtype=bool)
    for nm in SCREENS:
        mask &= np.load(ATLAS / nm / 'measured.npy')
    gsub = genes[mask]; gi = {g: j for j, g in enumerate(gsub)}
    n_genes = int(mask.sum())
    print(f'held out {a.held_out}; {n_genes} common genes; device {dev}', flush=True)

    esm = torch.load(ESM, map_location='cpu', weights_only=False)
    data = {}
    for s in SCREENS:
        t, da, db = halves(s, mask)
        prof = control_profile(s, mask)
        keep = [i for i, x in enumerate(t) if x in esm]
        data[s] = dict(targets=[t[i] for i in keep],
                       mean=((da[keep] + db[keep]) / 2.0).astype(np.float32),
                       a=da[keep].astype(np.float32), b=db[keep].astype(np.float32),
                       ctx=prof.astype(np.float32))
        print(f'  {s}: {len(keep)} targets with ESM features', flush=True)

    # own-gene zeroing, everywhere, as the metric does
    for s in SCREENS:
        d = data[s]
        own = np.array([gi.get(x, -1) for x in d['targets']])
        rows = np.arange(len(own))[own >= 0]
        for key in ('mean', 'a', 'b'):
            d[key][rows, own[own >= 0]] = 0.0

    from vcc26.deep.context_transfer import transfer_features
    allowed_sources=[s for s in SCREENS if s!=a.held_out]
    def transfer_for(target_screen, targets):
        return transfer_features(data,target_screen,targets,source_contexts=allowed_sources,
                                 forbidden_contexts=[a.held_out])

    train = [s for s in SCREENS if s != a.held_out]
    X, C, T, Y = [], [], [], []
    for s in train:
        d = data[s]
        tr, ok = transfer_for(s, d['targets'])
        keep = np.flatnonzero(ok)
        X.append(torch.stack([esm[d['targets'][i]] for i in keep]))
        C.append(torch.from_numpy(np.repeat(d['ctx'][None, :], len(keep), axis=0)))
        T.append(torch.from_numpy(tr[keep]))
        Y.append(torch.from_numpy(d['mean'][keep]))
    X = torch.cat(X); C = torch.cat(C); T = torch.cat(T); Y = torch.cat(Y)
    print(f'train pairs {len(X)}', flush=True)

    ho = data[a.held_out]
    sel = [i for i, x in enumerate(ho['targets']) if x in panel]
    Xe = torch.stack([esm[ho['targets'][i]] for i in sel]).to(dev)
    Ce = torch.from_numpy(np.repeat(ho['ctx'][None, :], len(sel), axis=0)).to(dev)
    TA, TB = ho['a'][sel].astype(np.float64), ho['b'][sel].astype(np.float64)
    tr_e, _ = transfer_for(a.held_out, [ho['targets'][i] for i in sel])
    Te = torch.from_numpy(tr_e).to(dev)
    braw, bsc = suite(tr_e.astype(np.float64), TA, TB, genes=gsub, targets=[ho['targets'][i] for i in sel])
    print(f'eval on {len(sel)} held-out challenge-panel targets')
    print(f'BASELINE (plain transfer): pds {braw["pds"]:.4f} -> {bsc["pds"]:+.4f}  '
          f'raw mse {braw["mse"]:.4f}  nmae {braw["nmae"]:.4f} -> {bsc["nmae"]:+.4f}  '
          f'btwn {bsc["between"]:+.4f}\n', flush=True)

    torch.manual_seed(0)
    net = Net(n_genes).to(dev)
    opt = torch.optim.AdamW(net.parameters(), lr=a.lr, weight_decay=1e-4)
    Xg, Cg, Tg, Yg = X.to(dev), C.to(dev), T.to(dev), Y.to(dev)
    print(f'{"epoch":>5s} {"mse":>9s} {"contr":>8s} | {"pds":>8s} {"raw mse":>8s} {"nmae":>8s} '
          f'| {"s_pds":>7s} {"s_nmae":>7s} {"btwn":>7s}')
    started = time.time()
    for ep in range(1, a.epochs + 1):
        net.train()
        order = torch.randperm(len(Xg), device=dev)
        tot_m = tot_c = 0.0
        for i in range(0, len(order), a.batch):
            idx = order[i:i + a.batch]
            if len(idx) < 8:
                continue
            pred = net(Xg[idx], Cg[idx], Tg[idx])
            lm = F.mse_loss(pred, Yg[idx])
            lc = contrastive(pred, Yg[idx])
            loss = lm + a.lam * lc
            opt.zero_grad(set_to_none=True); loss.backward(); opt.step()
            tot_m += float(lm.detach()); tot_c += float(lc.detach())
        if ep <= 20 or ep % 50 == 0:
            net.eval()
            with torch.no_grad():
                P = net(Xe, Ce, Te).cpu().numpy().astype(np.float64)
            # Score the direction the model learned at the MAGNITUDE the baseline already has.
            # pds is a cosine score and cannot see scale; mse and nmae are dominated by it, and
            # the contrastive term leaves scale entirely free (raw mse ran to 51.8 unchecked).
            # Matching per-target norm to the transfer prediction keeps the learned direction
            # and refuses the spurious magnitude, which is the same direction/magnitude split
            # that made the cap and the grade separable.
            pn = np.linalg.norm(P, axis=1, keepdims=True)
            tn = np.linalg.norm(tr_e.astype(np.float64), axis=1, keepdims=True)
            Pm = P * (tn / np.maximum(pn, 1e-12))
            raw, sc = suite(P, TA, TB, genes=gsub, targets=[ho['targets'][i] for i in sel])
            rawm, scm = suite(Pm, TA, TB, genes=gsub, targets=[ho['targets'][i] for i in sel])
            n = max(1, len(order) // a.batch)
            flag = '  <<' if scm['pds'] > bsc['pds'] else ''
            print(f'{ep:5d} {tot_m/n:9.5f} {tot_c/n:8.4f} | {raw["pds"]:8.4f} {raw["mse"]:8.4f} '
                  f'{raw["nmae"]:8.4f} | norm-matched: pds {scm["pds"]:+7.4f} mse {scm["mse"]:+7.4f} '
                  f'nmae {scm["nmae"]:+7.4f} btwn {scm["between"]:+6.4f}{flag}', flush=True)
    print(f'\n{time.time()-started:.0f}s')
