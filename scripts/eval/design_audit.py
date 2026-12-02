"""Cross-context design audit: which targets were measured where, and how deeply.

Reads metadata only: h5ad obs, the Orion census (scripts/data/orion_census.py), Feng
per-cell tables, Seurat meta.data (scripts/data/jiang_metadata.py) and remotely read
Nadig obs (scripts/data/remote_h5ad_obs.py). Every measurement row carries a ``group``,
the unit counted once in cross-context pairing: K562 screens share one group, Feng
iPSC lines enter pooled as ``iPSC`` (donor and clone are kept for replication
analysis) and H1 stays separate from iPSC. Jiang cells are all ligand-stimulated,
so they are summarized apart from unstimulated screens.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import h5py
import numpy as np
import pandas as pd

from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
RAW = DATA / 'raw'
OUT = DATA / 'campaign/20260911/design_audit'
CONTROL = 'non-targeting'
UNASSIGNED = 'unassigned'
THRESHOLDS = (20, 50, 100)
FENG = {'nonfitness': 'GenomeWideScreen_NonFitnessGenes', 'fitness': 'GenomeWideScreen_FitnessGenes',
        'targeted': 'TargetedScreen'}
# KOLF2.1J, a candidate external holdout, was derived from HipSci kolf_2: donor kolf is not independent of it.
KOLF21J_DONOR = 'kolf'
DEPMAP_NAMES = {'K562': 'K562', 'RPE1': 'HTERTRPE1', 'HCT116': 'HCT116', 'HEK293T': 'HEK293T', 'A549': 'A549',
                'BXPC3': 'BXPC3', 'HAP1': 'HAP1', 'HT29': 'HT29', 'MCF7': 'MCF7', 'HepG2': 'HEPG2', 'Jurkat': 'JURKAT'}


def stat_identity(path):
    s = Path(path).stat()
    return {'path': str(Path(path).resolve()), 'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}


def obs_table(path, columns):
    with h5py.File(path, 'r') as f:
        table = {}
        for name, column in columns.items():
            v = f['obs'][column]
            if isinstance(v, h5py.Group):
                table[name] = np.asarray(pd.Categorical.from_codes(v['codes'][:], v['categories'].asstr()[:]).astype(str))
            else:
                table[name] = v.asstr()[:] if v.dtype.kind in 'OS' else v[:]
    return pd.DataFrame(table)


def pick(frame, *names):
    for name in names:
        if name in frame:
            return frame[name]
    raise KeyError(f'None of {names} in {list(frame.columns)}')


def per_target(cells, **labels):
    """Measurement rows from a per-cell table with target, batch and guide columns."""
    perturbed = cells[~cells.target.isin([CONTROL, UNASSIGNED])]
    rows = (perturbed.groupby('target').agg(cells=('batch', 'size'), batches=('batch', 'nunique'),
                                            guides=('guide', 'nunique')).reset_index())
    return rows.assign(**labels)


def inventory_row(rows, *, cells, controls, unassigned=0, **labels):
    return {**labels, 'cells': int(cells), 'control_cells': int(controls), 'unassigned_cells': int(unassigned),
            'targets': int(len(rows)), 'median_cells_per_target': float(rows.cells.median()) if len(rows) else 0.0,
            'median_batches_per_target': float(rows.batches.median()) if len(rows) else 0.0,
            'median_guides_per_target': float(rows.guides.median()) if len(rows) else 0.0,
            **{f'targets_ge{k}': int((rows.cells >= k).sum()) for k in THRESHOLDS}}


def cell_table_source(cells, **labels):
    rows = per_target(cells, **labels)
    return rows, inventory_row(rows, cells=len(cells), controls=(cells.target == CONTROL).sum(),
                               unassigned=(cells.target == UNASSIGNED).sum(), **labels)


def replogle():
    for name, context in [('K562_gwps', 'K562'), ('K562_essential', 'K562'), ('rpe1', 'RPE1')]:
        path = RAW / f'replogle/ReplogleWeissman2022_{name}.h5ad'
        cells = obs_table(path, {'target': 'gene', 'batch': 'batch', 'guide': 'guide_id', 'umi': 'UMI_count'})
        rows, row = cell_table_source(cells, study='Replogle2022', dataset=f'replogle_{name.lower()}', context=context,
                                      group=context, donor=None, condition='basal')
        yield rows, {**row, 'median_umi': float(np.median(cells.umi)), 'counts_local': True}, stat_identity(path)


def nadig(obs_dir):
    for name, context in [('hepg2', 'HepG2'), ('jurkat', 'Jurkat')]:
        path = Path(obs_dir) / f'{name}_obs.parquet'
        meta = json.loads(path.with_suffix('.json').read_text())
        obs = pd.read_parquet(path)
        cells = pd.DataFrame({'target': pick(obs, 'gene', 'target_gene').astype(str).to_numpy(),
                              'batch': pick(obs, 'gem_group', 'batch').to_numpy(),
                              'guide': pick(obs, 'sgID_AB', 'guide_id').astype(str).to_numpy()})
        if not (cells.target == CONTROL).any():
            raise ValueError(f'{name}: no {CONTROL} cells; check the control label')
        rows, row = cell_table_source(cells, study='Nadig2025', dataset=f'nadig_{name}', context=context,
                                      group=context, donor=None, condition='basal')
        size = int(meta['remote_headers']['Content-Length']) / 1e9
        yield rows, {**row, 'median_umi': float(np.median(pick(obs, 'UMI_count', 'ncounts'))),
                     'counts_local': f'GEO {size:.1f}G', 'notes': 'obs read by HTTP range requests; '
                     'state_subsets copy is a normalized 68-target derivative'}, \
            {'obs': file_identity(path), 'url': meta['url'], 'remote': meta['remote_headers']}


def vcc2025():
    path = RAW / 'vcc2025/adata_Training.h5ad'
    cells = obs_table(path, {'target': 'target_gene', 'batch': 'batch', 'guide': 'guide_id'})
    rows, row = cell_table_source(cells, study='Arc_VCC2025', dataset='vcc2025_h1', context='H1', group='H1',
                                  donor=None, condition='basal')
    yield rows, {**row, 'counts_local': True, 'notes': 'batch labels Flex_*; tuned-on development context'}, stat_identity(path)


def orion(census_path):
    census = pd.read_parquet(census_path)
    label = census.gene_target.fillna(UNASSIGNED)
    census['target'] = np.where(label.str.lower().str.replace('_', '-') == CONTROL, CONTROL, label)
    for line, part in census.groupby('line'):
        perturbed = part[~part.target.isin([CONTROL, UNASSIGNED])]
        rows = (perturbed.groupby('target').agg(cells=('cells', 'sum'), batches=('sample', 'nunique'),
                                                guides=('guide_target', 'nunique')).reset_index())
        labels = dict(study='Xaira_Orion2025', dataset=f'orion_{line.lower()}', context=line, group=line,
                      donor=None, condition='basal')
        rows = rows.assign(**labels)
        row = inventory_row(rows, cells=part.cells.sum(), controls=part.loc[part.target == CONTROL, 'cells'].sum(),
                            unassigned=part.loc[part.target == UNASSIGNED, 'cells'].sum(), **labels)
        yield rows, {**row, 'mean_umi': float(part.total_counts.sum() / part.cells.sum()), 'counts_local': True,
                     'notes': 'FiCS Perturb-seq (fixed cells); fixtures used in tuning'}, file_identity(census_path)


def feng():
    for screen, stem in FENG.items():
        path = RAW / f'feng2026/{stem}_Cell-Metadata.tsv.gz'
        m = pd.read_csv(path, sep='\t')
        call = m.Guide_Call.astype(str)
        target = np.where(call == UNASSIGNED, UNASSIGNED,
                          np.where(call.str.startswith('NonTarget'), CONTROL, call.str.rsplit('_', n=1).str[0]))
        cells = pd.DataFrame({'target': target, 'batch': m.Batch.to_numpy(), 'guide': call.to_numpy(),
                              'line': m.Cell_Line.to_numpy()})
        cells['donor'] = cells.line.str.split('_').str[0]
        base = dict(study='Feng2026', dataset=f'feng_{screen}', group='iPSC', condition='basal')
        per_line = [per_target(part, **base, context=line, donor=part.donor.iloc[0]) for line, part in cells.groupby('line')]
        pooled, row = cell_table_source(cells, **base, context='iPSC_pool', donor=None)
        spread = (cells[~cells.target.isin([CONTROL, UNASSIGNED])].groupby('target')
                  .agg(lines=('line', 'nunique'), donors=('donor', 'nunique')).reset_index())
        pooled = pooled.merge(spread, on='target')
        counts = {'nonfitness': True, 'fitness': 'figshare 1.45G', 'targeted': 'figshare 4.48G'}[screen]
        yield (pd.concat([*per_line, pooled]), {**row, 'lines': int(cells.line.nunique()),
               'donors': int(cells.donor.nunique()), 'counts_local': counts}, file_identity(path))


def jiang(meta_dir):
    columns = ['cell_type', 'pathway', 'gene', 'guide', 'Batch_info', 'orig.ident', 'nCount_RNA', 'sample']
    paths = sorted(Path(meta_dir).glob('Seurat_object_*_Perturb_seq.meta.parquet'))
    if len(paths) != 5:
        raise FileNotFoundError(f'Expected five extracted Jiang pathway tables in {meta_dir}, found {len(paths)}')
    for path in paths:
        m = pd.read_parquet(path, columns=columns)
        # Author label quirks: BXCP3 for BXPC3, and unknown_unknown on some IFNB BXPC3 cells.
        sample = m['sample'].str.replace('BXCP3', 'BXPC3', regex=False)
        unlabeled = sample == 'unknown_unknown'
        if m.pathway.nunique() != 1 or ((sample != m.cell_type + '_' + m.pathway) & ~unlabeled).any():
            raise ValueError(f'{path.name}: expected one pathway and samples named line_pathway')
        pathway = m.pathway.iloc[0]
        for line, part in m.groupby('cell_type'):
            gene = part.gene.fillna(UNASSIGNED).to_numpy()
            cells = pd.DataFrame({'target': np.where(gene == 'NT', CONTROL, gene), 'batch': part['orig.ident'].to_numpy(),
                                  'guide': part.guide.to_numpy(), 'replicate': part.Batch_info.to_numpy()})
            labels = dict(study='Jiang2025', dataset=f'jiang_{pathway.lower()}', context=line, group=line, donor=None,
                          condition=f'stimulated:{pathway}')
            rows, row = cell_table_source(cells, **labels)
            replicates = cells[cells.target != CONTROL].groupby('target').replicate.nunique()
            rows['replicates'] = rows.target.map(replicates)
            quirks = {'sample_label_BXCP3': int(part['sample'].str.startswith('BXCP3').sum()),
                      'sample_label_unknown': int(unlabeled[part.index].sum())}
            yield rows, {**row, 'median_umi': float(part.nCount_RNA.median()), 'counts_local': True,
                         'notes': 'Parse split-pool; all cells ligand-stimulated; Rep1/Rep2; '
                                  + ', '.join(f'{k}={v}' for k, v in quirks.items() if v)}, file_identity(path)


def clone_replication(rows, minimum=50):
    """Per target: lines and donors at depth, and donors whose two clones both reach it."""
    good = rows[(rows.context != 'iPSC_pool') & (rows.cells >= minimum)]
    table = good.groupby('target').agg(lines=('context', 'nunique'), donors=('donor', 'nunique'))
    clones = good.groupby(['target', 'donor']).context.nunique()
    table['donor_clone_pairs'] = clones[clones >= 2].groupby('target').size().reindex(table.index, fill_value=0)
    table['includes_kolf'] = (good.donor == KOLF21J_DONOR).groupby(good.target).any()
    return table


def group_depth(measurements, condition='basal'):
    """Deepest single-dataset measurement per group and target; Feng lines enter pooled."""
    keep = (measurements.condition == condition) & ((measurements.group != 'iPSC') | (measurements.context == 'iPSC_pool'))
    return measurements[keep].groupby(['group', 'target']).cells.max().unstack('group')


def depmap_similarity():
    """Spearman of each challenge context's control pseudobulk with DepMap profiles of source lines."""
    from vcc26.similarity import identify_context, load_depmap, pseudobulk_cpm_from_h5ad
    expr, meta = load_depmap()
    table = {}
    for context in ['A', 'B', 'C']:
        cpm, genes = pseudobulk_cpm_from_h5ad(DATA / f'challenge2026/context_{context}.h5ad')
        ranked = identify_context(cpm, genes, expr, meta, top=expr.height).to_pandas()
        ranked['name'] = ranked.StrippedCellLineName.str.upper()
        found = ranked.drop_duplicates('name').set_index('name').spearman
        table[context] = {source: round(float(found[name]), 4) if name in found else None
                          for source, name in DEPMAP_NAMES.items()}
        table[context]['best_match'] = f'{ranked.StrippedCellLineName.iloc[0]} {ranked.spearman.iloc[0]:.3f}'
    return pd.DataFrame(table)


def counts(series):
    return {str(k): int(v) for k, v in series.items()}


def main(out, census, jiang_dir, nadig_dir, similarity=True):
    out.mkdir(parents=True, exist_ok=True)
    measurements, inventory, inputs = [], [], {}
    for source in (replogle(), nadig(nadig_dir), vcc2025(), orion(census), feng(), jiang(jiang_dir)):
        for rows, row, identity in source:
            measurements.append(rows)
            inventory.append(row)
            inputs[row['dataset'] + ':' + row['context']] = identity
    measurements = pd.concat(measurements, ignore_index=True)
    inventory = pd.DataFrame(inventory)
    panel_path = DATA / 'challenge2026/pert_counts.csv'
    panel = pd.read_csv(panel_path).target_gene.astype(str)
    inputs['panel'] = file_identity(panel_path)
    report = {'code': file_identity(__file__), 'inputs': inputs}

    depth = group_depth(measurements)
    for k in THRESHOLDS:
        ok = (depth >= k).astype(int)
        (ok.T @ ok).to_csv(out / f'pairs_basal_min{k}.csv')
        coverage = ok.reindex(panel).fillna(0).astype(int)
        report[f'challenge_targets_by_group_count_min{k}'] = counts(coverage.sum(axis=1).value_counts().sort_index())
        report[f'challenge_targets_per_group_min{k}'] = counts(coverage.sum(axis=0))
        report[f'all_targets_in_ge2_groups_min{k}'] = int((ok.sum(axis=1) >= 2).sum())
        report[f'all_targets_in_ge3_groups_min{k}'] = int((ok.sum(axis=1) >= 3).sum())
    depth.reindex(panel).to_csv(out / 'challenge_depth_by_group.csv')
    challenge = depth.reindex(panel) >= 50
    report['challenge_backbone_min50'] = {
        'K562_and_HCT116': int((challenge['K562'] & challenge['HCT116']).sum()),
        'K562_or_HCT116': int((challenge['K562'] | challenge['HCT116']).sum()),
        'none_of_K562_HCT116_HEK293T': int((~challenge[['K562', 'HCT116', 'HEK293T']].any(axis=1)).sum())}
    essential = depth.reindex(columns=['K562', 'RPE1', 'HepG2', 'Jurkat']) >= 50
    report['essential_library_paired_min50'] = {'all_four': int(essential.all(axis=1).sum()),
                                                 'at_least_three': int((essential.sum(axis=1) >= 3).sum()),
                                                 'Jurkat_and_K562': int((essential.Jurkat & essential.K562).sum())}

    feng_rows = measurements[measurements.study == 'Feng2026']
    for screen in FENG:
        table = clone_replication(feng_rows[feng_rows.dataset == f'feng_{screen}'])
        table.to_csv(out / f'feng_{screen}_replication_min50.csv')
        report[f'feng_{screen}_min50'] = {'targets_ge10_lines': int((table.lines >= 10).sum()),
                                          'targets_ge5_donor_clone_pairs': int((table.donor_clone_pairs >= 5).sum()),
                                          'targets_any_donor_clone_pair': int((table.donor_clone_pairs >= 1).sum()),
                                          'targets_with_kolf_at_depth': int(table.includes_kolf.sum()),
                                          'challenge_targets': sorted(set(table.index) & set(panel))}

    jiang_rows = measurements[measurements.study == 'Jiang2025']
    for condition, part in jiang_rows.groupby('condition'):
        cells = part.pivot_table(index='target', columns='context', values='cells', aggfunc='max')
        replicates = part.pivot_table(index='target', columns='context', values='replicates', aggfunc='max')
        report[f'jiang_{condition}'] = {
            'regulators': int(len(cells)), 'lines': sorted(cells.columns),
            'median_cells_per_regulator_line': float(np.nanmedian(cells.to_numpy())),
            'regulators_ge50_all_lines': int((cells >= 50).all(axis=1).sum()),
            'regulators_ge100_all_lines': int((cells >= 100).all(axis=1).sum()),
            'regulators_both_replicates_all_lines': int((replicates >= 2).all(axis=1).sum()),
            'control_cells_per_line': counts(inventory[(inventory.study == 'Jiang2025') & (inventory.condition == condition)]
                                             .set_index('context').control_cells)}
    report['jiang_challenge_regulators'] = sorted(set(jiang_rows.target) & set(panel))

    # The same or a related context measured by a different study or condition, at >= 50 cells in both.
    shift = {}
    for label, group, line in [('K562_Replogle_basal_vs_Jiang_K562_stimulated', 'K562', 'K562'),
                               ('HCT116_Orion_basal_vs_Jiang_HT29_stimulated', 'HCT116', 'HT29')]:
        stimulated = jiang_rows[jiang_rows.context == line].groupby('target').cells.max()
        shift[label] = int(((depth[group].reindex(stimulated.index) >= 50) & (stimulated >= 50)).sum())
    shift['H1_Arc_vs_iPSC_Feng_basal'] = int(((depth['H1'] >= 50) & (depth['iPSC'] >= 50)).sum())
    report['study_shift_pairs_min50'] = shift

    if similarity:
        table = depmap_similarity()
        table.to_csv(out / 'depmap_similarity.csv')
        report['depmap_spearman'] = table.to_dict()

    measurements.to_parquet(out / 'measurements.parquet', index=False)
    inventory.to_csv(out / 'inventory.csv', index=False)
    atomic_json(out / 'summary.json', report)
    with pd.option_context('display.width', 250, 'display.max_columns', 30, 'display.max_colwidth', 40):
        print(inventory[['dataset', 'context', 'condition', 'cells', 'control_cells', 'targets', 'median_cells_per_target',
                         'targets_ge50', 'median_batches_per_target', 'median_guides_per_target', 'counts_local']]
              .to_string(index=False))
        for k in THRESHOLDS:
            print(f'\nShared unstimulated targets, >= {k} cells in both groups:')
            print(pd.read_csv(out / f'pairs_basal_min{k}.csv', index_col=0).to_string())
        if similarity:
            print('\nDepMap Spearman, challenge context vs source line:')
            print(table.to_string())
    for key, value in report.items():
        if key not in ('inputs', 'code', 'depmap_spearman'):
            print(key, value)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=OUT)
    p.add_argument('--census', type=Path, default=OUT / 'orion_census.parquet')
    p.add_argument('--jiang', type=Path, default=OUT / 'jiang')
    p.add_argument('--nadig', type=Path, default=OUT / 'nadig')
    p.add_argument('--no-similarity', action='store_true')
    a = p.parse_args()
    main(a.out, a.census, a.jiang, a.nadig, similarity=not a.no_similarity)
