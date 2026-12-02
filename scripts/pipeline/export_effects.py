"""Freeze model inputs and export challenge effects; no submission is performed here."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse,json,numpy as np
from vcc26 import challenge
from vcc26.hybrid import HybridPredictor
from vcc26.atlas_predictor import AtlasPredictor
from vcc26.provenance import atomic_json,file_identity,source_identity,complete,cache_valid


def validate_effects(lfc, targets, genes):
    """Reject corrupt predictor output using the released bundle's dimensions."""
    expected = (len(targets), len(genes))
    if not np.isfinite(lfc).all() or lfc.shape != expected:
        raise ValueError(f"Invalid output effects: expected finite {expected}, got {lfc.shape}")


def export(config,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);data=DATA_ROOT
    inputs=[]
    if config.get('predictor')=='hybrid':
        for c in config.get('conditions',['Rest','Stim8hr','Stim48hr']):
            marker=data/f'campaign/20260911/tcell_de/{c}.complete.json';stored=json.loads(marker.read_text())
            if not cache_valid(marker,stored['identity']):raise ValueError(f'Invalid reference cache {marker}')
            inputs.append(file_identity(marker))
        inputs += [file_identity(data/f'signatures/{c}.de.parquet') for c in config['corpora']]
        if float(config.get('pool_weight',1.0))<1.:
            inputs.append(file_identity(data/'campaign/20260911/functional_prior/model.npz'))
            inputs += [file_identity(data/f'cache/corpus_matrix/{c}.json') for c in config['corpora']]
    else:raise NotImplementedError('Only reviewed hybrid configurations are enabled for submission export')
    implementation=source_identity([Path('src/vcc26')/s for s in ['hybrid.py','backbone/library.py','challenge.py','provenance.py','transfer.py']])
    identity=dict(config=config,inputs=inputs,implementation=implementation,script=file_identity(__file__),
                  controls=[file_identity(challenge.CHALLENGE/f'context_{c}.h5ad') for c in challenge.contexts()],
                  axis=file_identity(challenge.CHALLENGE/'gene_names.csv'),panel=file_identity(challenge.CHALLENGE/'pert_counts.csv'))
    if cache_valid(out/'complete.json',identity):return
    predictor=HybridPredictor(config);targets=challenge.panel();genes=challenge.axis();outputs=[];diagnostics={}
    for c in challenge.contexts():
        counts=challenge.controls(c);p=challenge.proportions(counts);lfc=predictor.predict(targets,p)
        validate_effects(lfc, targets, genes)
        dest=out/f'{c}.npz';np.savez(dest,targets=np.asarray(targets),genes=genes.astype(str),lfc=lfc.astype(np.float64));outputs.append(dest)
        diagnostics[c]=dict(nonzero=int(np.count_nonzero(lfc)),quantiles=np.quantile(lfc,[.001,.01,.5,.99,.999]).tolist())
        print('EXPORTED',c,diagnostics[c],flush=True)
    atomic_json(out/'config.json',dict(identity=identity,diagnostics=diagnostics));outputs.append(out/'config.json');complete(out/'complete.json',identity,outputs)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config',required=True);p.add_argument('--out',required=True);a=p.parse_args();export(json.loads(Path(a.config).read_text()),a.out)
