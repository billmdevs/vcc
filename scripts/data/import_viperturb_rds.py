"""Stream verified public Seurat RDS into inspectable disk-backed sparse arrays.

This stage does not guess target labels or conflate repeated controls across bins.
It preserves cell metadata and exports only raw `counts` dgCMatrix objects.
"""
from pathlib import Path
import argparse,json,time
import numpy as np
from vcc26.signatures.rds import read_rds,RObject,as_frame,strings,VEC

def walk(x,path='root'):
    if not isinstance(x,RObject):return
    yield path,x
    for k,v in x.attributes.items():
        yield from walk(v,path+'.'+str(k))
    if x.type==VEC:
        names=strings(x.attributes.get('names'))
        for i,v in enumerate(x.value):yield from walk(v,path+'/'+(names[i] if i<len(names) else str(i)))

def export(path,out):
    out.mkdir(parents=True,exist_ok=True)
    obj=read_rds(path,max_elements=100000,array_dir=out/'spool')
    nodes=list(walk(obj));summary=[];matrices=[]
    (out/'node_index.json').write_text(json.dumps([dict(path=k,classes=strings(v.attributes.get('class')),attributes=list(v.attributes)) for k,v in nodes if strings(v.attributes.get('class'))],indent=2))
    for loc,x in nodes:
        cls=strings(x.attributes.get('class'))
        if cls:summary.append(dict(path=loc,classes=cls,attributes=list(x.attributes)))
        if 'data.frame' in cls:
            frame=as_frame(x);name=loc.replace('/','_').replace('.','_')
            frame.to_parquet(out/f'{name}.parquet')
        if 'dgCMatrix' not in cls or 'counts' not in loc:continue
        slots=x.attributes;shape=slots['Dim'].value.tolist();names=slots['Dimnames'].value
        arrays={}
        for key in ['i','p','x']:
            arr=slots[key].value
            if isinstance(arr,np.memmap):arrays[key]=str(Path(arr.filename).resolve())
            else:
                fn=out/f'matrix_{len(matrices)}_{key}.npy';np.save(fn,arr);arrays[key]=str(fn.resolve())
        genes=strings(names[0]);cells=strings(names[1])
        if not genes or not cells:
            ancestors=[(k,v) for k,v in nodes if loc.startswith(k+'.') and 'Assay5' in strings(v.attributes.get('class'))]
            if not ancestors:raise ValueError(f'Missing matrix dimnames without Assay5 at {loc}')
            _,assay=max(ancestors,key=lambda kv:len(kv[0]))
            layer=loc.rsplit('/',1)[-1]
            def mapped_names(slot):
                logmap=assay.attributes[slot]
                dims=logmap.attributes['dim'].value
                dn=logmap.attributes['dimnames'].value
                labels=strings(dn[0]);layers=strings(dn[1])
                values=np.asarray(logmap.value).reshape(tuple(dims),order='F')
                j=layers.index(layer)
                return np.asarray(labels)[values[:,j]==1].tolist()
            genes=genes or mapped_names('features');cells=cells or mapped_names('cells')
        if len(genes)!=shape[0] or len(cells)!=shape[1]:raise ValueError(f'Axis lengths do not match counts at {loc}')
        np.savez_compressed(out/f'matrix_{len(matrices)}_axes.npz',genes=np.array(genes),cells=np.array(cells))
        matrices.append(dict(path=loc,shape=shape,arrays=arrays,axes=str((out/f'matrix_{len(matrices)}_axes.npz').resolve())))
    (out/'structure.json').write_text(json.dumps(summary,indent=2))
    if not matrices:raise ValueError('No named raw counts dgCMatrix found; inspect structure.json')
    (out/'matrices.json').write_text(json.dumps(matrices,indent=2))
    (out/'complete.json').write_text(json.dumps(dict(source=str(path),bytes=path.stat().st_size,matrices=len(matrices))))
    print(json.dumps(matrices),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--wait-seconds',type=int,default=0);a=p.parse_args()
    end=time.monotonic()+a.wait_seconds
    while not a.input.exists() and time.monotonic()<end:time.sleep(5)
    if not a.input.exists():raise FileNotFoundError(a.input)
    export(a.input,a.out)
