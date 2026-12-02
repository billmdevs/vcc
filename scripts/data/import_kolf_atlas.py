"""Stream public uncompressed CSC raw counts into a compact KOLF atlas.

Downloads contiguous ranges of HDF5 chunks, not the 189 GB source file. Source
metadata and raw-count chunk layout are read by h5py; direct reads are permitted
only for uncompressed, unfiltered numeric chunks. Completed column batches are
resumable. No response-based target/guide selection is applied here.
"""
from vcc26.paths import DATA_ROOT
import argparse
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
import io
import os
import json
from pathlib import Path
import time
import threading

import h5py
import numpy as np
import pandas as pd
import requests
import scipy.sparse as sp

from vcc26.challenge import axis
from vcc26.provenance import atomic_json, complete, file_identity

URL='https://ndownloader.figshare.com/files/64650261'
SIZE=189393177972


# Figshare signs these URLs for only 10 seconds. Keep reuse shorter than that;
# retry expired responses via the public redirect, never cache them for minutes.
_DOWNLOAD_URL=None
_DOWNLOAD_AT=0.0
_URL_LOCK=threading.Lock()
_HTTP=threading.local()


def session():
    if not hasattr(_HTTP,'session'):_HTTP.session=requests.Session()
    return _HTTP.session


def download_url():
    global _DOWNLOAD_URL,_DOWNLOAD_AT
    with _URL_LOCK:
        if _DOWNLOAD_URL is None or time.monotonic()-_DOWNLOAD_AT>3:
            with session().get(URL,headers={'Range':'bytes=0-0'},stream=True,timeout=(20,120)) as r:
                r.raise_for_status()
                if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes 0-0/{SIZE}' or len(r.content)!=1:
                    raise IOError('Could not resolve bounded public download')
                _DOWNLOAD_URL=r.url;_DOWNLOAD_AT=time.monotonic()
        return _DOWNLOAD_URL


def fetch_one(start,stop):
    global _DOWNLOAD_URL
    for attempt in range(5):
        try:
            with session().get(download_url(),headers={'Range':f'bytes={start}-{stop-1}'},stream=True,timeout=(20,120)) as r:
                if r.status_code in (401,403):
                    with _URL_LOCK:_DOWNLOAD_URL=None
                r.raise_for_status()
                if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{stop-1}/{SIZE}':
                    raise IOError('Server did not return the requested file range')
                value=r.content
            if len(value)!=stop-start:raise IOError('Truncated range')
            return value
        except (requests.RequestException,IOError):
            if attempt==4:raise
            time.sleep(min(2**attempt,8))


def fetch(start,stop):
    # Parallel contiguous public range reads increase throughput without keeping
    # raw counts on disk. Small HDF5 metadata reads stay on one connection.
    step=8<<20
    if stop-start<=step:return fetch_one(start,stop)
    spans=[(i,min(i+step,stop)) for i in range(start,stop,step)]
    with ThreadPoolExecutor(max_workers=6) as pool:
        parts=list(pool.map(lambda pair:fetch_one(*pair),spans))
    return b''.join(parts)


class MetadataFile(io.RawIOBase):
    def __init__(self):
        self.pos=0;self.cache=OrderedDict();self.fetched=0
        self.disk=DATA_ROOT/'corpora/kolf2026/hdf_metadata_64650261'
        self.disk.mkdir(parents=True,exist_ok=True)
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,offset,whence=0):
        self.pos=({0:0,1:self.pos,2:SIZE}[whence]+offset);return self.pos
    def readinto(self,buffer):
        n=min(len(buffer),max(SIZE-self.pos,0));done=0;block=65536
        while done<n:
            key,offset=divmod(self.pos,block)
            if key not in self.cache:
                path=self.disk/f'{key:012d}.bin';expected=min(block,SIZE-key*block)
                if path.exists() and path.stat().st_size==expected:
                    value=path.read_bytes()
                else:
                    value=fetch(key*block,min((key+1)*block,SIZE));self.fetched+=len(value)
                    temporary=path.with_suffix(f'.{os.getpid()}.partial');temporary.write_bytes(value);temporary.replace(path)
                self.cache[key]=value
                # Mid-file chunk-index traversal exceeds the original 128 MiB
                # cache. Keep 2 GiB and persist blocks across resumptions/readers.
                while len(self.cache)>32768:self.cache.popitem(last=False)
            part=self.cache[key][offset:offset+n-done];buffer[done:done+len(part)]=part
            done+=len(part);self.pos+=len(part)
        return done


def plan(dataset,start,stop):
    if dataset.ndim!=1 or dataset.compression is not None or dataset.scaleoffset is not None or dataset.shuffle or dataset.fletcher32:
        raise ValueError('Direct reader only supports unfiltered one-dimensional chunks')
    if not dataset.chunks:raise ValueError('Chunked dataset required')
    step=dataset.chunks[0]
    infos=[dataset.id.get_chunk_info_by_coord((i*step,)) for i in range(start//step,(stop+step-1)//step)]
    if any(i.filter_mask!=0 or i.byte_offset is None for i in infos):raise ValueError('Unexpected chunk filter/layout')
    return dict(start=start,stop=stop,step=step,first=start//step,infos=infos,dtype=dataset.dtype)


def read_plan(p):
    if p['start']==p['stop']:return np.array([],dtype=p['dtype']),0
    infos=p['infos'];lo=min(i.byte_offset for i in infos);hi=max(i.byte_offset+i.size for i in infos)
    # Keep unrelated intervening data from accidentally turning a range into a
    # whole-file download. Ordinary HDF5 B-tree gaps are tiny.
    if hi-lo>sum(i.size for i in infos)*1.15+1048576:raise ValueError('Noncontiguous physical chunks')
    raw=fetch(lo,hi)
    chunks=[np.frombuffer(raw,dtype=p['dtype'],count=i.size//p['dtype'].itemsize,offset=i.byte_offset-lo) for i in infos]
    array=np.concatenate(chunks)
    offset=p['start']-p['first']*p['step']
    return array[offset:offset+p['stop']-p['start']].copy(),len(raw)


def main(args):
    root=args.out;root.mkdir(parents=True,exist_ok=True)
    if (root/'complete.json').exists():
        print('Already complete',root,flush=True);return
    started=time.time();remote=MetadataFile()
    with h5py.File(remote,'r') as f,ThreadPoolExecutor(max_workers=2) as pool:
        x=f['layers/counts'];shape=tuple(x.attrs['shape']);genes=f['var/_index'].asstr()[:]
        categories=f['obs/gene_target/categories'].asstr()[:];codes=f['obs/gene_target/codes'][:].astype('int32')
        if np.any(codes<0):raise ValueError('Missing target assignments require explicit handling')
        targets=np.array(['non-targeting' if t=='NTC' else t for t in categories])
        if len(set(targets))!=len(targets):raise ValueError('Duplicated canonical targets')
        k=len(targets);rng=np.random.default_rng(20261001);half=rng.integers(0,2,len(codes),dtype='int32')
        labels=half*k+codes;cells=np.bincount(labels,minlength=2*k).reshape(2,k)
        ci=np.flatnonzero(targets=='non-targeting')
        if len(ci)!=1:raise ValueError('Expected exactly one control label')
        control_rows=np.flatnonzero(codes==ci[0]);control_rows=np.sort(rng.choice(control_rows,min(20000,len(control_rows)),replace=False))
        control_lookup=np.full(len(codes),-1,dtype='int32');control_lookup[control_rows]=np.arange(len(control_rows))
        fullaxis=axis();lookup={g:i for i,g in enumerate(fullaxis)};mapping=np.array([lookup.get(g,-1) for g in genes])
        matched=mapping>=0
        if len(set(mapping[matched]))!=matched.sum():raise ValueError('Duplicate mapped gene symbols')
        measured=np.zeros(len(fullaxis),bool);measured[mapping[matched]]=True
        ptr=x['indptr'][:];path=root/'sums.npy'
        sums=np.lib.format.open_memmap(path,mode='r+' if path.exists() else 'w+',dtype='float64',shape=(2,k,len(fullaxis)),fortran_order=True)
        np.save(root/'measured.npy',measured)
        np.savez(root/'cell_metadata.npz',target_codes=codes,target_categories=targets,half=half,control_rows=control_rows)
        (root/'batches').mkdir(exist_ok=True)
        print(json.dumps(dict(cells=int(shape[0]),source_genes=int(shape[1]),targets=k-1,measured_genes=int(measured.sum()),controls=len(control_rows),stored_nonzero=int(ptr[-1]))),flush=True)
        totalbytes=0;validation=[]
        for start in range(0,len(genes),args.batch_genes):
            stop=min(start+args.batch_genes,len(genes));batch=root/'batches'/f'{start:05d}'
            if batch.with_suffix('.json').exists():continue
            p0,p1=int(ptr[start]),int(ptr[stop]);width=stop-start
            if p0==p1:
                data=np.array([],np.float32);rows=np.array([],np.int64)
            else:
                data_plan=plan(x['data'],p0,p1);index_plan=plan(x['indices'],p0,p1)
                fd=pool.submit(read_plan,data_plan);fi=pool.submit(read_plan,index_plan)
                data,bd=fd.result();rows,bi=fi.result();totalbytes+=bd+bi
                if not np.isfinite(data).all() or np.any(data<0) or np.any(data!=np.floor(data)):raise ValueError('Non-count data')
                if rows.min()<0 or rows.max()>=len(codes):raise ValueError('Invalid cell indices')
            outcol=[];outrow=[];outdata=[]
            for j in range(start,stop):
                lo,hi=int(ptr[j])-p0,int(ptr[j+1])-p0
                if mapping[j]<0:continue
                rr=rows[lo:hi];dd=data[lo:hi]
                sums[:,:,mapping[j]]=np.bincount(labels[rr],weights=dd,minlength=2*k).reshape(2,k)
                cr=control_lookup[rr];ok=cr>=0
                outrow.append(cr[ok]);outcol.append(np.full(ok.sum(),mapping[j],dtype='int32'));outdata.append(dd[ok])
                if len(validation)<4 and len(dd)>0:
                    # Compare direct HTTP decoding with h5py's independent reader.
                    end=min(p0+lo+1000,p0+hi)
                    np.testing.assert_array_equal(dd[:end-(p0+lo)],x['data'][p0+lo:end])
                    np.testing.assert_array_equal(rr[:end-(p0+lo)],x['indices'][p0+lo:end])
                    validation.append(dict(gene=str(genes[j]),entries=end-(p0+lo)))
            sums.flush()
            if outdata:
                cm=sp.coo_matrix((np.concatenate(outdata),(np.concatenate(outrow),np.concatenate(outcol))),shape=(len(control_rows),len(fullaxis))).tocsr()
            else:cm=sp.csr_matrix((len(control_rows),len(fullaxis)),dtype='float32')
            sp.save_npz(batch.with_suffix('.npz'),cm)
            atomic_json(batch.with_suffix('.json'),dict(start=start,stop=stop,nonzero=p1-p0,validation=validation,download_bytes=totalbytes))
            print(f'genes {stop}/{len(genes)}; fetched {totalbytes/1e9:.2f} GB; metadata {remote.fetched/1e6:.1f} MB; {time.time()-started:.0f}s',flush=True)
            if args.max_batches and (start//args.batch_genes+1)>=args.max_batches:
                print('Pilot stopped after requested batches; atlas NOT marked complete',flush=True);return
        control=sp.csr_matrix((len(control_rows),len(fullaxis)),dtype='float32')
        for b in sorted((root/'batches').glob('*.npz')):control+=sp.load_npz(b)
        sp.save_npz(root/'controls.npz',control)
        table=pd.DataFrame(dict(target=targets,cells_a=cells[0],cells_b=cells[1],umi_a=np.asarray(sums[0]).sum(1),umi_b=np.asarray(sums[1]).sum(1)))
        table.to_csv(root/'targets.csv',index=False)
        complete(root/'complete.json',dict(source=URL,remote_bytes=SIZE,raw_layer='counts',license='CC BY 4.0',script=file_identity(__file__),split='random cells, not independent guides or studies',context='KOLF2.1J (group with kolf donor in Feng)'),[root/n for n in ['sums.npy','targets.csv','measured.npy','controls.npz']],cells=int(shape[0]),targets=k-1,measured_genes=int(measured.sum()),seconds=time.time()-started)
        print('COMPLETE',root,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=DATA_ROOT/'atlas/kolf2026');p.add_argument('--batch-genes',type=int,default=64);p.add_argument('--max-batches',type=int,default=0);main(p.parse_args())
