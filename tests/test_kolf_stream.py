"""Verify HTTP-decoded HDF5 chunks against h5py, including partial boundaries."""
import importlib.util
from pathlib import Path
import h5py
import numpy as np
import pytest

spec=importlib.util.spec_from_file_location('kolf_stream',Path(__file__).parents[1]/'scripts/data/import_kolf_atlas.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)

@pytest.mark.parametrize('dtype',['float32','int64'])
def test_raw_chunk_ranges_match_h5py(tmp_path,monkeypatch,dtype):
    path=tmp_path/'test.h5';values=np.arange(1007,dtype=dtype)
    with h5py.File(path,'w') as f:
        f.create_dataset('counts',data=values,chunks=(61,))
        f.create_dataset('unrelated',data=np.ones(29))
    payload=path.read_bytes()
    monkeypatch.setattr(module,'fetch',lambda start,stop:payload[start:stop])
    with h5py.File(path) as f:
        for start,stop in [(0,1),(7,43),(60,125),(55,1007),(1006,1007)]:
            result,_=module.read_plan(module.plan(f['counts'],start,stop))
            np.testing.assert_array_equal(result,f['counts'][start:stop])

def test_filtered_chunks_rejected(tmp_path):
    with h5py.File(tmp_path/'compressed.h5','w') as f:
        d=f.create_dataset('counts',data=np.arange(100),compression='gzip')
        with pytest.raises(ValueError,match='unfiltered'):module.plan(d,0,50)


def test_server_ignoring_ranges_is_rejected_before_body_read(monkeypatch):
    class Response:
        status_code=200
        headers={}
        def __enter__(self):return self
        def __exit__(self,*args):return False
        def raise_for_status(self):pass
        @property
        def content(self):raise AssertionError('Must not read an unbounded source body')
    class HTTP:
        def get(self,*args,**kwargs):
            assert kwargs['stream'] is True
            return Response()
    monkeypatch.setattr(module,'_DOWNLOAD_URL',None)
    monkeypatch.setattr(module,'session',lambda:HTTP())
    with pytest.raises(IOError,match='bounded public download'):
        module.download_url()


def test_expired_signed_url_is_resolved_again(monkeypatch):
    import requests
    calls=[]
    class Response:
        def __init__(self,status,content_range,content,url):
            self.status_code=status;self.headers={'Content-Range':content_range};self.content=content;self.url=url
        def __enter__(self):return self
        def __exit__(self,*args):return False
        def raise_for_status(self):
            if self.status_code>=400:raise requests.HTTPError('expired public URL')
    class HTTP:
        def get(self,url,**kwargs):
            assert kwargs['stream'] is True
            calls.append(url)
            if url=='expired':return Response(403,'',b'','expired')
            if url==module.URL:return Response(206,f'bytes 0-0/{module.SIZE}',b'x','fresh')
            return Response(206,f'bytes 7-9/{module.SIZE}',b'abc','fresh')
    monkeypatch.setattr(module,'session',lambda:HTTP())
    monkeypatch.setattr(module,'_DOWNLOAD_URL','expired')
    monkeypatch.setattr(module,'_DOWNLOAD_AT',100.)
    monkeypatch.setattr(module.time,'monotonic',lambda:101.)
    monkeypatch.setattr(module.time,'sleep',lambda delay:None)
    assert module.fetch_one(7,10)==b'abc'
    assert calls==['expired',module.URL,'fresh']


def test_complete_atlas_preserves_counts_and_control_rows(tmp_path,monkeypatch):
    """Exercise finalization too: a stream that stops at valid chunks is not an atlas."""
    import argparse
    import io
    import json
    import pandas as pd
    import scipy.sparse as sp
    source=tmp_path/'source.h5'
    values=np.array([[3,1,0,4],[2,0,1,2],[0,3,2,1],[1,0,3,2],
                     [2,1,1,0],[1,2,0,3]],dtype=np.float32)
    codes=np.array([0,1,2,0,1,2],dtype=np.int32)
    matrix=sp.csc_matrix(values)
    text=h5py.string_dtype('utf-8')
    with h5py.File(source,'w') as f:
        x=f.create_group('layers/counts');x.attrs['shape']=values.shape
        for name,arr in [('data',matrix.data),('indices',matrix.indices),('indptr',matrix.indptr)]:
            x.create_dataset(name,data=arr,chunks=(min(5,len(arr)),))
        f.create_dataset('var/_index',data=np.array(['A','B','C','extra'],object),dtype=text)
        f.create_dataset('obs/gene_target/categories',data=np.array(['NTC','A','B'],object),dtype=text)
        f.create_dataset('obs/gene_target/codes',data=codes)
    payload=source.read_bytes()
    class LocalMetadata(io.BytesIO):
        fetched=0
        def __init__(self):super().__init__(payload)
    monkeypatch.setattr(module,'MetadataFile',LocalMetadata)
    monkeypatch.setattr(module,'fetch',lambda start,stop:payload[start:stop])
    monkeypatch.setattr(module,'axis',lambda:np.array(['C','A','B','absent']))
    out=tmp_path/'atlas'
    module.main(argparse.Namespace(out=out,batch_genes=2,max_batches=0))
    assert json.loads((out/'complete.json').read_text())['status']=='complete'
    sums=np.load(out/'sums.npy').sum(0)
    for t in range(3):
        np.testing.assert_array_equal(sums[t],[values[codes==t,2].sum(),values[codes==t,0].sum(),values[codes==t,1].sum(),0])
    np.testing.assert_array_equal(sp.load_npz(out/'controls.npz').toarray(),np.c_[values[codes==0][:,[2,0,1]],np.zeros(2)])
    np.testing.assert_array_equal(np.load(out/'measured.npy'),[True,True,True,False])
    table=pd.read_csv(out/'targets.csv');assert list(table.target)==['non-targeting','A','B']
    np.testing.assert_array_equal(table.cells_a+table.cells_b,[2,2,2])
