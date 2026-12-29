"""分块提取预定谱系面板的 totalRNA_raw。不取 rbRNA、空间坐标和缺氧分数。"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input_dir',type=Path,required=True)
p.add_argument('--output_dir',type=Path,required=True)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--panel',type=Path,required=True)
args=p.parse_args()
job, = list(csv.DictReader(args.analysis.open()))
sm=job['sample_id']
info=next(x for x in csv.DictReader((args.input_dir/'seq.csv').open()) if x['sample_id']==sm)
genes=sorted(set(g for d in csv.DictReader(args.panel.open()) for g in d['marker_genes'].split()))
out=args.output_dir/sm
out.mkdir()
print(sm,'Extracting marker counts',len(genes))
df=pd.read_csv(Path(job['mol'])/'molecules.csv.gz',usecols=['unique_cell_id','original_barcode','rough_celltype',
    'wnn_identity_final','wnn_identity_source','totalRNA','genes'])
with h5py.File(info['h5ad']) as f:
    ids=pd.Index(f['obs/original_barcode'].asstr()[:].astype('int64'))
    rows=ids.get_indexer(df.original_barcode)
    cols=pd.Index(f['var/gene'].asstr()[:]).get_indexer(genes)
    if min(rows.min(),cols.min())<0:
        raise ValueError('Incomplete cell or marker correspondence')
    layer=f['layers/totalRNA_raw']
    ptr=layer['indptr'][:]
    x=np.zeros((len(ids),len(cols)),dtype=np.int32)
    for i in range(0,len(ids),4096):
        stop=min(i+4096,len(ids))
        sl=slice(ptr[i],ptr[stop])
        a=csr_matrix((layer['data'][sl],layer['indices'][sl],ptr[i:stop+1]-ptr[i]),
                     shape=(stop-i,layer.attrs['shape'][1]))
        x[i:stop]=a[:,cols].toarray()
np.savez_compressed(out/'markers.npz',genes=genes,counts=x[rows],barcodes=df.original_barcode.to_numpy())
df.to_csv(out/'cells.csv.gz',index=False)
res=dict(sample_id=sm,n=len(df),panel_size=len(genes),marker_total=int(x[rows].sum()))
with (args.output_dir/'summary.json').open('x') as f:
    json.dump(res,f)
print('Completed',res)
