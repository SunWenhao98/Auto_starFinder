"""从分割前的解码点建立连续空间统计。按最近的可用 FOV 中心切去拼接重叠。"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

BIN_PX=160
UM_PER_PX=.142
FOV_PX=2048
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input_dir',type=Path,required=True)
p.add_argument('--output_dir',type=Path,required=True)
p.add_argument('--molecular_dir',type=Path,required=True)
args=p.parse_args()
job, = list(csv.DictReader((args.input_dir/'molecular.csv').open()))
sm=job['sample_id']
info=next(i for i in csv.DictReader((args.input_dir/'seq.csv').open()) if i['sample_id']==sm)
out=args.output_dir/sm
out.mkdir()
panels={r['program']:set(r['genes'].split()) for r in csv.DictReader((args.input_dir/'panels.csv').open())}
src=Path(job['position_dir'])
geom=json.loads((Path(info['ref_dapi']).parent/f'joint_{info["reference_round"]}_refDAPI_canvas.json').read_text())
mol=args.molecular_dir
tiles=pd.read_csv(mol/sm/'tiles.csv')
shape=tuple(np.ceil(np.array(geom['canvas_shape_yx'])/BIN_PX).astype(int))
origins=tiles[['x0_px','y0_px']].to_numpy()
n=int(np.prod(shape))
bin_values={k:np.zeros(n,dtype='int32') for k in ['total','rb','saturated',*panels]}
print(sm,'FOVs',len(tiles),'shape',shape,'source',job['point_file'])
# 使用等面积子像素估计每个 bin 的已测面积，不把无测序覆盖当作零表达。
fine=8
h,w=shape
footprint=np.zeros((h*fine,w*fine),dtype=bool)
records=[]
for i,r in enumerate(tiles.itertuples()):
    if i%40==0:
        print('FOV',i+1,r.filename)
    pos=Path(r.filename).stem
    folder=src/pos
    log=folder/'log'/('log_globalDecode_'+pos+job['log_suffix'])
    text=log.read_text(errors='replace') if log.exists() else ''
    qc=re.search(r'\[(\d+) / (\d+)\] percent of reads are below score thresh',text)
    strict=re.search(r'\[(\d+) / (\d+)\] percent of good reads are in codebook',text)
    n_qc,n_spots=map(int,qc.groups()) if qc else (np.nan,np.nan)
    strict_n,valid_n=map(int,strict.groups()) if strict else (np.nan,np.nan)
    # 部分零匹配 FOV 只有 x,y,z,Gene 表头。保留这些 FOV 的真实覆盖和失败率。
    points=pd.read_csv(folder/job['point_file'],usecols=lambda col:col in ('x','y','intensity','Gene'),
                       dtype={'Gene':'category','x':float,'y':float})
    x=points.x.to_numpy()-.5
    y=points.y.to_numpy()-.5
    keep=np.ones(len(points),bool)
    offset=origins-origins[i]
    near=np.flatnonzero((np.abs(offset).max(1)<FOV_PX)&(np.arange(len(tiles))!=i))
    # 只比较重叠点。用距离平方之差，等距时归前一个 FOV。
    for j in near:
        dx,dy=offset[j]
        ix=np.flatnonzero((x>=dx)&(y>=dy)&(x<dx+FOV_PX)&(y<dy+FOV_PX))
        diff=2*((x[ix]-FOV_PX/2)*dx+(y[ix]-FOV_PX/2)*dy)-dx*dx-dy*dy
        keep[ix[diff>0 if j>i else diff>=0]]=False
    xmin,ymin=origins[i]
    x0,y0=np.ceil(origins[i]*fine/BIN_PX-.5).astype(int)
    x1,y1=np.ceil((origins[i]+FOV_PX)*fine/BIN_PX-.5).astype(int)
    footprint[max(0,y0):y1,max(0,x0):x1]=True
    ix=((x[keep]+xmin)//BIN_PX).astype(int)
    iy=((y[keep]+ymin)//BIN_PX).astype(int)
    key=np.ravel_multi_index((iy,ix),shape,mode='clip')
    cats=points.Gene.cat.categories
    k=points.Gene.cat.codes.to_numpy()[keep]
    gene=cats.str.rsplit('_',n=1).str[0]
    rb=cats.str.endswith('_rbRNA')[k]
    sat=points.intensity.to_numpy()[keep]>=255 if len(points) else np.zeros(0,dtype=bool)
    for name,inds in [('total',key),('rb',key[rb]),('saturated',key[sat])]:
        bin_values[name]+=np.bincount(inds,minlength=n).astype(np.int32)
    for name,targets in panels.items():
        sub=gene.isin(targets)[k]
        bin_values[name]+=np.bincount(key[sub],minlength=n).astype(np.int32)
    records.append(dict(sample_id=sm,tile=int(r.tile),x0_px=xmin,y0_px=ymin,spots=n_spots,qc_pass=n_qc,
                        score_reject=1-n_qc/n_spots if n_spots else np.nan,codebook_n=strict_n,
                        codebook_fraction=strict_n/valid_n if valid_n else np.nan,raw_points=len(points),
                        owned_points=len(key),owned_rb=int(rb.sum()),n_saturated=int(sat.sum())))
fov=pd.DataFrame(records)
fov.to_csv(out/'decoding.csv',index=False)
area=footprint.reshape(h,fine,w,fine).mean(axis=(1,3))
np.savez_compressed(out/'grid.npz',bin_um=BIN_PX*UM_PER_PX,bin_px=BIN_PX,covered=area,
                    **{k:v.reshape(shape) for k,v in bin_values.items()})
res=dict(sample_id=sm,n_positions=len(fov),n_missing_log=int(fov.spots.isna().sum()),
         n_disagree=int((fov.codebook_n.notna()&(fov.codebook_n!=fov.raw_points)).sum()),
         input_points=int(fov.raw_points.sum()),owned=int(fov.owned_points.sum()),
         owned_rb=int(fov.owned_rb.sum()),bin_um=BIN_PX*UM_PER_PX,subdivision=fine)
with (args.output_dir/'summary.json').open('x') as f:
    json.dump(res,f,indent=2)
print('Completed',res)
