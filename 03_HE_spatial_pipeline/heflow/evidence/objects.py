"""独立核形态和配准置信度评估，保留每一个原始注释对象。"""
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd

from heflow.registration.section import cli,rows,finish
from heflow.evidence.nuclei import detect,link
from heflow.registration.landmarks import evaluate,sample_field

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--zoom',type=Path,required=True)
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
out=args.output_dir/sm
out.mkdir()
root=args.zoom/sm
print('Nuclear morphology',sm)
cv.setNumThreads(1)
a,params=detect(*(np.load(root/(k+'.npy'),mmap_mode='r') for k in ('dapi','slice','he')),
                green=job.get('he_signal')=='green')
print('DAPI peaks',len(a))
df=pd.read_csv(Path(job['mol'])/'molecules.csv.gz',low_memory=False)
m=link(df,a)
x,y=df.x_um.to_numpy(),df.y_um.to_numpy()
for channel in ['he','if']:
    r=dict(np.load(Path(job['reg'])/(channel+'_grid.npz')))
    start,step=r['first'],r['grid_step']
    nx=np.clip(np.rint((x-start)/step).astype(int),0,r['ncc'].shape[1]-1)
    ny=np.clip(np.rint((y-start)/step).astype(int),0,r['ncc'].shape[0]-1)
    for name in ['ncc','margin','error_um','clear','jacobian_ratio']:
        m[channel+'_'+name]=r[name][ny,nx]
    near=sample_field(r['dist_verified_um'],x,y,start,step)
    m[channel+'_dist_verified_um']=near
    m[channel+'_regional']=(near<89)&(m[channel+'_jacobian_ratio'].between(.70,1.35))
    if channel=='he':
        xy=evaluate(r['affine_um'],r['field'],x,y,start,step)
        m['he_x_px']=xy[:,0]/.12-.5
        m['he_y_px']=xy[:,1]/.12-.5
        m['scan']=job['scan']
m['paired_nucleus']=m.dapi_link&m.he_clear&m.near_he_supported
# 计数精度仅为有限读数的描述，Wilson 区间不覆盖处理偏差。
z=1.959964
n=df.totalRNA
v=df.rbRNA/n
mu=(v+z*z/(2*n))/(1+z*z/n)
half=z*np.sqrt(v*(1-v)/n+z*z/(4*n*n))/(1+z*z/n)
m['te_wilson_low']=np.maximum(mu-half,0)
m['te_wilson_high']=np.minimum(mu+half,1)
m['rna_compact']=(df.rna_centroid_shift_um<=4.5)&(df.rna_far10_fraction<.25)
m['adequate_rna']=(df.totalRNA>=100)&(df.genes>=50)&m.rna_compact
m['te_precision']=m.adequate_rna&(df.rbRNA>=20)&(df.rb_genes>=10)&(half<=.08)
m['unique_cell_id']=df.unique_cell_id
a.to_csv(out/'nuclei.csv.gz',index=False,float_format='%.7g',compression={'method':'gzip','compresslevel':2})
m.to_csv(out/'object_support.csv.gz',index=False,float_format='%.8g',compression={'method':'gzip','compresslevel':2})
finish(args,dict(sample_id=sm,n=len(df),peaks=len(a),coherent=int(a.coherent.sum()),
                 within=float(m.center_near_nucleus.mean()),shift=float(m.near_shift24.mean()),
                 linked=float(m.dapi_link.mean()),unique=float(m.single_link.mean()),
                 confirmed=float(m.paired_nucleus.mean()),usable=float((m.paired_nucleus&m.adequate_rna).mean()),
                 **params))
