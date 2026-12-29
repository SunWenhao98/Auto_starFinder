"""定位外边界，比较同一病灶不同弧段的细胞密度、核方向、缺氧与形态。"""
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd

from heflow.pathology.contours import anatomy,white_margin,boundary_maps,occupancy
from heflow.pathology.domains import MM2,read_maps
from heflow.evidence.mapdata import G,blur
from heflow.registration.section import cli,rows,finish,put

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--sources',type=Path,required=True)
p.add_argument('--screen',type=Path,required=True)
p.add_argument('--lesions',type=Path,required=True)
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
info=next(j for j in rows(args.input_dir/'seq.csv') if j['sample_id']==sm)
out=args.output_dir/sm
out.mkdir()
v,m,r=read_maps(args.sources,sm)
s=dict(np.load(args.screen/sm/'screen.npz'))
decisions=[d for d in rows(args.lesions) if d['sample_id']==sm]
print(sm,decisions)
c=anatomy(v,s,decisions)
c.update(white_margin(v,s,info['tissue_source']=='Tumor'))
if c['core'].any():
    c.update(occupancy(args.sources/'zoom'/sm,s['tissue'].shape,job['he_signal']=='green'))
    a=boundary_maps(v,m,r,s,c)
    c.update(a)
    d=c['dist40']
    mask=c['edge']
    y,x=np.where(mask)
    f=pd.DataFrame(dict(sample_id=sm,x=(x+.5)*G,y=(y+.5)*G,d=d[mask],rel=s['level'][mask],
                        hx=s['hypoxia'][mask],ca=np.where(v['if_ok'],v['ca9_mean'],np.nan)[mask],
                        my=s['stress_my_density'][mask],mh=s['hyp_mal_density'][mask],
                        malign=s['mal_prop'][mask],mac=s['mac'][mask],cover=s['area_support'][mask]))
    for name,val in a.items():
        f[name]=val[mask]
    f.to_csv(out/'edge.csv',index=False,float_format='%.5g')
    h,w=d.shape
    size=(w*4,h*4)
    he=np.load(Path(job['reg'])/'aligned_he.npy',mmap_mode='r')
    im=cv.resize(he,size,interpolation=cv.INTER_AREA)
    def draw(a,cut,high):
        arr=np.clip((a-cut)/max(high-cut,1e-6)*255,0,255).astype('uint8')
        arr=cv.applyColorMap(arr,cv.COLORMAP_VIRIDIS)[:,:,::-1].copy()
        arr[~s['tissue']]=(44,56,65)
        return cv.resize(arr,size,interpolation=cv.INTER_LINEAR)
    ok=c['band_support']&c['tumor_support']&~c['vessel']
    mix=np.sqrt(c['hyper']*c['stain'])
    images=[im,draw(s['nuc_density'],0.,7600.),draw(s['hypoxia'],0.,max(np.percentile(s['hypoxia'][s['tissue']],99.),45.)),
            draw(np.where(ok,mix,np.where(mask,.5,0)),0.,1.7)]
    for im in images:
        for k in range(500,int(max(h,w)*G),500):
            at=round(k/G*4)
            cv.line(im,(at,0),(at,size[1]),(78,93,117),1)
            cv.line(im,(0,at),(size[0],at),(78,93,117),1)
        border=cv.resize((d<0).astype('uint8'),size,interpolation=cv.INTER_NEAREST)
        regions,_=cv.findContours(border,cv.RETR_EXTERNAL,cv.CHAIN_APPROX_SIMPLE)
        cv.drawContours(im,regions,-1,(255,143,23),2)
    put(out/'arc.jpg',np.vstack([np.hstack(images[:2]),np.hstack(images[2:])]),94)
np.savez_compressed(out/'bands.npz',**c)
finish(args,dict(sample_id=sm,mm2={k:float(np.count_nonzero(c[k])*MM2) for k in
                                   ['core25','core40','core55','le4','le10','le18','check']}))
