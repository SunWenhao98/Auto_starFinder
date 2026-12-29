"""筛查低转录与低核糖体结合 RNA 区、髓鞘和神经元程序，并导出候选成分。"""
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd

from heflow.pathology.domains import read_maps,screened,summarize_masks,MM2
from heflow.evidence.mapdata import data,G
from heflow.registration.section import cli,rows,finish,put,normalize

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--sources',type=Path,required=True)
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
out=args.output_dir/sm
out.mkdir()
print(sm,'Screening all spatial fields')
v,m,r=read_maps(args.sources,sm)
df,z=data(job,args.sources/'nuclei')
s=screened(v,m,r,z,df)
np.savez_compressed(out/'screen.npz',**s)
records=summarize_masks(sm,v,m,r,s)
cols=['sample_id','kind','component','area_mm2']
pd.DataFrame(records,columns=None if records else cols).to_csv(out/'components.csv',index=False,float_format='%.6g')
print(sm,'screened',len(records))
h,w=s['tissue'].shape
scale=min(5,1150/max(h,w))
size=round(w*scale),round(h*scale)
he=np.load(Path(job['reg'])/'aligned_he.npy',mmap_mode='r')
im=cv.resize(he,size,interpolation=cv.INTER_AREA)
c=np.clip(np.sqrt(np.minimum(s['bright_density'],7000)/7000)*240,0,255).astype('uint8')
nuc=cv.cvtColor(cv.resize(c,size),cv.COLOR_GRAY2RGB)
masks={'wm':(0,177,159),'gm':(187,90,253),'low':(255,130,23)}
for img in [im,nuc]:
    for i in range(500,int(max(h,w)*G),500):
        pos=round(i/G*scale)
        cv.line(img,(pos,0),(pos,size[1]),(59,85,119),1)
        cv.line(img,(0,pos),(size[0],pos),(59,85,119),1)
    img[cv.resize(s['gap'].astype('uint8'),size,interpolation=cv.INTER_NEAREST)>0]=[74,90,104]
    for k,color in masks.items():
        a=cv.resize((s[k]>0).astype('uint8'),size,interpolation=cv.INTER_NEAREST)
        borders,_=cv.findContours(a,cv.RETR_LIST,cv.CHAIN_APPROX_SIMPLE)
        cv.drawContours(img,borders,-1,color,1)
        for i in records:
            if i['kind']!=k or i['area_mm2']<.035:
                continue
            pos=(round(i['center_x_um']*scale/G)-6,round(i['center_y_um']*scale/G))
            for col,t in [((30,36,46),4),(color,2)]:
                cv.putText(img,str(i['component']),pos,cv.FONT_HERSHEY_SIMPLEX,.49,col,t,cv.LINE_AA)
put(out/'he.jpg',im,94)
put(out/'nuc.jpg',nuc,94)
finish(args,dict(sample_id=sm,n=len(df),n_valid=float(s['tissue'].sum()*MM2),n_gap=float(s['gap'].sum()*MM2),
                 components={k:int(s[k].max()) for k in ('low','low25','low55','wm','gm')},
                 n_reg=float(v['he_ok'][s['tissue']].mean())))
