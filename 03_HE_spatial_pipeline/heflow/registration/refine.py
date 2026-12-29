"""对明显非均匀形变的扫描独立追踪配准，不改动原始拟合。"""
import json
import os
from pathlib import Path

import cv2 as cv
import numpy as np

from heflow.registration.section import cli,rows,finish,put,thumbnail
from heflow.registration.landmarks import project,fit
from heflow.registration.nuclear import nuclear
from heflow.registration.local_fit import extend,SCHEDULE

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--overview',type=Path,required=True)
p.add_argument('--green',action='store_true',help='使用染色绿色通道的光密度，不改变 HE 显示')
p.add_argument('--dense',action='store_true',help='细化收缩或变形较大的样本，保持原留出窗口')
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
scan=job['scan']
orig=Path(job['reg'])
out=args.output_dir/orig.name
out.mkdir()
cv.setNumThreads(1)
with np.load(args.overview/(sm+'.npz')) as f:
    ref,step=f['image'],float(f['scale'])
with np.load(args.overview/(scan+'.npz')) as f:
    he,us=f['image'],float(f['scale'])
model=dict(np.load(orig/'he_grid.npz'))
print(sm,scan,'initial',int(model['clear'].sum()))
if args.green:
    # 常规蓝紫对比不足时，用绿通道获取同片局部纹理。
    template=he.copy()
    template[:,:,0]=he[:,:,1]
    template[:,:,2]=255
    reg,qc=fit(nuclear(ref,step),template,step,us,model['affine_um'])
    history=[]
    qc['train_stable_before']=int((~model['local_heldout']&model['clear']).sum())
    qc['train_stable_after']=int((~reg['local_heldout']&reg['clear']).sum())
else:
    reg,qc,history=extend(ref,he,step,us,model,SCHEDULE,args.dense)
np.savez(out/'he_grid.npz',**reg)
aligned=project(he,reg,ref.shape,step,us,bg=255)
np.save(out/'aligned_he.npy',aligned)
put(out/'he.jpg',thumbnail(aligned,1050))
mask=np.full((*reg['clear'].shape,3),[51,66,83],np.uint8)
mask[reg['dist_verified_um']<=116]=[193,153,71]
mask[reg['clear']]=[75,204,201]
put(out/'reg.png',cv.resize(mask,None,fx=8.,fy=8.,interpolation=cv.INTER_NEAREST))
for name in ['if_grid.npz','if_channels.npz','if.jpg','if_reg.png']:
    (out/name).symlink_to(os.path.relpath(orig/name,out))
info=json.loads((orig.parent/'summary.json').read_text())
finish(args,dict(sample_id=sm,scan=scan,he=qc,immuno=info['immuno'],step=step,original=str(orig),
                 original_he=info['he'],green=args.green,dense=args.dense,
                 schedule=[] if args.green else SCHEDULE,history=history))
