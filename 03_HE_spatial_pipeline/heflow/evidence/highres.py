"""按测序坐标投影 0.48 µm HE 金字塔，结合 DAPI MIP、单层和分割时使用的核图做坐标核对。"""
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd
import tifffile

from heflow.registration.section import cli,rows,finish,ome,ets,table
from heflow.registration.nuclear import apply
from heflow.registration.landmarks import project

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
out=args.output_dir/sm
out.mkdir()
reg=Path(job['reg'])
images, = rows(args.input_dir/'images.csv')
src=Path(images['refDAPI'])
print(sm,'Reading DAPI',src)
mip,unit,base_shape=ome(src,2)
sl=ome(images['refDAPI_z023'],2)[0]
step=unit*4
np.save(out/'dapi.npy',mip)
np.save(out/'slice.npy',sl)
# 使用真实分割核投影独立检查 tile 移位以及方向。只选视野内部，去掉拼接边缘。
mol=Path(job['mol'])
tiles=pd.read_csv(mol/'tiles.csv').set_index('tile')
obs=pd.read_csv(mol/'molecules.csv.gz',usecols=['tile','ref_x_px','ref_y_px'])
counts=obs['tile'].value_counts()
records=[]
for k in counts.iloc[[0,len(counts)//4,len(counts)//2,3*len(counts)//4]].index:
    t=tiles.loc[k]
    pos=Path(t.filename).stem
    files=sorted((Path(job['position_dir'])/pos/'seg').glob('*/max_rotated_dapi.tiff'))
    if not files:
        continue
    # 同一视野的多次分割共用原 DAPI。只记录实际读到的文件。
    file=files[0]
    z=tifffile.imread(file)
    z=cv.resize(z,(512,512),interpolation=cv.INTER_AREA).astype('float32')
    x,y=np.round([t.x0_px/4,t.y0_px/4]).astype(int)
    im=mip[y+42:y+470,x+42:x+470].astype('float32')
    scores=[]
    for flip in [0,1]:
        for rot in range(4):
            zz=np.rot90(np.fliplr(z) if flip else z,rot)[56:456,56:456]
            v=cv.matchTemplate(im,zz,cv.TM_CCOEFF_NORMED)
            _,s,_,(x1,y1)=cv.minMaxLoc(v)
            scores.append((float(s),flip,rot,x1-14,y1-14))
    original=scores[0]
    best=max(scores)
    records.append(dict(sample_id=sm,tile=k,dapi_source=file,direct_ncc=original[0],
                        dx_um=original[3]*step,dy_um=original[4]*step,
                        best_ncc=best[0],mirror=best[1],quarter_turns=best[2]))
if records:
    table(out/'seg_dapi.csv',records)
print('Tile QC',len(records))
# 只读与测序视野相交的扫描矩形，使用场的实际位移上限保留边缘。
data=dict(np.load(reg/'he_grid.npz'))
h,w=base_shape
pts=apply(np.array([[0,0],[w,0],[0,h],[w,h]])*unit,data['affine_um'])
field=data['field'].reshape(-1,2)
scale=.12*4
a=np.floor((pts.min(0)+field.min(0))/scale).astype(int)-3
b=np.ceil((pts.max(0)+field.max(0))/scale).astype(int)+3
print('HE L2',a,b)
# OpenCV 4.12 的 OpenJPEG 对未知色彩空间反复打印逐瓦片提示；读取已独立抽验。
cv.setLogLevel(2)
he=ets(job['ets'],2,(*a,*b))
aligned=project(he,data,mip.shape,step,scale,offset=a,bg=255)
np.save(out/'he.npy',aligned)
finish(args,dict(sample_id=sm,scan=job['scan'],shape=mip.shape,unit=step,he_input_um=scale,
                 nseg=len(records),n_direct=sum(int(r['mirror']==r['quarter_turns']==0) for r in records),
                 min_ncc=min([r['direct_ncc'] for r in records],default=None),
                 max_shift=max([float(np.hypot(r['dx_um'],r['dy_um'])) for r in records],default=None)))
