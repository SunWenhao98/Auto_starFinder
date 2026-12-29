"""逐样本核配准。参考为逐样本测序参考轮拼接 DAPI，分别配准 H&E、免疫荧光 DAPI。"""
import json
from pathlib import Path

import cv2 as cv
import numpy as np

from heflow.registration.section import cli,rows,finish,put,ome,normalize,thumbnail
from heflow.registration.nuclear import nuclear
from heflow.registration.landmarks import fit,project

parser=cli(__doc__)
parser.add_argument('--jobs',type=Path,required=True)
parser.add_argument('--overview',type=Path,required=True)
args=parser.parse_args()
job, = rows(args.jobs)
s=job['sample_id']
scan=job['scan']
sm=next(i for i in rows(args.input_dir/'seq.csv') if i['sample_id']==s)
p=Path(sm['ref_dapi']).parent
out=args.output_dir/(s+'_'+scan)
out.mkdir()
A=np.array(json.loads(Path(job['initial']).read_text())['affine_um'])
print('Sample',s,'scan',scan,'affine_um',A.tolist())
cv.setNumThreads(1)
with np.load(args.overview/(s+'.npz')) as z:
    ref=z['image']
    step=float(z['scale'])
with np.load(args.overview/(scan+'.npz')) as z:
    he=z['image']
    us=float(z['scale'])
d=nuclear(ref,step)
reg,summary=fit(d,he,step,us,A,wide=job['wide']=='1')
print('HE',summary)
np.savez(out/'he_grid.npz',**reg)
aligned=project(he,reg,ref.shape,step,us,bg=255)
del he
np.save(out/'aligned_he.npy',aligned)
put(out/'he.jpg',thumbnail(aligned,1050))
b=nuclear(aligned,step)
def band(a):
    return thumbnail(np.clip(42+a*86,0,255).astype('uint8'),1050)
put(out/'nuclei.jpg',np.stack([band(b),band(d),band(d)],2))
def quality(r):
    mask=np.zeros((*r['clear'].shape,3),np.uint8)
    mask[:]=[51,66,83]
    mask[r['dist_verified_um']<=116]=[193,153,71]
    mask[r['clear']]=[75,204,201]
    return cv.resize(mask,None,fx=8.,fy=8.,interpolation=cv.INTER_NEAREST)
put(out/'reg.png',quality(reg))

# IF 与 ref 分轮画布原点不同。先还原 joint 坐标，再用各自 DAPI 核对局部位移。
def origin(channel):
    m=json.loads((p/f'joint_{sm["reference_round"]}_{channel}_canvas.json').read_text())
    return np.array(m['canvas_origin_yx'][::-1])
images, = rows(args.input_dir/'images.csv')
if_dapi,unit,_=ome(images['DAPI'],3)
shift=(origin('refDAPI')-origin('DAPI'))*unit
T=np.column_stack((np.eye(2),shift))
if_reg,if_summary=fit(d,if_dapi,step,unit*8,T)
print('IF',if_summary)
np.savez(out/'if_grid.npz',**if_reg)
put(out/'if_reg.png',quality(if_reg))
ifimages={}
for name in ['DAPI','561-CA9','647-CD31','488-CD144']:
    im=if_dapi if name=='DAPI' else ome(images[name],3)[0]
    offset=(origin(name)-origin('DAPI'))/8
    ifimages[name]=project(im,if_reg,ref.shape,step,unit*8,offset=offset)
np.savez(out/'if_channels.npz',**ifimages)
put(out/'if.jpg',thumbnail(np.dstack([normalize(ifimages['561-CA9']),normalize(ifimages['647-CD31']),normalize(ifimages['488-CD144'])]),970))
finish(args,dict(sample_id=s,scan=scan,he=summary,immuno=if_summary,step=step))
