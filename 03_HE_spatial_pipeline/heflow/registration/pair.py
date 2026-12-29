"""拟合 DAPI 到 HE 初始相似变换，比较候选的局部核结构。"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2 as cv
import numpy as np

from heflow.registration.section import cli,rows,resize,finish,put,thumbnail
from heflow.registration.nuclear import nuclear,apply,match_local,simfit,xygrid,physical,pixels

parser=cli(__doc__)
parser.add_argument('--pairs',type=Path,required=True)
parser.add_argument('--overview',type=Path,required=True)
args=parser.parse_args()
item, = rows(args.pairs)
s,h=item['sample_id'],item['scan']
angle=float(item.get('angle',0))
scale=float(item.get('scale',1))
flip=item.get('flip','0')=='1'
print('Candidate',s,h,'orientation',angle,flip)
out=args.output_dir/(s+'_'+h)
out.mkdir()
step=1.7
def prepare(name):
    with np.load(args.overview/(name+'.npz')) as source:
        ratio=float(source['scale'])/step
        im=resize(source['image'],ratio)
    sig=nuclear(im,step)
    put(out/(name+'.jpg'),thumbnail(np.clip(65+sig*78,0,255).astype('uint8'),570))
    return sig

dapi=prepare(s)
he=prepare(h)
cv.setNumThreads(1)
d=resize(dapi,.5)
b=resize(he,.5)
print('Grid',d.shape,b.shape)
# 采样包含足够核纹理的窗口，匹配不使用病理或 RNA 标签。
r=21
xy=xygrid(d.shape,r+3,round(min(d.shape)/18))
std=np.array([d[y-r:y+r+1,x-r:x+r+1].std() for x,y in xy])
xy=xy[std>.18]
if len(xy)>72:
    xy=xy[np.random.default_rng(2311).choice(len(xy),72,replace=False)]
R=cv.getRotationMatrix2D((r,r),angle,scale)
win=2*r+1
v=cv.boxFilter(b*b,-1,(win,win))-cv.boxFilter(b,-1,(win,win))**2
# 对近白区的分母设置噪声下限，避免全白瓦片浮点误差产生伪峰。
denom=np.maximum(v[r:-r,r:-r],.10**2)**.5*win
def locate(pt):
    x,y=pt
    block=d[y-r:y+r+1,x-r:x+r+1]
    if flip:
        block=cv.flip(block,1)
    block=cv.warpAffine(block,R,(2*r+1,)*2)
    block=block-block.mean()
    corr=cv.matchTemplate(b,block/np.linalg.norm(block),cv.TM_CCORR)/denom
    _,value,_,(x,y)=cv.minMaxLoc(corr)
    return (x+r,y+r,value)

with ThreadPoolExecutor(4) as pool:
    hits=np.array(list(pool.map(locate,xy)))
np.savetxt(out/'discovery.csv',np.column_stack([xy,hits]),delimiter=',',header='x_d,y_d,x_he,y_he,ncc',comments='')
mirror=np.array([-1.,1.]) if flip else np.ones(2)
base=R[:,:2]*mirror
translations=hits[:,:2]-xy@base.T
near=np.linalg.norm(translations[:,None]-translations[None],axis=2)<22
mask=near[np.argmax(near.sum(1)+.01*hits[:,2])]
T=np.column_stack([base,np.median(translations[mask],axis=0)])
if mask.sum()>=4:
    T,inliers=simfit(xy[mask]*mirror,hits[mask,:2],12)
    T[:,:2]*=mirror
print('Coarse',mask.sum(),len(xy),np.percentile(hits[:,2],[25,50,90]).round(3),T)
M=pixels(physical(T,2*step),step,step)
# 第二阶段以更大的非重叠局部窗口检查配对，最终配准另做空间留出验证。
def local_eval(M,radius,search,pitch):
    pts=xygrid(dapi.shape,radius+12,pitch)
    tgt,score=match_local(dapi,he,pts,M,radius,search)
    delta=np.linalg.norm(tgt-apply(pts,M),axis=1)*step
    return pts,tgt,score,delta

pts,tgt,q,delta=local_eval(M,36,50,97)
ok=q>.34
if ok.sum()>=5:
    K,m=simfit(pts[ok]*mirror,tgt[ok],14)
    K[:,:2]*=mirror
    if m.sum()>=5 and .90<abs(np.linalg.det(K[:,:2]))<1.10:
        M=K
pts,tgt,q,delta=local_eval(M,42,38,109)
strong=(q>.34)&(delta<54)
np.savetxt(out/'verification.csv',np.column_stack([pts,tgt,q,delta]),delimiter=',',header='x_d,y_d,x_he,y_he,ncc,drift_um',comments='')
A=physical(M,step)
if strong.sum()>=4:
    U,t=cv.estimateAffine2D(pts[strong],tgt[strong],ransacReprojThreshold=22,maxIters=1000,refineIters=10)
    if U is not None and t.sum()>=4 and .90<abs(np.linalg.det(U[:,:2]))<1.10:
        A=physical(U,step)
fit=cv.warpAffine(he,pixels(A,step,step),(dapi.shape[1],dapi.shape[0]),flags=cv.INTER_LINEAR|cv.WARP_INVERSE_MAP)
def norm(im):
    return thumbnail(np.clip(35+im*96,0,255).astype('uint8'),820)
d1=norm(dapi)
h1=norm(fit)
put(out/'check.jpg',np.dstack([h1,d1,d1]))
result=dict(sample_id=s,scan=h,orientation=angle,scale0=scale,
            flip=flip,n_discovery=len(xy),n_consensus=int(mask.sum()),n_grid=len(pts),n_tissue=int((q!=0).sum()),
            n_strong=int(strong.sum()),ncc_median=float(np.median(q[strong])) if strong.any() else 0.,
            ncc_max=float(np.max(q)),median_drift_um=float(np.median(delta[strong])) if strong.any() else None,
            scale=float(np.sqrt(abs(np.linalg.det(A[:,:2])))),affine_um=A.tolist())
finish(args,result)
