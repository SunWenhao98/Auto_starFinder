"""变形或低信号样本的全视野组织纹理搜索，随后按核图案验证。"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2 as cv
import numpy as np

from heflow.registration.section import cli,rows,resize,finish,table,put,thumbnail
from heflow.registration.nuclear import nuclear,apply,match_local,xygrid,physical,pixels

parser=cli(__doc__)
parser.add_argument('--pairs',type=Path,required=True)
parser.add_argument('--overview',type=Path,required=True)
args=parser.parse_args()
r, = rows(args.pairs)
s,h=r['sample_id'],r['scan']
angle=float(r['angle'])
flip=int(r['flip'])
out=args.output_dir/(s+'_'+h)
out.mkdir()
print(s,h,angle,flip)
cv.setNumThreads(1)
step=8.
def prepare(name):
    with np.load(args.overview/(name+'.npz')) as f:
        u=resize(f['image'],float(f['scale'])/1.6)
    if u.ndim==3:
        low=(245.-u[:,:,0].astype(np.float32))-.24*(245.-u[:,:,2])
    else:
        low=np.log1p(u.astype(np.float32))
    # 低频核累积、局部纹理能量。保留方向和稀疏孔洞形状。
    band=nuclear(u,1.6)
    aa=[resize(low,.2),resize(np.abs(band),.2)]
    maps=[]
    for a in aa:
        t=a-cv.GaussianBlur(a,(0,0),6)
        v=cv.GaussianBlur(t*t,(0,0),10)
        norm=t/np.sqrt(v+.02*np.percentile(v,75)+1e-7)
        maps.append(cv.GaussianBlur(np.clip(norm,-2.,2.),(0,0),.84))
    return np.stack(maps,2).astype(np.float32),band

d,da=prepare(s)
b,he=prepare(h)
put(out/'d.jpg',thumbnail(np.clip(d.mean(2)*110+120,0,255).astype('uint8')))
put(out/'h.jpg',thumbnail(np.clip(b.mean(2)*110+120,0,255).astype('uint8')))
# 搜索不同旋转与尺度。通过 padding 容许局部视野覆盖，不强迫包含整幅测序图。
ctr=(np.array(d.shape[:2][::-1])-1)*.5
pad=round(max(d.shape)*.76)
padded=cv.copyMakeBorder(b,pad,pad,pad,pad,cv.BORDER_CONSTANT,value=(0,0))
def search(pair):
    theta,mag=pair
    T=cv.getRotationMatrix2D(tuple(ctr),float(theta),float(mag))
    if flip:
        T[:,0]*=-1
    corners=np.array([[0,0],[2*ctr[0],0],2*ctr,[0,2*ctr[1]]])
    coords=apply(corners,T)
    T[:,2]-=coords.min(0)
    dims=tuple(np.ceil(np.ptp(coords,axis=0)+1).astype(int))
    a=cv.warpAffine(d,T,dims)
    cor=cv.matchTemplate(padded,a,cv.TM_CCORR)/np.sqrt(max(float((a*a).sum()),1))
    _,val,_,loc=cv.minMaxLoc(cor)
    T[:,2]+=np.array(loc)-pad
    return val,T,theta,mag

tests=[(angle+q,mag) for q in np.arange(-7.5,7.5,2.5) for mag in [.77,.82,.87,.90,.93,.96,.99,1.02,1.05,1.10,1.16]]
with ThreadPoolExecutor(5) as pool:
    hits=list(pool.map(search,tests))
hits.sort(key=lambda a:-a[0])
pts=xygrid(da.shape,37,104)
def validate(hit):
    val,T,theta,mag=hit
    M=pixels(physical(T,step),1.6,1.6)
    dest,q=match_local(da,he,pts,M,31,57)
    delta=np.linalg.norm(dest-apply(pts,M),axis=1)
    ok=(q>.32)&(delta<52)
    n=int(ok.sum())
    if n>=6:
        aff,inl=cv.estimateAffine2D(pts[ok],dest[ok],ransacReprojThreshold=15,refineIters=10)
        if aff is not None and inl.sum()>=6:
            M=aff
    return dict(sample_id=s,scan=h,theta=float(theta),zoom=mag,flip=flip,coarse=float(val),
                n_good=n,score=float(q[ok].sum()),affine_um=physical(M,1.6).tolist())
with ThreadPoolExecutor(5) as pool:
    results=list(pool.map(validate,hits[:6]))
results.sort(key=lambda a:-a['score'])
table(out/'peaks.csv',results)
finish(args,results[0])
