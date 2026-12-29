"""物理坐标下的局部相关、偏移场估计、空间留出检查及按块投影。"""
from concurrent.futures import ThreadPoolExecutor

import cv2 as cv
import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates

from heflow.registration.nuclear import apply,nuclear

PITCH=60
RADIUS=24

def correlate(a,b):
    # 线性插值到同一尺度后比较纹理。平坦区不参与拟合。
    a=a-a.mean()
    side=a.shape[0]
    r=side//2
    bmean=cv.boxFilter(b,-1,(side,side))
    var=cv.boxFilter(b*b,-1,(side,side))-bmean*bmean
    surface=cv.matchTemplate(b,a,cv.TM_CCORR)
    surface/=np.maximum(var[r:-r,r:-r],.075**2)**.5*(side*np.linalg.norm(a))
    _,q,_,(x,y)=cv.minMaxLoc(surface)
    if min(x,y,surface.shape[0]-y-1,surface.shape[1]-x-1)<1:
        return 0.,0.,0.,0.
    l,h=surface[y,x-1],surface[y,x+1]
    u,d=surface[y-1,x],surface[y+1,x]
    fx=x+.5*(h-l)/max(1.e-6,2*q-h-l)
    fy=y+.5*(d-u)/max(1.e-6,2*q-d-u)
    cv.circle(surface,(x,y),6,-2,thickness=-1)
    return q,q-cv.minMaxLoc(surface)[1],fx,fy


def sample_field(field,x,y,start,step):
    coords=np.array([(y-start)/step,(x-start)/step])
    if field.ndim==2:
        return map_coordinates(field,coords,order=1,mode='nearest')
    return np.stack([map_coordinates(ch,coords,order=1,mode='nearest') for ch in field.transpose(2,0,1)],axis=-1)


def evaluate(A,field,x,y,start,step):
    xy=sample_field(field,x,y,start,step)
    xy[...,0]+=A[0,0]*x+A[0,1]*y+A[0,2]
    xy[...,1]+=A[1,0]*x+A[1,1]*y+A[1,2]
    return xy


def derivatives(A,field,step):
    fy,fx=np.gradient(field,step,axis=(0,1))
    J=np.stack([fx,fy],-1)+A[:,:2]
    return J,np.linalg.det(J)/np.linalg.det(A[:,:2])


def smooth(values,w,sigma):
    wt=gaussian_filter(w,sigma,mode='constant')
    v=gaussian_filter(values*w[...,None],(sigma,sigma,0),mode='constant')
    return v/np.maximum(wt,.0001)[...,None],wt


def observe(d,b,step,b_step,xx,yy,A,field,search,pitch=PITCH,radius=RADIUS):
    center=np.stack([xx,yy],axis=-1)
    pred=apply((center+.5)*step,A)+field
    J,ratio=derivatives(A,field,step*pitch)
    J[(ratio<.68)|(ratio>1.4)]=A[:,:2]
    z=radius+search
    def task(ij):
        i,j=ij
        x,y=center[i,j]
        a=d[y-radius:y+radius+1,x-radius:x+radius+1]
        if cv.meanStdDev(a)[1][0,0]<.15:
            return 0.,0.,0.,0.
        m=J[i,j]*(step/b_step)
        loc=pred[i,j]/b_step-.5-m.sum(1)*z
        u=cv.warpAffine(b,np.column_stack([m,loc]),(2*z+1,2*z+1),flags=cv.WARP_INVERSE_MAP|cv.INTER_LINEAR)
        q,g,dx,dy=correlate(a,u)
        if q<=0:
            return 0.,0.,0.,0.
        shift=J[i,j] @ np.array([dx-search,dy-search])*step
        return q,g,shift[0],shift[1]
    with ThreadPoolExecutor(5) as pool:
        values=np.array(list(pool.map(task,np.ndindex(xx.shape)))).reshape(*xx.shape,4)
    return values[...,0],values[...,1],values[...,2:]


def fit(d,target,step,t_step,A,wide=False):
    """A 映射测序微米坐标至目标。奇数行奇数列的块不参与局部变形估计。"""
    b=nuclear(target,t_step)
    yy,xx=np.mgrid[PITCH//2:d.shape[0]-RADIUS:PITCH,PITCH//2:d.shape[1]-RADIUS:PITCH]
    i,j=np.indices(xx.shape)
    test=(i%2==1)&(j%2==1)
    grid_step=step*PITCH
    first=step*(PITCH//2+.5)
    field=np.zeros((*xx.shape,2))
    raw_quality=None
    for search,spread,limit in ([(110,2.1,35.),(54,1.45,18.),(24,1.1,9.)] if wide else [(30,1.5,9.),(15,1.05,4.)]):
        q,g,delta=observe(d,b,step,t_step,xx,yy,A,field,search)
        if raw_quality is None:
            raw_quality=q
        good=(q>.34)&(g>.08)&~test
        weight=good*np.clip((q-.23)*3.,0.,1.)
        # 初筛近邻中位移相容的对应点。跨裂隙、折叠或缺失处不强行拟合。
        estimate,wt=smooth(delta,weight,spread)
        diff=np.linalg.norm(estimate-delta,axis=2)
        compatible=(diff<limit)&(wt>.085)
        mass=weight*compatible
        corr,support=smooth(delta,mass,spread)
        field+=corr*np.clip(support[...,None]/.15,0,1)
    q,g,delta=observe(d,b,step,t_step,xx,yy,A,field,15)
    norm=np.linalg.norm(delta,axis=2)
    _,jac=derivatives(A,field,grid_step)
    measured=(q>.34)&(g>.08)
    clear=measured&(norm<=3.)&(jac>.72)&(jac<1.32)
    near=distance_transform_edt(~clear)*grid_step if clear.any() else np.full(xx.shape,1.e6)
    eligible=test&measured
    summary=dict(grid_nodes=int(q.size),n_fit=int((mass>0).sum()),n_verified=int(clear.sum()),
                 test_n=int(test.sum()),test_measurable=int(eligible.sum()),test_stable=int((test&clear).sum()),
                 test_median_um=float(np.median(norm[eligible])) if eligible.any() else None,
                 test_p90_um=float(np.percentile(norm[eligible],90)) if eligible.any() else None,
                 test_p95_um=float(np.percentile(norm[eligible],95)) if eligible.any() else None,
                 jac_min=float(jac.min()),jac_max=float(jac.max()),
                 q_median=float(np.median(q[clear])) if clear.any() else None)
    return dict(affine_um=A,field=field,x_um=(xx+.5)*step,y_um=(yy+.5)*step,grid_step=grid_step,first=first,
                ncc=q,margin=g,error_um=norm,residual=delta,clear=clear,local_heldout=test,jacobian_ratio=jac,
                dist_verified_um=near,initial_ncc=raw_quality,weight=mass),summary


def project(im,reg,refshape,step,t_step,offset=(0,0),bg=0):
    result=np.empty(tuple(refshape)+im.shape[2:],im.dtype)
    A=reg['affine_um']
    # 稠密映射分块展开，控制内存，网格外不外推位移梯度。
    for start in range(0,refshape[0],256):
        y,x=np.mgrid[start:min(start+256,refshape[0]),:refshape[1]].astype(np.float32)
        xy=evaluate(A,reg['field'],(x+.5)*step,(y+.5)*step,reg['first'],reg['grid_step'])
        xy=(xy/t_step-.5-offset).astype('float32')
        result[start:start+len(y)]=cv.remap(im,xy,None,cv.INTER_LINEAR,borderValue=(bg,)*3)
    return result
