"""DAPI 核支持的形态代理。重建核样结构，不把其视为膜边界或已验证细胞。"""
from concurrent.futures import ThreadPoolExecutor

import cv2 as cv
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from skimage.segmentation import watershed

from heflow.registration.nuclear import LUT

STEP=.568


def gaussian(a,r):
    return cv.GaussianBlur(a,(0,0),r/STEP)


def he_signal(rgb,green=False):
    y=LUT[rgb[:,:,1]] if green else LUT[rgb[:,:,0]]-.32*LUT[rgb[:,:,2]]
    return gaussian(y,.9)-gaussian(y,5.5)


def measure_block(mip,sl,he,dhi,zhi,hh,green=False):
    """在重叠分块内得到二维核候选的面积、二阶矩和最大局部对比度。"""
    a=gaussian(mip.astype('float32'),.92)
    b=gaussian(a,5.5)
    diff=a-b
    # 以局部背景及样本亮核尺度共同约束，减轻不同批次亮度差异。
    v=diff/(b+.22*dhi)
    mask=(v>.026)&(a>.094*dhi)
    highest=a==cv.dilate(a,cv.getStructuringElement(cv.MORPH_ELLIPSE,(11,11)))
    maxima=highest&(v>.13)&(a>.16*dhi)
    n,seed=cv.connectedComponents(maxima.astype('uint8'))
    label=watershed(-a,seed,mask=mask,connectivity=2)
    y,x=np.nonzero(label)
    ix=label[y,x]
    area=np.bincount(ix,minlength=n)[1:]
    def avg(t):
        return np.bincount(ix,t,minlength=n)[1:]/np.maximum(area,1)
    xc,yc=avg(x),avg(y)
    xx=avg(x*x)-xc**2
    yy=avg(y*y)-yc**2
    xy=avg(x*y)-xc*yc
    summ=xx+yy
    delta=np.hypot(xx-yy,2*xy)
    elong=np.sqrt((summ+delta+.16)/(np.maximum(summ-delta,0)+.16))
    axis=.5*np.arctan2(2*xy,xx-yy)
    # H&E 核对比及单层 DAPI 为补充证据。单层中未出现不直接作为排除依据。
    z=gaussian(sl.astype('float32'),.92)
    s=he_signal(he,green)
    gloss=avg(s[y,x])
    x0=xc.round().astype(int)
    y0=yc.round().astype(int)
    hpeak=cv.dilate(s,cv.getStructuringElement(cv.MORPH_ELLIPSE,(9,9)))[y0,x0]
    peak=a[y0,x0]
    hn=gaussian(s*s,7.)
    he_z=hpeak/(np.sqrt(hn[y0,x0])+hh*.14)
    return np.column_stack([xc,yc,area*STEP**2,elong,axis,peak/dhi,v[y0,x0],
                            avg(z[y,x])/zhi,gloss/float(hh),hpeak/float(hh),he_z])


def detect(mip,sl,he,green=False):
    dhi,zhi=[max(1.,np.percentile(a[::9,::9],99.5)) for a in [mip,sl]]
    scores=[]
    for y in range(0,mip.shape[0]-100,440):
        for x in range(0,mip.shape[1]-100,440):
            scores.append(he_signal(he[y:y+96,x:x+96],green)[12:-12:3,12:-12:3])
    hh=max(np.percentile(scores,99),.018)
    tile=1040
    pad=54
    def region(xy):
        x,y=xy
        x0,y0=max(0,x-pad),max(0,y-pad)
        box=np.s_[y0:y+tile+pad,x0:x+tile+pad]
        props=measure_block(mip[box],sl[box],he[box],dhi,zhi,hh,green)
        props[:,:2]+=[x0,y0]
        choose=((props[:,0]>=x)&(props[:,1]>=y)&(props[:,0]<x+tile)&(props[:,1]<y+tile))
        return props[choose]
    coords=[(x,y) for y in range(0,mip.shape[0],tile) for x in range(0,mip.shape[1],tile)]
    with ThreadPoolExecutor(4) as pool:
        obj=np.concatenate(list(pool.map(region,coords)))
    obj[:,:2]=(obj[:,:2]+.5)*STEP
    a=pd.DataFrame(obj,columns=['x_um','y_um','area_um2','elongation','axis_rad','peak','contrast',
                               'z23','he_mean','he_peak','he_z'])
    a['dapi_object']=np.arange(1,len(a)+1)
    a['coherent']=(a.area_um2.between(12,180)&(a.elongation<=4.5)&(a.contrast>=.14))
    a['he_supported']=(a.he_peak>=.16)&(a.he_z>=.67)&(a.he_mean>-.02)
    return a,dict(mip_q995=float(dhi),z23_q995=float(zhi),h_q99=float(hh))


def link(table,features):
    # 距离和相互最近邻都在测序坐标平面上计算。多对象竞争同一核时单独标出。
    centers=table[['x_um','y_um']].to_numpy()
    nxy=features[['x_um','y_um']].to_numpy()
    tree=cKDTree(nxy)
    dist,nn=tree.query(centers,k=2,workers=3)
    nearest=nn[:,0]
    within=dist[:,0]<=4.5
    occ=np.bincount(nearest[within],minlength=len(features))
    back=cKDTree(centers).query(nxy,k=1,workers=3)[1]
    mutual=back[nearest]==np.arange(len(table))
    use=features.drop(columns=['x_um','y_um']).iloc[nearest].reset_index(drop=True).add_prefix('near_')
    use['dapi_distance_um']=dist[:,0]
    use['next_dapi_um']=dist[:,1]
    use['dapi_mutual']=mutual
    use['n_competing']=occ[nearest]
    use['dapi_link']=within & mutual & use.near_coherent
    use['single_link']=use.dapi_link & (occ[nearest]==1)
    features['near_centers']=occ
    # 位移对照在近邻局部抽样，不作为独立生物学重复。
    coherent=features.coherent.to_numpy()
    use['center_near_nucleus']=within & coherent[nearest]
    shifted=[]
    for shift in [(24.,0),(-24.,0),(0,24.),(0,-24.)]:
        dd,idx=tree.query(centers+shift,k=1,workers=3)
        shifted.append(((dd<=4.5)&coherent[idx]).astype('float32'))
    use['near_shift24']=np.mean(shifted,axis=0)
    return use
