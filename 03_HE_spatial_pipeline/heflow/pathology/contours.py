"""筛查掩膜与同片复核范围相交。表型掩膜、边界距离和图像支持分别生成。"""
import cv2 as cv
import numpy as np
from scipy import ndimage as nd

from heflow.pathology.domains import components,distances,disk,MM2
from heflow.evidence.mapdata import G,blur,quotient,blockmean
from heflow.registration.nuclear import LUT

BAND=150.


def roi(shape,xy):
    if not xy:
        return np.ones(shape,bool)
    p=(np.fromstring(xy,dtype=float,sep=' ').reshape(-1,2)/G-.5).round().astype(np.int32)
    im=np.zeros(shape,'uint8')
    cv.fillPoly(im,[p],1)
    return im.astype(bool)


def envelope(mask):
    # 外边界距离独立于核心中的孔洞。闭合只用于距离，不给孔洞或夹层添加病理身份。
    a=nd.binary_closing(np.pad(mask,6),disk(90))
    return nd.binary_fill_holes(a)[6:-6,6:-6]|mask


def anatomy(v,s,decisions):
    low=s['low']
    core=np.zeros_like(low)
    flags=np.zeros_like(low)
    out=dict()
    for d in decisions:
        num=int(d['component'])
        mask=(low==num)&roi(low.shape,d['roi_xy_um'])
        if d['grade']=='C':
            flags[mask]=num
        else:
            core[mask]=num
            flags[(low==num)&~mask]=num
    out['core']=core
    out['check']=flags
    for code,key in [('25','low25'),('40','low'),('55','low55')]:
        area=np.zeros_like(core,bool)
        for d in decisions:
            if d['grade']=='C':
                continue
            ref=core==int(d['component'])
            ids=np.unique(s[key][ref])
            area|=np.isin(s[key],ids[ids!=0])&roi(low.shape,d['roi_xy_um'])
        env=envelope(area)
        out['dist'+code]=distances(env)-distances(~env)
        out['core'+code]=area
    return out


def white_margin(v,s,is_tumour):
    # 同一物理区域内排除完整的正常对照。只有同时可见肿瘤梯度才作为 LE 候选。
    good=(s['wm']>0)&(v['myelin_per10k']>145)&(s['myelin_nonmbp']>28)
    good&=(s['nuc_density']<3600)&~s['fold']&v['he_ok']&s['robust']
    edge={}
    # 评价外侧位置，允许测序视野无组织的边缘和真实组织边缘。
    outline=nd.binary_fill_holes(nd.binary_closing(np.pad(s['support'],5),disk(75)))
    outer=distances(~outline)[5:-5,5:-5]
    for thr in [4,10,18]:
        mask=good&(s['mal_prop']<thr/100.)
        labels=components(mask,s['tissue'],.022,65)
        selected=np.zeros_like(mask)
        if is_tumour:
            for k in range(1,labels.max()+1):
                reg=labels==k
                # 稀疏脑组织需接近边界。同一髓鞘域附近应有肿瘤候选升高。
                zone=(distances(reg)<1250)&s['robust']
                if np.min(outer[reg])<240 and np.sum(zone&(s['mal_prop']>.38))*MM2>.13:
                    selected|=reg
        edge['le'+str(thr)]=selected
    edge['dist_outer']=outer
    return edge


def occupancy(zoom,shape,green=False):
    he=np.load(zoom/'he.npy',mmap_mode='r')
    dapi=np.load(zoom/'dapi.npy',mmap_mode='r')
    def he_od(rgb):
        return LUT[rgb[:,:,1]] if green else LUT[rgb[:,:,0]]-.32*LUT[rgb[:,:,2]]
    # 组织区内计算 80 分位的深染占比，用于密集核黏连时的辅助比较。
    ds=dapi[::8,::8]
    hs=he_od(he[::8,::8])
    valid=ds>0
    cut_dapi=np.percentile(ds[valid],80)
    cut_he=np.percentile(hs[valid],80)
    occ=np.empty(dapi.shape,bool)
    for t in range(0,len(dapi),400):
        occ[t:t+400]=he_od(he[t:t+400])>cut_he
    return dict(he_dark=blockmean(occ,shape,40),dapi_dark=blockmean(dapi>cut_dapi,shape,40),
                he_dark_cut=cut_he,dapi_dark_cut=cut_dapi)


def boundary_maps(v,m,r,s,c):
    d=c['dist40']
    tissue=s['robust']&~s['fold']&v['he_ok']
    # 局部对照在同一灶附近。环带在有充分实质支持时比较，不填补无数据窗。
    dst=(d>0)&(d<=BAND)&tissue
    ref=(d>=225)&(d<=450)&tissue&(s['level']>=.4)
    supply=blur(ref,8.)
    close=blur(dst,2.35)
    result=dict(edge=dst,ref=ref,ref_support=supply,edge_support=close)
    fields=dict(nuc=m['nuc']/MM2,he=m['nuc_he']/MM2,all_peak=m['peak_n']/MM2,
                dapi=c['dapi_dark'],dark=c['he_dark'],usable=s['usable']/MM2,mal=s['valid_mal']/MM2)
    for name,f in fields.items():
        a=blur(dst*f,2.35)/np.maximum(.001,close)
        b=blur(ref*f,8.)/np.maximum(.001,supply)
        result[name+'_near']=a
        result[name+'_ref']=b
        result[name+'_ratio']=a/np.maximum(.01,b)
    result['nuc_order']=np.hypot(blur(s['axis_y'],2.35),blur(s['axis_x'],2.35))/np.maximum(.1,blur(s['tall'],2.35))
    result['endo_fraction']=quotient(s['endo'],m['n_obj'],2.35)
    result['mal_fraction']=quotient(s['valid_mal'],s['usable'],2.35)
    result['mal_density']=quotient(s['valid_mal']*dst,dst,2.35)/MM2
    result['vessel']=((result['endo_fraction']>.25)|(v['endothelium_per10k']>50))
    result['band_support']=dst&(s['level']>=.395)&(s['area_support']>.54)&(close>.14)&(supply>.03)
    result['tumor_support']=(result['mal_density']>360)&(result['mal_fraction']>.23)
    result['hyper']=np.sqrt(np.minimum(3.,result['nuc_ratio'])*np.minimum(3.,result['he_ratio']))
    result['stain']=np.sqrt(np.minimum(3.,result['dapi_ratio'])*np.minimum(3.,result['dark_ratio']))
    return result
