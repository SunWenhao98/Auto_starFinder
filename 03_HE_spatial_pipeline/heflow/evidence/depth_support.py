"""参考轮 DAPI 层间连续性。分割用过 DAPI，此处衡量分割自洽性，不作为外部金标准。"""
import cv2 as cv
import numpy as np


def z_profile(stack,x,y,z):
    """输入是按 XY 四倍均值缩小的原始 DAPI，x,y 为缩小后索引，z 为原始层号。"""
    image=stack.astype('float32',copy=False)
    n,h,w=image.shape
    lo,hi=np.percentile(image[:,::3,::3],[4,99.6])
    scale=max(1.,hi-lo)
    # 半径约 2.3 µm。每个采样位置需在连续三层都高于周围的 DAPI 背景。
    stencil=cv.getStructuringElement(cv.MORPH_ELLIPSE,(9,9))
    trace=np.empty_like(image)
    for j,layer in enumerate(image):
        signal=cv.GaussianBlur(layer,(0,0),1.75)
        bg=cv.GaussianBlur(signal,(0,0),9.)
        trace[j]=np.minimum((signal-bg)/(.13*scale+np.maximum(0.,bg-lo)),(signal-lo)/scale)
    sustained=np.minimum(np.minimum(trace[:-2],trace[1:-1]),trace[2:])
    peaks=np.stack([cv.dilate(layer,stencil) for layer in sustained])
    zi=np.arange(1,n-1)[:,None]
    def read(xp,yp,zz):
        prof=peaks[:,np.clip(yp,0,h-1),np.clip(xp,0,w-1)]
        return np.max(np.where(np.abs(zi-zz)<=3,prof,-np.inf),axis=0)
    score=read(x,y,z)
    col=peaks[:,np.clip(y,0,h-1),np.clip(x,0,w-1)]
    shift=[]
    for dx,dy in [(42,0),(-42,0),(0,42),(0,-42)]:
        xp,yp=x+dx,y+dy
        good=(xp>=5)&(xp<w-5)&(yp>=5)&(yp<h-5)
        shift.append(np.where(good,(read(xp,yp,z)>.19).astype(float),np.nan))
    away=read(x,y,np.where(z>=n//2,z-14,z+14))
    return dict(depth_score=score,depth_peak_score=col.max(0),depth_peak_z_offset=1+np.argmax(col,axis=0)-z,
                depth_support=score>.19,depth_support_high=score>.32,
                depth_xy_shift=np.nanmean(shift,axis=0),depth_z_shift=away>.19,
                layers_persistent=(col>.19).sum(0),tile_margin_px=np.minimum.reduce([x,y,w-x-1,h-y-1])*4)


def chemistry(table):
    """三色第 11 轮邻域信号的区分度，按实测信号分层，不修改原始解码调用。"""
    rgb=table[['round011_NeighborSum_ch'+str(i) for i in range(1,4)]].to_numpy()
    strength=rgb.max(1)
    share=strength/np.maximum(1,rgb.sum(1))
    high=(strength>=64)&(share>=.75)
    sat=table.intensity.to_numpy()>=255
    ribo=table.Gene.str.endswith('_rbRNA').to_numpy()
    return dict(n_rb=ribo,n_strong=high,n_strong_rb=high&ribo,n_unsat=(~sat)&high,
                n_unsat_rb=(~sat)&high&ribo,n_sat=sat,n_weak11=(strength<32),n_mixed11=(share<.65),
                signal11=strength,dominance11=share)
