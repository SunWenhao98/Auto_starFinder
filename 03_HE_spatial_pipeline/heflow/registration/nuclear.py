"""共同物理分辨率下核对比度、带方向模板匹配及拟合。"""
import cv2 as cv
import numpy as np

LUT=-np.log((np.arange(256,dtype=np.float32)+12)/267)


def nuclear(im,step):
    # 局部光密度抑制淡红色伊红背景。只用于配准，保留原图用于病理判断。
    if im.ndim==3:
        a=LUT[im[:,:,0]]-.32*LUT[im[:,:,2]]
        floor=.038
    else:
        a=np.log1p(im.astype('float32'))
        floor=.14
    k=2*round(14/step)+1
    contrast=a-cv.blur(a,(k,k))
    sigma=cv.sqrt(cv.blur(contrast*contrast,(k,k))+floor*floor)
    return np.clip(contrast/sigma,-1.2,2.5)


def apply(points,M):
    return points @ M[:,:2].T + M[:,2]


def peak(src,templ):
    score=cv.matchTemplate(src,templ,cv.TM_CCOEFF_NORMED)
    _,v,_,(ix,iy)=cv.minMaxLoc(score)
    x,y=float(ix),float(iy)
    if 0<ix<score.shape[1]-1 and 0<iy<score.shape[0]-1:
        a,b=score[iy,ix-1],score[iy,ix+1]
        c,d=score[iy-1,ix],score[iy+1,ix]
        x+=.5*(b-a)/max(1e-6,2*v-a-b)
        y+=.5*(d-c)/max(1e-6,2*v-c-d)
    return v,x,y


def xygrid(extent,radius,pitch):
    h,w=extent[:2]
    y,x=np.mgrid[radius:h-radius:pitch,radius:w-radius:pitch]
    return np.stack([x.ravel(),y.ravel()],1)


def match_local(d,h,xy,M,radius,search):
    """独立窗口在局部刚性近似下的直接相关峰及对应点，输入输出单位为同尺度像素。"""
    n=len(xy)
    pred=apply(xy,M)
    win=radius+search
    aw=np.empty((2,3))
    aw[:,:2]=M[:,:2]
    off=aw[:,:2].sum(1)*win
    dst=np.zeros_like(pred)
    val=np.zeros(n)
    for i,((x,y),p) in enumerate(zip(xy,pred)):
        a=d[y-radius:y+radius+1,x-radius:x+radius+1]
        if cv.meanStdDev(a)[1][0,0]<.10:
            continue
        aw[:,2]=p-off
        b=cv.warpAffine(h,aw,(2*win+1,)*2,flags=cv.INTER_LINEAR|cv.WARP_INVERSE_MAP)
        q,xx,yy=peak(b,a)
        dst[i]=p+aw[:,:2] @ [xx-search,yy-search]
        val[i]=q
    return dst,val


def simfit(x,y,threshold):
    return cv.estimateAffinePartial2D(np.ascontiguousarray(x),np.ascontiguousarray(y),
                                      method=cv.RANSAC,ransacReprojThreshold=threshold,
                                      maxIters=6000,confidence=.999,refineIters=12)


def physical(M,step):
    # x_um=(x_index+0.5)*step，原点为画布左上外缘
    A=M.copy()
    A[:,2]=(M[:,2]+.5-M[:,:2].sum(1)*.5)*step
    return A


def pixels(A,step_in,step_out):
    M=A.copy()
    M[:,:2]*=step_in/step_out
    M[:,2]=A[:,2]/step_out+M[:,:2].sum(1)*.5-.5
    return M
