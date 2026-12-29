"""在有效锚点上做局部线性回归，用于不均匀收缩下的连续对应点搜索。"""
import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter
from scipy.spatial import cKDTree

from heflow.registration.landmarks import observe,derivatives,sample_field
from heflow.registration.nuclear import nuclear


def interpolate(offset,mask,weight,width):
    """以格点为单位拟合局部斜率。远离锚点只作有限距离外推，仍需独立的核纹理匹配。"""
    y,x=np.indices(mask.shape)
    nodes=np.stack([x,y],2)
    src=nodes[mask]
    tree=cKDTree(src)
    distance,idx=tree.query(nodes,k=min(32,len(src)))
    beta=np.maximum(width,distance[:,:,0]*.31)
    w=np.exp(-.5*(distance**2-distance[:,:,:1]**2)/beta[:,:,None]**2)*weight[mask][idx]
    xy=src[idx]
    z=offset[mask][idx]
    for step in range(2):
        q=w/np.maximum(w.sum(axis=2,keepdims=True),1.e-9)
        cx=(q[...,None]*xy).sum(2)
        cz=(q[...,None]*z).sum(2)
        xc=xy-cx[:,:,None]
        zc=z-cz[:,:,None]
        xt=(q[...,None]*xc).swapaxes(2,3)
        lin=np.linalg.solve(xt@xc+np.eye(2)*.023,xt@zc)
        residual=np.linalg.norm(zc-(xc@lin),axis=3)
        w=w/np.maximum(1.,residual/3.)**2
    displacement=nodes-cx
    ratio=np.minimum(1.,7./np.maximum(np.linalg.norm(displacement,axis=2),1.e-9))
    out=cz+((displacement[...,None,:]@lin)[:,:,0])*ratio[...,None]
    return gaussian_filter(out,(.50,.50,0),mode='nearest')


def extend(ref,he,step,us,model,searches,dense=False):
    A=model['affine_um']
    xx=np.rint(model['x_um']/step-.5).astype(int)
    yy=np.rint(model['y_um']/step-.5).astype(int)
    test=model['local_heldout']
    train=~test
    d=nuclear(ref,step)
    b=nuclear(he,us)
    field=model['field']
    q=model['ncc']
    gap=model['margin']
    delta=model['residual']
    anchors=(q>.36)&(gap>.085)&(np.linalg.norm(delta,axis=2)<9)&train
    history=[]
    for search,width,tol in searches:
        proposed=interpolate(field+delta,anchors,np.minimum(1.,np.maximum(.1,q-.2)*3.),width)
        # 外推幅度只影响下一轮搜索初值。最终保留的是局部相关和几何容差均通过的位置。
        field=proposed
        q,gap,delta=observe(d,b,step,us,xx,yy,A,field,search)
        n=np.linalg.norm(delta,axis=2)
        good=(q>.34)&(gap>.08)&train
        support=distance_transform_edt(~anchors)
        anchors=good&((n<tol)|((q>.48)&(gap>.12)&(support>1.)&(n<tol*2.2)))&(support<12)
        history.append(dict(search=search,n_anchor=int(anchors.sum()),
                            n_steady=int((good&(n<3)).sum())))
        print(history[-1])
    if dense:
        # 插入间隔 22.72 µm 的小窗口。与任一原留出窗共享像素的锚点均不可用于拟合。
        ay,ax=np.mgrid[yy[0,0]:yy[-1,0]+1:20,xx[0,0]:xx[0,-1]+1:20]
        dy,dx=np.indices(ax.shape)
        keep=(np.abs((dy%6)-3)>1)|(np.abs((dx%6)-3)>1)
        trial=sample_field(field,(ax+.5)*step,(ay+.5)*step,model['first'],model['grid_step'])
        for width in (1.58,1.18,.88):
            score,g,update=observe(d,b,step,us,ax,ay,A,trial,13,pitch=20,radius=15)
            ok=keep&(score>.47)&(g>.12)&(np.linalg.norm(update,axis=2)<8)
            residual=interpolate(update,ok,score,width)
            support=distance_transform_edt(~ok)
            trial+=residual*np.exp(-np.maximum(0,support-2.)**2/4.)[:,:,None]
        field=trial[::3,::3].copy()
        q,gap,delta=observe(d,b,step,us,xx,yy,A,field,15)
        n=np.linalg.norm(delta,axis=2)
        history.append(dict(search=13,n_anchor=int(ok.sum()),n_steady=int(((n<3)&train&(q>.34)&(gap>.08)).sum())))
    measured=(q>.34)&(gap>.08)
    _,jac=derivatives(A,field,model['grid_step'])
    stable=measured&(n<=3.)&(jac>.72)&(jac<1.32)
    near=distance_transform_edt(~stable)*model['grid_step']
    eligible=test&measured
    summary=dict(grid_nodes=int(q.size),n_fit=history[-2]['n_anchor'],n_verified=int(stable.sum()),
                 test_n=int(test.sum()),test_measurable=int(eligible.sum()),test_stable=int((test&stable).sum()),
                 test_median_um=float(np.median(n[eligible])),test_p90_um=float(np.percentile(n[eligible],90)),
                 test_p95_um=float(np.percentile(n[eligible],95)),jac_min=float(jac.min()),jac_max=float(jac.max()),
                 train_stable_before=int((train&model['clear']).sum()),train_stable_after=int((train&stable).sum()),
                 q_median=float(np.median(q[stable])))
    grid={**model,'field':field,'ncc':q,'margin':gap,'error_um':n,'residual':delta,
          'clear':stable,'jacobian_ratio':jac,'dist_verified_um':near,'weight':anchors.astype(float)}
    if dense:
        grid['small_mask']=ok
        grid['small_step']=step*20
    return grid,summary,history


SCHEDULE=[(64,1.36,26.),(54,1.35,21.),(44,1.3,15.),(40,1.25,13.),(34,1.22,11.),
          (32,1.15,10.),(28,1.05,9.),(22,.94,7.),(18,.87,6.),(15,.78,5.)]
