"""分析尺度的独立证据。保留低信号、形态、测量质量和解剖来源四个维度。"""
from pathlib import Path

import numpy as np
from scipy import ndimage as nd

from heflow.evidence.mapdata import G,blur,quotient,accumulate,bins

MM2=G*G/1.e6
CROSS=nd.generate_binary_structure(2,1)
BOX=np.ones((3,3),bool)
BRAIN_MIN=90.


def read_maps(sources,sm):
    root=sources/'explore'/sm
    return tuple(dict(np.load(f)) for f in (root/'fields.npz',root/'features.npz',sources/'spot'/sm/'grid.npz'))


def disk(radius):
    dim=int(np.ceil(radius/G))
    y,x=np.mgrid[-dim:dim+1,-dim:dim+1]
    return (x*x+y*y)*G**2<=radius*radius


def components(mask,allowed,min_mm2=.022,bridge_um=55):
    # 只为连接近邻碎块做形态学闭运算。标签面积严格按通过条件的格点取交集。
    st=disk(bridge_um)
    ext=nd.binary_closing(np.pad(mask,4),structure=st)[4:-4,4:-4]
    ext=nd.binary_opening(ext,structure=CROSS)
    ids,n=nd.label(ext,BOX)
    ids*=allowed&mask
    count=np.bincount(ids.ravel(),minlength=n+1)
    keep=(count*MM2>=min_mm2)
    keep[0]=False
    remap=np.cumsum(keep)*keep
    return remap[ids].astype('int16')


def distances(mask):
    if not mask.any():
        return np.full(mask.shape,np.inf)
    return nd.distance_transform_edt(~mask,sampling=G)


def screened(v,m,r,z,df):
    # 判定空洞需有实测图像证据，允许无 RNA 的坏死候选。坏死内的空腔不计入实质。
    meas=r['covered']>.45
    valid=v['tissue']&(r['covered']>.90)
    dye=np.maximum(np.abs(m['he_blue']),np.abs(m['he_eosin']))
    pale=(dye<max(5.,np.median(dye[valid])*.17))&(m['he_hetero']<np.median(m['he_hetero'][valid])*.57)
    dim=m['dapi']/np.median(m['dapi'][valid])
    clear_hole=(m['he_blank']>.64)|pale
    hole=(dim<.33)&clear_hole
    hole|=(dim<.10)&(m['peak_n']==0)&(r['total']<v['ref_total']*.03)
    dark=m['he_light']<np.median(m['he_light'][valid])*.38
    support=meas&~hole
    tissue=support&(r['covered']>=.75)
    mass=r['covered']*support
    a=quotient(r['total']*support,mass)
    b=quotient(r['rb']*support,mass)
    te=quotient(r['rb']*support,r['total']*support)
    level=np.maximum(a/v['ref_total'],b/v['ref_rb'])
    s=dict(covered=meas,gap=meas&hole,fold=dark&meas,support=support,tissue=tissue,dye=dye,dim=dim,
           total=a,rb=b,te=te,level=level,area_support=blur(mass),
           relative_total=a/v['ref_total'],relative_rb=b/v['ref_rb'],relative_te=te/v['ref_te'])
    s['robust']=tissue&(s['area_support']>.43)
    jump=np.gradient(blur(level,.85))
    s['gradient']=np.hypot(*jump)
    for key,threshold in [('low25',.25),('low',.4),('low55',.55)]:
        s[key]=components((level<threshold)&support,s['robust'])
    nuc=bins(z.x_um,z.y_um,tissue.shape)
    for k,values in [('bright',z.coherent&(z.peak>.46)&(z.contrast>.38)),
                     ('ghost',z.coherent&((z.peak<.32)|(z.contrast<.25))),
                     ('bright_he',z.coherent&(z.peak>.46)&(z.contrast>.38)&z.he_supported),
                     ('peak_sum',z.coherent*z.peak),('contrast_sum',z.coherent*z.contrast),
                     ('small_round',z.coherent&(z.area_um2<40)&(z.elongation<1.65)),
                     ('tall',z.coherent&(z.elongation>1.35)),
                     ('axis_y',z.coherent*(z.elongation>1.35)*np.sin(2*z.axis_rad)),
                     ('axis_x',z.coherent*(z.elongation>1.35)*np.cos(2*z.axis_rad))]:
        s[k]=accumulate(nuc,tissue.shape,values)
    cells=bins(df.x_um,df.y_um,tissue.shape)
    solid=df.dapi_link&df.adequate_rna
    mal=df.rough_celltype.isin(['Malig.cand','Malig.cand.low'])|df.wnn_identity_final.eq('Malig')
    my=df.rough_celltype.isin(['TAM','Microglia'])|df.wnn_identity_final.eq('TAM')
    for k,values in [('mal',mal),('immune',my),('hyp_mal',mal&(df.ng_hypoxia>=2)&solid),
                     ('stress_my',my&(df.ng_mac_stress>=2)&solid),('usable',solid),
                     ('valid_mal',mal&solid),('valid_my',my&solid),
                     ('unique_ok',df.paired_nucleus&solid&df.single_link),
                     ('wnn_olg',df.wnn_identity_final.eq('OLG')),('wnn_neuron',df.wnn_identity_final.eq('Neuron')),
                     ('multi_olg',(df.ng_myelin>=2)&solid),('multi_neuron',(df.ng_neuron>=3)&solid),
                     ('endo',df.wnn_identity_final.eq('Vascular')|(df.ng_endothelium>=3))]:
        s[k]=accumulate(cells,tissue.shape,values)
    for k in ['nuc','nuc_he','bright','bright_he','mal','valid_mal','immune','stress_my','hyp_mal','n_obj','usable']:
        signal=m[k] if k in m else s[k]
        s[k+'_density']=quotient(signal*support,mass,1.65)/MM2
    s['tissue_nuclearity']=s['bright_density']/np.maximum(1.,s['nuc_density'])
    s['mean_peak']=quotient(s['peak_sum'],m['nuc'])
    s['mean_contrast']=quotient(s['contrast_sum'],m['nuc'])
    s['spatial_olg']=quotient(s['wnn_olg'],m['n_obj'],3.)
    s['mal_prop']=quotient(s['mal'],m['n_obj'],3.)
    s['hypoxia']=1.e4*quotient(r['hypoxia']*support,r['total']*support,1.85)
    s['mac']=1.e4*quotient(r['mac_stress']*support,r['total']*support,1.85)
    s['myelin_nonmbp']=1.e4*quotient(r['myelin']-r['MBP'],r['total'],2.5)
    s['syn']=1.e4*quotient(r['SNAP25']+r['RBFOX3'],r['total'],2.5)
    s['wm_score']=np.minimum(v['myelin_per10k']/BRAIN_MIN,s['myelin_nonmbp']/20.)
    s['gm_score']=np.minimum(v['neuron_per10k']/62.,s['syn']/5.)
    for key in ['wm','gm']:
        s[key]=components((s[key+'_score']>=1)&(a>70)&support,s['robust'],.05,60)
    return s


def summarize_masks(sm,v,m,r,s):
    results=[]
    for kind in ['low','low25','low55','wm','gm']:
        for k in range(1,s[kind].max()+1):
            core=s[kind]==k
            d=distances(core)
            edge=(d>0)&(d<=180)&s['robust']&(s['level']>=.4)
            far=(d>=250)&(d<=510)&s['robust']&(s['level']>=.4)
            y,x=np.where(core)
            ii=np.argmin((x-np.median(x))**2+(y-np.median(y))**2)
            hotspot=np.argmax(np.where(edge,s['hyp_mal_density'],0))
            ey,ex=np.unravel_index(hotspot,core.shape)
            rec=dict(sample_id=sm,kind=kind,component=k,area_mm2=core.sum()*MM2,edge_area_mm2=edge.sum()*MM2,
                     center_x_um=int((x[ii]+.5)*G),center_y_um=int((y[ii]+.5)*G),
                     edge_x_um=int((ex+.5)*G),edge_y_um=int((ey+.5)*G),
                     xmin=int(x.min()*G),ymin=int(y.min()*G),xmax=int((x.max()+1)*G),ymax=int((y.max()+1)*G))
            for key,val in [('total_rel',s['relative_total']),('rb_rel',s['relative_rb']),('te_rel',s['relative_te']),
                            ('reject',m['fov_score_reject']),('he_texture',v['he_texture']),('he',v['he_ok']),
                            ('he_nuc',s['nuc_he_density']),('nuc',s['nuc_density']),('bright',s['bright_density']),
                            ('peak',s['mean_peak']),('contrast',s['mean_contrast']),('he_eosin',m['he_eosin']),
                            ('mal_prop',s['mal_prop']),('wnn_mal',v['mal119_fraction']),('olig',s['spatial_olg']),
                            ('myelin',v['myelin_per10k']),('non_mbp',s['myelin_nonmbp']),
                            ('neuron',v['neuron_per10k']),('syn',s['syn']),('rna',s['usable_density']),
                            ('tumor',s['valid_mal_density']),('cells',s['n_obj_density']),
                            ('hyp',s['hypoxia']),('mac',s['mac']),
                            ('hyp_mal',s['hyp_mal_density']),('my_stress',s['stress_my_density'])]:
                rec[key]=np.nanmedian(val[core])
                if edge.any():
                    rec['edge_'+key]=np.nanmedian(val[edge])
                    rec['edge_q80_'+key]=np.nanpercentile(val[edge].astype(float),80)
                if far.any():
                    rec['far_'+key]=np.nanmedian(val[far])
            rec['reg_frac']=v['he_ok'][core].mean()
            rec['fold_frac']=s['fold'][core].mean()
            rec['n_object']=m['n_obj'][core].sum()
            rec['n_prior']=m['prior'][core].sum()
            rec['n_unresolved']=m['ambiguous'][core].sum()
            results.append(rec)
    return results
