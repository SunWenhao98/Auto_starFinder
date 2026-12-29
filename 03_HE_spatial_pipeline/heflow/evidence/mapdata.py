"""同片栅格。整数格为 160 个测序像素，表达域平滑不改变原始分子汇总。"""
from pathlib import Path
import cv2 as cv
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

from heflow.registration.landmarks import sample_field

G=22.72


def bins(x,y,shape):
    return np.ravel_multi_index((np.floor(y/G).astype(int),np.floor(x/G).astype(int)),shape,mode='clip')


def accumulate(key,shape,weight=None):
    return np.bincount(key,weights=weight,minlength=np.prod(shape)).reshape(shape)


def blockmean(im,shape,side):
    h,w=shape
    crop=np.zeros((h*side,w*side),dtype=im.dtype)
    crop[:im.shape[0],:im.shape[1]]=im
    return crop.reshape(h,side,w,side).mean(axis=(1,3),dtype='float32')


def blur(a,sigma=2):
    return gaussian_filter(a.astype('float64'),sigma,mode='constant',truncate=3.5)


def quotient(a,b,sigma=2):
    return blur(a,sigma)/np.maximum(blur(b,sigma),1.e-5)


def data(job,nuclei):
    sm=job['sample_id']
    mol=pd.read_csv(Path(job['mol'])/'molecules.csv.gz',low_memory=False)
    support=pd.read_csv(nuclei/sm/'object_support.csv.gz',low_memory=False)
    cells=mol.merge(support,on='unique_cell_id',how='left',validate='1:1')
    z=pd.read_csv(nuclei/sm/'nuclei.csv.gz')
    return cells,z


def make_maps(job,df,z,zoom):
    spot=Path(job['spot'])
    reg=Path(job['reg'])
    sm=job['sample_id']
    raw=dict(np.load(spot/'grid.npz'))
    dims=raw['total'].shape
    ix=bins(df.x_um,df.y_um,dims)
    features=dict()
    def add(key,weight):
        features[key]=accumulate(ix,dims,weight)
    df['malig107']=df.rough_celltype.isin(['Malig.cand','Malig.cand.low'])
    df['myeloid107']=df.rough_celltype.isin(['TAM','Microglia'])
    df['mal_hyp']=df.malig107&(df.ng_hypoxia>=2)
    df['my_stress']=df.myeloid107&(df.ng_mac_stress>=2)
    for key in ['malig107','myeloid107','mal_hyp','my_stress','totalRNA','rbRNA','dapi_link','he_clear',
                'paired_nucleus','single_link','adequate_rna','te_precision','rna_compact','near_shift24']:
        add(key,df[key])
    add('n_obj',np.ones(len(df)))
    add('paired_ok',df.paired_nucleus&df.adequate_rna)
    add('mal119',df.wnn_identity_final.eq('Malig'))
    add('tam119',df.wnn_identity_final.eq('TAM'))
    add('olig107',df.rough_celltype.isin(['OLG','OLG_like']))
    add('vasc107',df.rough_celltype.eq('Vascular'))
    add('prior',df.rough_celltype.eq('necrosis'))
    add('ambiguous',df.rough_celltype.eq('unresolved'))
    add('c19',df.single_cluster.eq(19)&(job['track_c19']=='1'))
    add('low_umi',df.totalRNA.lt(100))
    jx=bins(z.x_um,z.y_um,dims)
    zz=z.coherent.astype(float)
    for key,weight in [('peak_n',None),('nuc',zz),('small',z.area_um2<12),('nuc_he',zz*z.he_supported),
                       ('nuc_area',z.area_um2*zz),('elong',zz*(z.elongation>1.65)),
                       ('sin2',zz*np.sin(z.axis_rad*2)),('cos2',zz*np.cos(z.axis_rad*2)),
                       ('deep',zz*(z.z23>.25))]:
        features[key]=accumulate(jx,dims,weight)
    xx,yy=np.meshgrid((np.arange(dims[1])+.5)*G,(np.arange(dims[0])+.5)*G)
    for chan in ['he','if']:
        gr=dict(np.load(reg/(chan+'_grid.npz')))
        for item in ['dist_verified_um','ncc','jacobian_ratio']:
            features[chan+'_'+item]=sample_field(gr[item],xx,yy,gr['first'],gr['grid_step'])
        features[chan+'_local']=sample_field(gr['clear'].astype(float),xx,yy,gr['first'],gr['grid_step'])
    im=np.load(zoom/sm/'he.npy',mmap_mode='r')
    blue=blockmean(im[:,:,2],dims,40)
    red=blockmean(im[:,:,0],dims,40)
    green=blockmean(im[:,:,1],dims,40)
    features['he_blue']=blue-red
    features['he_eosin']=red-green
    features['he_light']=(red+green+blue)/3
    features['he_hetero']=np.sqrt(np.maximum(0,blockmean(im[:,:,0].astype('float32')**2,dims,40)-red**2))
    features['he_blank']=blockmean((im.min(axis=2)>=241),dims,40)
    features['dapi']=blockmean(np.load(zoom/sm/'dapi.npy',mmap_mode='r'),dims,40)
    features['dapi23']=blockmean(np.load(zoom/sm/'slice.npy',mmap_mode='r'),dims,40)
    channels=np.load(reg/'if_channels.npz')
    for label,key in [('ca9','561-CA9'),('cd31','647-CD31'),('cd144','488-CD144'),('if_dapi','DAPI')]:
        features[label]=blockmean(channels[key],dims,20)
    fov=pd.read_csv(spot/'decoding.csv')
    fov_idx=np.full(dims,-1)
    mindist=np.full(dims,np.inf)
    for i,t in enumerate(fov.itertuples()):
        dx=xx/.142-t.x0_px-1024
        dy=yy/.142-t.y0_px-1024
        dst=dx**2+dy**2
        keep=(dst<mindist)&(abs(dx)<1024)&(abs(dy)<1024)
        fov_idx[keep]=i
        mindist[keep]=dst[keep]
    for k in ['tile','score_reject','codebook_fraction','raw_points']:
        features['fov_'+k]=np.where(fov_idx<0,np.nan,fov[k].to_numpy()[fov_idx])
    return raw,features


def derived(raw,m):
    # 组织候选允许低读数，需有覆盖，至少有实测组织信号。空白和技术问题另记。
    n=raw['total']
    rb=raw['rb']
    cov=raw['covered']
    d=m['dapi']
    detected=(cov>.45)&((n>80)|(d>max(1.,np.percentile(d,93)*.055))|(m['nuc']>0))
    den=quotient(n,cov)
    rd=quotient(rb,cov)
    te=quotient(rb,n)
    base=detected&(cov>.9)&(n>70)
    tot0,rb0,te0=[float(np.percentile(a[base],60)) for a in [den,rd,te]]
    v=dict(tissue=detected,ref_total=tot0,ref_rb=rb0,ref_te=te0,
           relative_total=den/tot0,relative_rb=rd/rb0,relative_te=te/te0,
           pre_total=den,pre_rb=rd,pre_te=te,nuc_density=blur(m['nuc'])*1.e6/G**2,
           unlinked=1-quotient(m['dapi_link'],m['n_obj']),small_peaks=quotient(m['small'],m['peak_n']),
           axis_order=np.hypot(blur(m['sin2']),blur(m['cos2']))/np.maximum(.01,blur(m['nuc'])))
    validif=(m['if_dist_verified_um']<96)&(m['if_dapi']>0)
    v['if_ok']=validif
    v['he_ok']=(m['he_dist_verified_um']<89)&(m['he_jacobian_ratio']>.7)&(m['he_jacobian_ratio']<1.35)
    for k in ['ca9','cd31','cd144']:
        v[k+'_mean']=quotient(m[k]*validif,validif,1.4)
    for k in ['hypoxia','mac_stress','myeloid','neuron','myelin','astro','microglia','endothelium','mural','HBB',
              'glioma_program','cycling','mes','glycolysis','SMAD3','SPP1','HMOX1','CA9','VEGFA','NDRG1','HILPDA']:
        v[k+'_per10k']=quotient(raw[k],n,2.5)*1.e4
    for k in ['ambiguous','prior','malig107','myeloid107','olig107','vasc107','mal_hyp','my_stress','paired_ok','mal119','c19']:
        v[k+'_fraction']=quotient(m[k],m['n_obj'])
    v['he_texture']=blur(m['he_hetero'])
    v['pre_hypoxia']=quotient(raw['hypoxia'],cov)
    v['pre_mac']=quotient(raw['mac_stress'],cov)
    return v
