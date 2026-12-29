"""按测序坐标生成对象附表与全部格点。主注释、组织身份与细胞证据分列。"""
from pathlib import Path

import numpy as np
import pandas as pd

from heflow.pathology.domains import read_maps,MM2,distances
from heflow.evidence.mapdata import G,bins,data
from heflow.registration.section import cli,rows,finish
from heflow.pathology.stratify import read_criteria,domains,object_use,transfer_qc,assign_lineage,TARGETS

p=cli(__doc__)
for name in ['analysis','sources','screen','bands','volume','fov','holdout','lesions','edges','brain','criteria']:
    p.add_argument('--'+name,type=Path,required=True)
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
info=next(a for a in rows(args.input_dir/'seq.csv') if a['sample_id']==sm)
out=args.output_dir/sm
out.mkdir()
print('Linking domains',sm)
v,m,r=read_maps(args.sources,sm)
s=dict(np.load(args.screen/sm/'screen.npz'))
c=dict(np.load(args.bands/sm/'bands.npz'))
lesions,edges,brain=([d for d in rows(src) if d['sample_id']==sm] for src in (args.lesions,args.edges,args.brain))
a=domains(s,c,lesions,edges,brain,read_criteria(args.criteria))
df,z=data(job,args.sources/'nuclei')
tiles=pd.read_csv(args.fov)
tiles=tiles.loc[tiles.sample_id==sm,['tile','score_reject','codebook_fraction','spot_yield','max_xy_shift_px','max_abs_z_shift']]
df=df.merge(tiles,on='tile',how='left',validate='m:1')
depth=pd.read_csv(args.volume/sm/'depth.csv.gz')
df=df.merge(depth,on=['unique_cell_id','tile'],how='left',validate='1:1')
pred=pd.read_csv(args.holdout/(sm+'.csv.gz'))
df=df.merge(pred,on='unique_cell_id',how='left',validate='1:1')
if df[['expression_hint','score_reject','dapi_link']].isna().any().any():
    raise ValueError('Incomplete annotation links')
dims=s['tissue'].shape
ix=bins(df.x_um,df.y_um,dims)
df['flat']=ix
# 距离仅在该处存在相应参考区时定义。无参考的格点不能被视作零距离。
grid={**a}
for name in ['covered','gap','fold','tissue','robust','area_support','low25','low','low55','level','wm','gm',
             'relative_rb','relative_total','relative_te','hypoxia','mac','mal_prop','myelin_nonmbp','syn',
             'nuc_density','nuc_he_density','bright_density','stress_my_density','hyp_mal_density',
             'usable','unique_ok','valid_mal','valid_my','hyp_mal','stress_my','immune','mal','bright','ghost']:
    grid[name]=s[name]
for name in ['he_ok','if_ok','myelin_per10k','neuron_per10k','myeloid_per10k','endothelium_per10k','HBB_per10k']:
    grid[name]=v[name]
for name in ['ca9','cd31','cd144']:
    grid[name+'_if']=np.where(v['if_ok'],v[name+'_mean'],np.nan)
for name in ['nuc','nuc_he','peak_n','prior','ambiguous','c19','n_obj','totalRNA','rbRNA',
             'fov_tile','fov_score_reject','he_dist_verified_um','if_dist_verified_um','he_blank',
             'he_hetero','dapi','dapi23','he_light','he_eosin','dapi_link','paired_ok','malig107','mal119']:
    grid[name]=m[name]
grid['d_le_um']=distances(c['le10'])
for name in ['core','check','dist25','dist40','dist55','core25','core55','le4','le10','le18','dist_outer']:
    grid[name]=c[name]
for name in ['ref','edge','tumor_support','band_support','vessel']:
    grid[name]=c.get(name,np.zeros(dims,bool))
for name in ['nuc_ratio','he_ratio','hyper','stain','nuc_order','he_dark','dapi_dark']:
    grid[name]=c.get(name,np.full(dims,np.nan))
grid['measured_fraction']=r['covered']
for name,x in r.items():
    if x.shape==dims and name!='covered':
        grid['pre_'+name]=x
for name in ['dist25','dist40','dist55','d_le_um','d_gap_um','dist_outer']:
    grid[name]=np.where(np.isfinite(grid[name]),grid[name],np.nan)
fields=['region','grade','segment','gap','robust','fold','wm','gm','low','relative_total','relative_rb','relative_te',
        'd_gap_um','d_le_um','dist25','dist40','dist55','hypoxia','mac','mal_prop','ca9_if','he_ok','if_ok','le4','le18']
df=pd.concat([df,pd.DataFrame({k:grid[k].ravel()[ix] for k in fields})],axis=1)
df['technical_caution']=(df.score_reject>=.5)|(df.max_xy_shift_px>150)|(df.max_abs_z_shift>=10)
df=pd.concat([df,pd.DataFrame(object_use(df))],axis=1)
bench=transfer_qc(args.holdout,info['plate'],sm)
bench.to_csv(out/'hint_audit.csv')
df=pd.concat([df,pd.DataFrame(assign_lineage(df,bench))],axis=1)
# 同一对象可有分子状态和空间位置，邻域线索不替代物体自身的分子证据。
df['mal_proxy']=df.rough_celltype.isin(['Malig.cand','Malig.cand.low'])|df.wnn_identity_final.eq('Malig')
df['my_proxy']=df.rough_celltype.isin(['TAM','Microglia'])|df.wnn_identity_final.eq('TAM')
df['hyp_mal_proxy']=df.mal_proxy&(df.ng_hypoxia>=2)&df.dapi_link&df.adequate_rna
df['stress_my_proxy']=df.my_proxy&(df.ng_mac_stress>=2)&df.dapi_link&df.adequate_rna
df['local_role']=df.region.mask(df.region.eq('Necrosis'),'Necrotic_domain').mask(
    df.region.eq('Necrosis')&df.core_review,'Core_residual_review')
for name in TARGETS:
    if name=='Necrosis':
        continue
    here=df.region.eq(name)
    df.loc[here,'local_role']=name+'_location'
    df.loc[here&df.niche_primary,'local_role']=name+'_supported_object'
    df.loc[here&df.niche_primary&df.my_proxy&~df.mal_proxy,'local_role']=name+'_myeloid_like'
    df.loc[here&df.niche_primary&df.mal_proxy&~df.my_proxy,'local_role']=name+'_tumor_like'
df['near_gap']=df.d_gap_um<=(2*G)
df['stable_core']=df.region.eq('Necrosis')&pd.Series(c['core25'].ravel()[ix])
front=['unique_cell_id','sample_id','original_barcode','cell_barcode','single_cluster','manual_annotation',
       'rough_celltype','wnn_identity_final','region','grade','segment','local_role','lineage_review','new_hint',
       'evidence','niche_identity','niche_primary','niche_expanded','core_review','te_descriptive',
       'x_um','y_um','flat','dist40','totalRNA','rbRNA','genes','global_te','scan','he_x_px','he_y_px']
df=df[front+[k for k in df.columns if k not in front]]
opt=dict(index=False,compression={'method':'gzip','compresslevel':3},float_format='%.8g')
print('Writing objects',len(df))
df.to_csv(out/'objects.csv.gz',**opt)
light=front+['d_gap_um','d_le_um','technical_caution','he_regional','paired_rna','paired_te','hyp_mal_proxy','stress_my_proxy']
df[light].to_csv(out/'niche.csv.gz',**opt)
for name in ['single_link','niche_primary','niche_expanded','paired_te','core_review','new_hint','technical_caution']:
    grid[name]=np.bincount(ix,df[name],minlength=np.prod(dims)).astype('int32').reshape(dims)
yy,xx=np.indices(dims)
g=pd.DataFrame(dict(sample_id=sm,flat=np.arange(xx.size),row_bin=yy.ravel(),col_bin=xx.ravel(),
                    x_um=(xx.ravel()+.5)*G,y_um=(yy.ravel()+.5)*G,
                    **{k:val.ravel() for k,val in grid.items()}))
g.to_csv(out/'grid.csv.gz',**opt)
meta=dict(sample_id=sm,scan=job['scan'],rows=dims[0],cols=dims[1],bin_um=G,
          n=len(df),cells_primary=int(df.niche_primary.sum()),n_core_residual=int(df.core_review.sum()),
          ref_total=float(v['ref_total']),ref_rb=float(v['ref_rb']),ref_te=float(v['ref_te']),
          region_mm2={k:float((a['region']==k).sum()*MM2) for k in TARGETS})
finish(args,meta)
