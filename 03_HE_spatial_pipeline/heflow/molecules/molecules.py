"""在测序参考轮坐标中关联 107、119、原始矩阵与分子空间分布，不读入整个 AnnData。"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.sparse import csr_matrix

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--input_dir',type=Path,required=True)
p.add_argument('--output_dir',type=Path,required=True)
args=p.parse_args()
job, = list(csv.DictReader((args.input_dir/'molecular.csv').open()))
sm=job['sample_id']
info=next(r for r in csv.DictReader((args.input_dir/'seq.csv').open()) if r['sample_id']==sm)
out=args.output_dir/sm
out.mkdir()
panels={r['program']:r['genes'].split() for r in csv.DictReader((args.input_dir/'panels.csv').open())}
print(sm,'Joining 107 + tile coordinates + 119')
cols=['sample_id','cell_barcode','original_barcode','expression_cluster','manual_annotation','rough_celltype',
      'nCount_totalRNA','nFeature_totalRNA','nCount_rbRNA','nFeature_rbRNA']
df=pd.read_csv(info['metadata'],usecols=cols,dtype={'cell_barcode':str,'original_barcode':np.int64})
df=df.rename(columns={'expression_cluster':'single_cluster','nCount_totalRNA':'totalRNA','nCount_rbRNA':'rbRNA',
                      'nFeature_totalRNA':'genes','nFeature_rbRNA':'rb_genes'})
cells=pd.read_csv(info['center_csv'],usecols=['cell_barcode','column','row','z','gridc_gridr_tilenum'])
cells['tile']=cells.pop('gridc_gridr_tilenum').str.split(',').str[2].astype(int)
cells=cells.rename(columns={'cell_barcode':'original_barcode'})
df=df.join(cells.set_index('original_barcode'),on='original_barcode',validate='1:1')
wnncols=['sample_id','original_barcode','unique_cell_id','expression_cluster','identity_final','identity_source',
         'annotation_status','low_depth','review_25','cnv_cluster_05']
wnn=pd.read_csv(job['wnn'],usecols=wnncols,low_memory=False)
wnn=wnn.rename(columns={a:'wnn_'+a for a in wnncols[3:]})
keys=['sample_id','original_barcode']
df=df.join(wnn.set_index(keys),on=keys,validate='1:1')
if df[['unique_cell_id','tile']].isna().any().any() or not df.sample_id.eq(sm).all():
    raise ValueError('Missing 107 to center / 119 cell correspondence')
geom=json.loads((Path(info['ref_dapi']).parent/f'joint_{info["reference_round"]}_refDAPI_canvas.json').read_text())
y0,x0=geom['canvas_origin_yx']
orig=pd.read_csv(info['origin_csv'],usecols=['tile','column_coord_obs','row_coord_obs'])
joint=pd.read_csv(info['joint_csv'])
joint['tile']=joint.filename.str.extract(r'Position(\d+)',expand=False).astype(int)
fov=orig.join(joint.set_index('tile'),on='tile',validate='1:1')
fov['x0_px']=fov.global_x-x0
fov['y0_px']=fov.global_y-y0
fov.to_csv(out/'tiles.csv',index=False)
df=df.join(fov.set_index('tile')[['x0_px','y0_px','column_coord_obs','row_coord_obs']],on='tile',validate='m:1')
if df[['x0_px','y0_px']].isna().any().any():
    raise ValueError('Missing mosaic tile')
df['ref_x_px']=df.column-df.pop('column_coord_obs')+df.pop('x0_px')
df['ref_y_px']=df.row-df.pop('row_coord_obs')+df.pop('y0_px')
df['x_um']=(df.ref_x_px+.5)*.142
df['y_um']=(df.ref_y_px+.5)*.142
df['global_te']=df.rbRNA/df.totalRNA
print(sm,'Reading selected raw CSR layers')
with h5py.File(info['h5ad'],'r') as handle:
    var=pd.Index(handle['var/gene'].asstr()[:])
    ids=pd.Index(handle['obs/original_barcode'].asstr()[:].astype('int64'))
    reorder=ids.get_indexer(df.original_barcode)
    if (reorder<0).any():
        raise ValueError('Missing h5ad cell')
    genes=sorted(set().union(*panels.values())&set(var))
    missing=sorted(set().union(*panels.values())-set(var))
    for layer,count in [('totalRNA_raw','totalRNA'),('rbRNA_raw','rbRNA')]:
        obj=handle['layers/'+layer]
        mat=csr_matrix((obj['data'][:],obj['indices'][:],obj['indptr'][:]),shape=obj.attrs['shape'])
        sums=mat.sum(axis=1).A1[reorder]
        if not np.array_equal(sums,df[count].to_numpy()):
            raise ValueError(f'Raw count mismatch for {count}, n={np.sum(sums!=df[count].to_numpy())}')
        if layer=='totalRNA_raw':
            sub=mat[:,var.get_indexer(genes)].toarray()[reorder].astype('int32')
            signal=pd.DataFrame(sub,columns=genes)
            for panel,targets in panels.items():
                present=[g for g in targets if g in signal]
                df['rna_'+panel]=signal[present].sum(axis=1).astype('int32')
                if len(targets)>1:
                    df['ng_'+panel]=signal[present].gt(0).sum(axis=1).astype('int16')
        del mat
print(sm,'Streaming assigned molecules')
# 按原坐标对分子和对应分割中心求差，平移量在同一 FOV 内抵消。
pf=pq.ParquetFile(job['points'])
n=len(df)
barcodes=df.original_barcode.to_numpy()
lookup=np.full(max(int(cells.original_barcode.max()),int(barcodes.max()))+1,-1,dtype=np.int32)
lookup[barcodes]=np.arange(n)
x,y,z=[df[k].to_numpy() for k in ('column','row','z')]
total=np.zeros((9,n))
for batch in pf.iter_batches(batch_size=500000,columns=['cell_barcode','x','y','z'],use_threads=True):
    ids=lookup[batch.column('cell_barcode').to_numpy()]
    sel=ids>=0
    ids=ids[sel]
    dx=(batch.column('x').to_numpy()[sel]-x[ids])*.142
    dy=(batch.column('y').to_numpy()[sel]-y[ids])*.142
    dz=batch.column('z').to_numpy()[sel]-z[ids]
    d2=dx*dx+dy*dy
    for j,v in enumerate([None,dx,dy,d2,dx*dx,dx*dy,d2>10**2,dz,dz*dz]):
        total[j]+=np.bincount(ids,weights=v,minlength=n)
n_mol=total[0]
mx,my,r2,xx,xy,far,mz,zz=total[1:]/np.maximum(n_mol,1)
df['n_assigned_molecules']=n_mol.astype(int)
df['rna_centroid_shift_um']=np.hypot(mx,my)
df['rna_rms_um']=np.sqrt(r2)
df['rna_far10_fraction']=far
df['rna_z_sd_slices']=np.sqrt(np.maximum(zz-mz*mz,0))
df['rna_anisotropy']=np.hypot(2*(xy-mx*my),2*xx-r2-mx*mx+my*my)/np.maximum(1.e-6,r2-mx*mx-my*my)
df.to_csv(out/'molecules.csv.gz',index=False,float_format='%.7g',compression={'method':'gzip','compresslevel':2})
res=dict(sample_id=sm,n_cells=n,n_input_centers=len(cells),n_fov=len(fov),n_joint_fov=len(joint),
         n_points=pf.metadata.num_rows,n_107_assigned=int(n_mol.sum()),n_count_diff=int((n_mol!=df.totalRNA).sum()),
         totalRNA_sum=int(df.totalRNA.sum()),rbRNA_sum=int(df.rbRNA.sum()),median_rms_um=float(df.rna_rms_um.median()),
         highest_coordinate=[float(df.x_um.max()),float(df.y_um.max())],missing_genes=missing)
with (args.output_dir/'summary.json').open('x') as f:
    json.dump(res,f,indent=2)
print('Completed',res)
