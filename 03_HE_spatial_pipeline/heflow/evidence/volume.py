"""按分层抽取视野，检查原始 DAPI、所有候选光点和末轮光学信号。"""
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd
import tifffile

from heflow.evidence.depth_support import z_profile,chemistry
from heflow.registration.section import cli,rows,finish

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--tiles',type=Path,required=True)
args=p.parse_args()
j, = rows(args.analysis)
sm=j['sample_id']
paths=pd.read_csv(args.tiles)
tiles=paths[paths.sample_id==sm]
out=args.output_dir/sm
out.mkdir()
cells=pd.read_csv(Path(j['mol'])/'molecules.csv.gz',
                  usecols=['tile','column','row','z','unique_cell_id','ref_x_px','ref_y_px'])
with np.load(Path(j['spot'])/'grid.npz') as src:
    dims=src['total'].shape
    pix=src['bin_px'].item()
src=Path(j['ref_dapi']).parents[1]/'ref/raw-refDAPI'
reports=[]
layers=[]
grids=[]
for r in tiles.itertuples():
    print('3D audit',sm,r.tile,r.audit_role)
    df=cells[cells.tile==r.tile].copy()
    # 分割中心来自 0 基的 DAPI 网格或分子中心，Z 允许 ±3 层。
    xy=df[['column','row']].to_numpy()-np.floor([r.column_coord_obs,r.row_coord_obs])
    x,y=np.floor((xy+.5)/4.).astype(int).T
    z=df.z.to_numpy(int)
    with tifffile.TiffFile(src/r.filename) as f:
        stack=f.asarray(maxworkers=2)
    vol=np.stack([cv.resize(im,(512,512),interpolation=cv.INTER_AREA) for im in stack])
    del stack
    evidence=z_profile(vol,x,y,z)
    depth=pd.DataFrame(evidence)
    depth['unique_cell_id']=df.unique_cell_id.to_numpy()
    depth['tile']=r.tile
    layers.append(depth)
    # 只汇总当前 FOV 内部，去掉距边缘 100 个原始像素，避免跨视野的边缘重复。
    root=Path(j['position_dir'])/Path(r.filename).stem
    raw=pd.read_csv(root/r.spot_file,usecols=['x','y','z','intensity'])
    cols=['x','y','z','intensity','Gene']+['round011_NeighborSum_ch'+str(i) for i in range(1,4)]
    good=pd.read_csv(root/r.intensity_file,usecols=cols,dtype={'Gene':'category'})
    if len(raw)!=r.spots or len(good)!=r.raw_points:
        raise ValueError(f'Inconsistent decode source {sm} {r.tile} {len(raw)} {len(good)}')
    measures=chemistry(good)
    ygrid,xgrid=np.indices(dims)
    dx=(xgrid+.5)*pix-r.x0_px
    dy=(ygrid+.5)*pix-r.y0_px
    full=(np.maximum(np.abs(dx-1024),np.abs(dy-1024))+pix/2<=924).ravel()
    field=np.flatnonzero(full)
    def key(q):
        u=((q.x.to_numpy()-.5+r.x0_px)//pix).astype(int)
        v=((q.y.to_numpy()-.5+r.y0_px)//pix).astype(int)
        return np.ravel_multi_index((v,u),dims,mode='clip')
    good_ix=key(good)
    def bc(indices,weights=None):
        return np.bincount(indices,weights,minlength=full.size)[field]
    raw_ix=key(raw)
    grid=pd.DataFrame(dict(tile=r.tile,flat=field,raw_spots=bc(raw_ix),good=bc(good_ix),
                           raw_intensity=bc(raw_ix,raw.intensity),raw_sat=bc(raw_ix,raw.intensity>=255)))
    for k,values in measures.items():
        grid[k]=bc(good_ix,values)
    grids.append(grid)
    reports.append(dict(tile=r.tile,role=r.audit_role,n=len(df),nz=len(vol),mean_z=float(z.mean()),
                        xy_offset=float(np.max(np.abs(xy-df[['ref_x_px','ref_y_px']].to_numpy()+[r.x0_px,r.y0_px]))),
                        support=depth.depth_support.mean(),xy_null=depth.depth_xy_shift.mean(),
                        z_null=depth.depth_z_shift.mean(),n_raw=len(raw),n_good=len(good),
                        te=measures['n_rb'].mean(),strong=measures['n_strong'].mean(),
                        te_strong=measures['n_strong_rb'].sum()/max(1,measures['n_strong'].sum())))
result=pd.concat(layers,ignore_index=True)
result.to_csv(out/'depth.csv.gz',index=False,float_format='%.7g')
pd.concat(grids,ignore_index=True).to_csv(out/'optics.csv.gz',index=False,float_format='%.7g')
pd.DataFrame(reports).to_csv(out/'tiles.csv',index=False,float_format='%.7g')
finish(args,dict(sample_id=sm,n_tiles=len(tiles),n_objects=len(result),n_raw=sum(v['n_raw'] for v in reports),
                 n_good=sum(v['n_good'] for v in reports),depth_supported=int(result.depth_support.sum()),
                 xy_null=float(result.depth_xy_shift.sum()),z_null=int(result.depth_z_shift.sum())))
