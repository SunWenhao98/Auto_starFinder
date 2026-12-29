"""全 FOV 技术记录和原始层抽核选择。基于分割前双低域、标记域和固定对照分层。"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

from heflow.pathology.domains import read_maps
from heflow.evidence.mapdata import G
from heflow.registration.section import cli,rows,finish

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--sources',type=Path,required=True)
p.add_argument('--screen',type=Path,required=True)
args=p.parse_args()
results=[]
src={j['sample_id']:j for j in rows(args.input_dir/'molecular.csv')}
for job in rows(args.analysis):
    sm=job['sample_id']
    v,m,r=read_maps(args.sources,sm)
    s=dict(np.load(args.screen/sm/'screen.npz'))
    tile=pd.read_csv(Path(job['mol'])/'tiles.csv')
    decoded=pd.read_csv(Path(job['spot'])/'decoding.csv').drop(columns=['x0_px','y0_px'])
    result=tile.merge(decoded,on='tile',how='left',validate='1:1')
    n=pd.read_csv(Path(job['mol'])/'molecules.csv.gz',usecols=['tile','single_cluster'])
    result['n_107']=result.tile.map(n.tile.value_counts()).fillna(0).astype(int)
    result['n_c19']=result.tile.map(n.tile[(job['track_c19']=='1')&(n.single_cluster==19)].value_counts()).fillna(0).astype(int)
    nxy=np.nan_to_num(m['fov_tile'],nan=0).astype(int)
    def counts(values):
        return np.bincount(nxy.ravel(),values.ravel(),minlength=result.tile.max()+1)[result.tile.to_numpy()]
    area=counts(s['tissue'])
    focus=job['audit_component']
    low=s['low']>0 if not focus else s['low']==int(focus)
    regions={'low':low,'high':s['level']>=.85,'white':s['wm']>0,'gray':s['gm']>0,'hyp':s['hypoxia']>140,'gaps':s['gap']}
    for name,val in regions.items():
        result[name]=counts(val&s['tissue'] if name!='gaps' else val)/np.maximum(area,1)
    result['covered_mm2']=area*G**2/1.e6
    result['spot_yield']=result.raw_points/result.spots
    result['te_pre']=counts(r['rb'])/np.maximum(1,counts(r['total']))
    result['edge_mix']=np.minimum(result.low,1.-result.low)
    x_max=[]
    z_max=[]
    z_last=[]
    d_last=[]
    n_round=[]
    for t in result.itertuples():
        folder=Path(job['position_dir'])/Path(t.filename).stem
        path=folder/'log/log_global.txt'
        txt=path.read_text(errors='replace') if path.is_file() else ''
        triples=re.findall(r'Shifted by\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)',txt)
        n_round.append(len(triples))
        xyz=np.asarray(triples[-10:],dtype=float)
        if len(xyz)==10:
            xy=np.linalg.norm(xyz[:,:2],axis=1)
            x_max.append(float(xy.max()))
            z_max.append(np.abs(xyz[:,2]).max())
            z_last.append(xyz[-1,2])
            d_last.append(xy[-1])
        else:
            for ary in [x_max,z_max,z_last,d_last]:
                ary.append(np.nan)
    result['n_shift_records']=n_round
    result['max_xy_shift_px']=x_max
    result['max_abs_z_shift']=z_max
    result['last_xy_shift_px']=d_last
    result['last_z_shift']=z_last
    ok=(result.n_107>=15)&(area>=65)
    k=int(job['audit_per_group'])
    keep={}
    for name,cnt,thres in [('n_c19',20,10),('low',k,.10),('edge_mix',k,.14),
                            ('white',min(3,k),.35),('gray',min(3,k),.35),('high',k,.5)]:
        pool=result.loc[ok&(result[name]>=thres)&~result.tile.isin(keep)]
        if name=='high':
            pool=pool.loc[pool.low<.015]
        # 同层内分位抽样，避免只抽取信号或质量最极端的 FOV。
        pool=pool.sort_values([name,'tile'])
        positions=((np.arange(min(cnt,len(pool)))+.5)*len(pool)/max(min(cnt,len(pool)),1)).astype(int)
        for t in pool.iloc[positions].tile:
            keep[t]=name
    result['audit_role']=result.tile.map(keep)
    point=src[sm]['point_file']
    result['spot_file']=point.replace('goodPoints_','allSpots_').replace('_tri.csv','.csv')
    result['intensity_file']=point.replace('goodPoints_','global_goodSpots_goodAllIntensity_').replace('_tri.csv','_NeThresh0_tri.csv')
    print(sm,len(result),'selected',len(keep),'raw DAPI FOVs')
    results.append(result)
table=pd.concat(results,ignore_index=True)
selected=table[table.audit_role.notna()]
table.to_csv(args.output_dir/'fov_qc.csv',index=False,float_format='%.9g')
selected.to_csv(args.output_dir/'audit_tiles.csv',index=False,float_format='%.9g')
finish(args,dict(tiles=len(table),selected=len(selected),samples=selected.sample_id.nunique(),
                 num_shift_complete=int(table.max_xy_shift_px.notna().sum()),
                 n_raw=int(table.spots.sum()),n_points=int(table.raw_points.sum()),
                 est_gb_raw_dapi=round(len(selected)*2048**2*46*2/1e9,1)))
