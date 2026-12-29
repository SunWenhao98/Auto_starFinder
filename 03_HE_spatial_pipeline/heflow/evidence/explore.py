"""叠合同片证据并生成审阅用的等比例热图缩略图。"""
from pathlib import Path
import cv2 as cv
import numpy as np

from heflow.registration.section import cli,finish,rows,put,normalize
from heflow.evidence.mapdata import G,data,make_maps,derived,blur

p=cli(__doc__)
p.add_argument('--analysis',type=Path,required=True)
p.add_argument('--zoom',type=Path,required=True)
p.add_argument('--nuclei',type=Path,required=True)
args=p.parse_args()
job, = rows(args.analysis)
sm=job['sample_id']
out=args.output_dir/sm
out.mkdir()
print(sm,'assembling imaging and molecular grids')
df,z=data(job,args.nuclei)
raw,m=make_maps(job,df,z,args.zoom)
v=derived(raw,m)
np.savez_compressed(out/'features.npz',**m)
np.savez_compressed(out/'fields.npz',**v)

# 审阅用等比例缩略图。颜色只用于样本内定位，不用于跨样本定量。
height,width=raw['total'].shape
ratio=width/height
cols=3 if ratio>=1.68 else 5 if ratio<.76 else 4
size=int(1350/cols)
nw,nh=(size,int(size/ratio)) if ratio>=.88 else (int(size*.88),min(int(size*.88/ratio),410))
res=min(nw/width,nh/height)
nw,nh=round(res*width),round(res*height)
blk=(19,32,43)
ink=(235,240,246)
mask=v['tissue']
def panel(a,name,bounds=None,ok=None,isimage=False,box=False):
    if not isimage:
        valid=(mask if ok is None else ok)&np.isfinite(a)
        if bounds is None:
            low,high=np.percentile(a[valid],[2,98.5]) if valid.any() else (0.,1.)
        else:
            low,high=bounds
        image=np.clip(np.nan_to_num((a-low)/max(1.e-8,high-low))*255,0,255).astype('uint8')
        image=cv.applyColorMap(image,cv.COLORMAP_VIRIDIS)[:,:,::-1].copy()
        image[~valid]=(67,74,83)
        name+=f'  {low:.2g} - {high:.2g}'
    else:
        image=a
    a=cv.resize(image,(nw,nh),interpolation=cv.INTER_AREA if isimage else cv.INTER_LINEAR)
    if box:
        step=1000 if width*G>=4200 else 500
        for i in range(step,int(width*G),step):
            x=round(i/G*res)
            cv.line(a,(x,0),(x,nh-1),(86,96,111),1)
        for i in range(step,int(height*G),step):
            y=round(i/G*res)
            cv.line(a,(0,y),(nw-1,y),(86,96,111),1)
        name+=f'  grid {step}um'
    a=cv.copyMakeBorder(a,26,2,(size-nw)//2,(size-nw+1)//2,cv.BORDER_CONSTANT,value=blk)
    cv.putText(a,name,(3,18),cv.FONT_HERSHEY_SIMPLEX,min(.48,size*.00166),ink,1,cv.LINE_AA)
    return a
he=np.load(Path(job['reg'])/'aligned_he.npy',mmap_mode='r')
dapi=np.load(args.zoom/sm/'dapi.npy',mmap_mode='r')
dapi=cv.resize(dapi,(nw*2,nh*2),interpolation=cv.INTER_AREA)
dapi=cv.cvtColor(normalize(dapi),cv.COLOR_GRAY2RGB)
views=[panel(he,sm+' HE',isimage=True,box=True),panel(dapi,'DAPI',isimage=True),
       panel(v['nuc_density'],'Nuclei / mm2'),panel(v['small_peaks'],'Small peak fraction',(0,.6)),
       panel(v['relative_total'],'total / ref',(0,1.5)),panel(v['relative_rb'],'rb / ref',(0,1.5)),
       panel(v['pre_te'],'Pooled TE',(0,.55),mask&(v['pre_total']>=20)),
       panel(m['fov_score_reject'],'FOV rejected',(0,.8),raw['covered']>.45),
       panel(v['pre_hypoxia'],'Hypoxia / bin'),panel(v['hypoxia_per10k'],'Hypoxia / 10k',ok=mask&(v['pre_total']>60)),
       panel(v['ca9_mean'],'IF CA9',ok=mask&v['if_ok']),panel(v['pre_mac'],'Mac stress / bin'),
       panel(v['malig107_fraction'],'Malig 107',(0,1)),panel(v['mal_hyp_fraction'],'Hypoxic Malig'),
       panel(v['my_stress_fraction'],'Stress myeloid'),panel(v['paired_ok_fraction'],'HE+DAPI+RNA',(0,1)),
       panel(v['neuron_per10k'],'Neuron / 10k',ok=mask&(v['pre_total']>90)),
       panel(v['myelin_per10k'],'Myelin / 10k',ok=mask&(v['pre_total']>90)),
       panel(v['vasc107_fraction'],'Vascular'),
       panel(v['ambiguous_fraction'],'Unresolved'),panel(v['prior_fraction'],'Prior necrosis',(0,1)),
       panel(v['he_ok'].astype(float),'HE support',(0,1)),panel(v['mal119_fraction'],'Malig 119',(0,1)),
       panel(v['HBB_per10k'],'HBB / 10k',ok=mask&(v['pre_total']>60))]
if cols==5:
    views.append(panel(v['microglia_per10k'],'Microglia / 10k',ok=mask&(v['pre_total']>90)))
put(out/'map.jpg',np.vstack([np.hstack(views[i:i+cols]) for i in range(0,len(views),cols)]),92)
finish(args,dict(sample_id=sm,n=int(len(df)),nuclei=len(z),shape=mask.shape,bin_um=G,
                 ref_total=v['ref_total'],ref_rb=v['ref_rb'],ref_te=v['ref_te']))
