"""核实金字塔读取与物理尺度，导出用于粗匹配的图像。"""
import numpy as np
from heflow.registration.section import cli,rows,ets,ome,normalize,put,thumbnail,finish

parser=cli(__doc__)
parser.add_argument('--calibration',type=str,required=True)
parser.add_argument('--modality',choices=['he','dapi'],required=True)
args=parser.parse_args()
scans={r['scan']:r for r in rows(args.input_dir/'scans.csv')}
cal=rows(args.calibration)
seq=rows(args.input_dir/'seq.csv')
out=args.output_dir
if args.modality == 'he':
    m, = cal
    name=m['scan']
    level=int(m['scale_level'])
    print("HE",name)
    im=ets(scans[name]['ets'],level)
    rgb=im[int(m['level_h'])//2,int(m['level_w'])//2].astype(int)
    diff=rgb-[int(m[c]) for c in 'rgb']
    scale=float(m['um_x'])*2**level
    param=dict(bioformats_rgb_error=diff.tolist(),level=level)
    disp=im
else:
    m, = seq
    name=m['sample_id']
    print('DAPI',name)
    level=3
    images, = rows(args.input_dir/'images.csv')
    im,unit,base_shape=ome(images['refDAPI'],level)
    scale=unit*2**level
    param=dict(shape0=base_shape,level=level,quantiles=np.percentile(im[::7,::7],[0,5,25,50,75,90,99,99.9,100]).tolist())
    disp=normalize(im,(5,99.6))
put(out/(name+'.jpg'),thumbnail(disp))
np.savez(out/(name+'.npz'),image=im,scale=scale)
finish(args,dict(name=name,shape=im.shape,scale=scale,**param), args.modality)
