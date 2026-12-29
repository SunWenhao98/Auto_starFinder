"""同片 HE/测序配准的只读图像接口。所有点按 x,y 列、行顺序，像素中心起算。"""
import argparse
import csv
import json
import os
import struct
from pathlib import Path
from xml.etree import ElementTree

import cv2 as cv
import numpy as np
import tifffile

cv.setNumThreads(min(4,int(os.environ.get("SLURM_CPUS_PER_TASK",1))))
cv.setRNGSeed(37)
cv.ocl.setUseOpenCL(False)


def cli(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--input_dir", type=Path, required=True)
    parser.add_argument("--output_dir", type=Path, required=True)
    return parser


def rows(path):
    with open(path, encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def table(path, records):
    with open(path, "x", encoding="utf-8", newline="") as f:
        writer=csv.DictWriter(f,list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def finish(args, result, name="summary"):
    with (args.output_dir/f"{name}.json").open("x") as f:
        json.dump(result,f,indent=2,ensure_ascii=False,allow_nan=False)
    print("Completed",str(result)[:520])


def ets(path,level,box=None):
    # 这批数据均为五维 RGB8 ETS，瓦片顺序见 Bio-Formats 8.5 CellSensReader。
    with open(path,'rb') as f:
        header=f.read(64)
        f.seek(struct.unpack_from('<Q',header,16)[0])
        more=f.read(160)
        codec=struct.unpack_from('<I',more,20)[0]
        tw,th=struct.unpack_from('<II',more,28)
        pos,n=struct.unpack_from('<QI',header,32)
        f.seek(pos)
        index=np.frombuffer(f.read(n*40),dtype="<u4").reshape(-1,10)
        chunks=index[index[:,5]==level].astype('int64')
        xy=chunks[:,1:3]*[tw,th]
        if box is None:
            x0=y0=0
            x1,y1=xy.max(0)+[tw,th]
        else:
            x0,y0,x1,y1=map(int,box)
        out=np.full((y1-y0,x1-x0,3),255,dtype=np.uint8)
        keep=(xy[:,0]<x1)&(xy[:,0]+tw>x0)&(xy[:,1]<y1)&(xy[:,1]+th>y0)
        sel=np.flatnonzero(keep)
        offsets=chunks[:,6]+(chunks[:,7]<<32)
        for idx in sel[np.argsort(offsets[sel])]:
            x,y=xy[idx]
            a,b,c,d=max(x0,x),max(y0,y),min(x1,x+tw),min(y1,y+th)
            f.seek(int(offsets[idx]))
            buf=np.frombuffer(f.read(chunks[idx,8]),np.uint8)
            # 本批次未压缩瓦片 componentOrder=1，OpenCV 解码 JPEG 也返回 BGR
            tile=buf.reshape(th,tw,3) if codec==0 else cv.imdecode(buf,cv.IMREAD_COLOR)
            out[b-y0:d-y0,a-x0:c-x0]=tile[b-y:d-y,a-x:c-x,::-1]
    return out


def ome(path,level):
    with tifffile.TiffFile(path) as f:
        px=ElementTree.fromstring(f.ome_metadata).find(".//{*}Pixels")
        unit=float(px.attrib['PhysicalSizeX'])
        series=f.series[0]
        h,w=series.shape
        im=series.levels[level].asarray(maxworkers=2)
    return im,unit,(h,w)


def resize(im,ratio,method=cv.INTER_AREA):
    return cv.resize(im,None,fx=ratio,fy=ratio,interpolation=method)


def normalize(im,q=(1,99.8)):
    lo,hi=np.percentile(im[::6,::6],q)
    return np.clip((im.astype('float32')-lo)*(255/max(hi-lo,1.e-6)),0,255).astype('uint8')


def thumbnail(im,edge=850):
    return resize(im,min(1,edge/max(im.shape[:2])))


def put(path,im,quality=95):
    if im.ndim==3:
        im=im[:,:,::-1]
    cv.imwrite(str(path),im,[cv.IMWRITE_JPEG_QUALITY,quality])
