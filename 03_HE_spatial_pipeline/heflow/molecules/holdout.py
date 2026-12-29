"""指定留出板，使用其余板的全队列标记进行交叉核对。"""
from pathlib import Path

import numpy as np
import pandas as pd

from heflow.molecules.lineage import train,references,marker_matrix,classify
from heflow.registration.section import cli,rows,finish

p=cli(__doc__)
p.add_argument('--panel',type=Path,required=True)
p.add_argument('--markers',type=Path,required=True)
p.add_argument('--plate',required=True)
args=p.parse_args()
samples=rows(args.input_dir/'samples.csv')
groups=rows(args.panel)
plate=args.plate
genes=sorted(set(g for d in groups for g in d['marker_genes'].split()))
model,reference=train(plate,samples,args.markers,genes,groups)
print('Fitted iterations',model.n_iter_)
fold=args.output_dir/plate
fold.mkdir()
reference.to_csv(fold/'reference.csv',index=False)
# sklearn 的二分类只导出 classes_[1] 相对 classes_[0] 的一个系数向量。
labels = model.classes_[1:] if len(model.classes_) == 2 else model.classes_
pd.DataFrame(model.coef_,columns=genes,index=labels).assign(
    intercept=model.intercept_).to_csv(fold/'coefficients.csv',index_label='anchor')
stats=[]
n=0
for j in samples:
    if j['plate']!=plate:
        continue
    sm=j['sample_id']
    print('Testing',sm)
    df,counts,x=marker_matrix(args.markers/sm/'markers'/sm,genes)
    pred=classify(model,df,x,counts,genes,groups)
    pred.to_csv(args.output_dir/(sm+'.csv.gz'),mode='x',index=False,float_format='%.9g')
    pred['reference']=references(df,groups).fillna('unlabelled')
    pred['sample_id']=sm
    pred['plate']=plate
    pred['depth']=pd.cut(df.totalRNA,[0,99,199,399,799,np.inf],labels=['1-99','100-199','200-399','400-799','800+'])
    keys=['plate','sample_id','depth','reference','expression_hint','hint_strong','hint_agrees119','hint_joint']
    stats.append(pred.groupby(keys,observed=True,dropna=False).size().rename('n').reset_index())
    n+=len(pred)
pd.concat(stats).to_csv(fold/'counts.csv',index=False)
finish(args,dict(plate=plate,train=int(reference.n.sum()),iterations=int(model.n_iter_[0]),n=n), plate)
