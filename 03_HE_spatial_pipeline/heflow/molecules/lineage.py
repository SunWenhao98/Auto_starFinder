"""按板留出的粗谱系交叉核对。模型只用 totalRNA 标记，分数不解释为校准概率。"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression


def marker_matrix(root,genes):
    df=pd.read_csv(root/'cells.csv.gz')
    with np.load(root/'markers.npz') as m:
        col=pd.Index(m['genes']).get_indexer(genes)
        if col.min()<0 or not np.array_equal(df.original_barcode,m['barcodes']):
            raise ValueError('Unmatched features or barcodes')
        counts=m['counts'][:,col]
    x=np.log1p(1.e4*counts/df.totalRNA.to_numpy()[:,None])
    return df,counts,x


def references(df,groups):
    # 仅用原 107 明确簇，不将 unresolved、坏死、混合簇和低置信恶性用作参照。
    labels={t:d['anchor_107'] for d in groups for t in d['tags_107'].split()}
    return df.rough_celltype.map(labels)


def train(plate,samples,src,genes,groups):
    blocks=[]
    labels=[]
    reports=[]
    for j in samples:
        if j['plate']==plate:
            continue
        df,counts,x=marker_matrix(src/j['sample_id']/'markers'/j['sample_id'],genes)
        use=(df.totalRNA>=150)&(df.genes>=65)
        ref=references(df,groups)
        for group,ii in ref[use].groupby(ref[use],observed=True).groups.items():
            selected=ii.to_numpy()
            if len(selected)>900:
                rng=np.random.default_rng(19571+int(j['seed_offset'])+len(reports))
                selected=rng.choice(selected,900,replace=False)
            blocks.append(x[selected])
            labels.extend([group]*len(selected))
            reports.append(dict(sample_id=j['sample_id'],plate=j['plate'],group=group,n=len(selected)))
    print('Fitting',plate,len(labels),flush=True)
    clf=LogisticRegression(C=.2,penalty='l2',solver='lbfgs',max_iter=500)
    clf.fit(np.vstack(blocks),np.asarray(labels))
    return clf,pd.DataFrame(reports)


def classify(clf,df,x,counts,genes,groups):
    prob=clf.predict_proba(x)
    choice=prob.argmax(axis=1)
    winner=clf.classes_[choice]
    score=prob.max(axis=1)
    support=np.zeros(len(df),int)
    agree=np.zeros(len(df),bool)
    for d in groups:
        selected=winner==d['anchor_107']
        j=np.isin(genes,d['marker_genes'].split())
        support[selected]=(counts[selected][:,j]>0).sum(axis=1)
        if d['wnn_119']:
            agree[selected]=df.wnn_identity_final.eq(d['wnn_119']).to_numpy()[selected]
    agree&=(winner!='Malig_like')|df.wnn_identity_source.eq('supported_25').to_numpy()
    strong=(score>=.75)&(support>=2)&(df.totalRNA>=100)&(df.genes>=50)
    return pd.DataFrame(dict(unique_cell_id=df.unique_cell_id,expression_hint=winner,expression_score=score,
        hint_n_genes=support,hint_agrees119=agree,hint_strong=strong,hint_joint=strong&agree))
