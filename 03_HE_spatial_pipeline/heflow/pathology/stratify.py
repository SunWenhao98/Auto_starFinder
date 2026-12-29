"""分开表达组织表型、局部配准质量和分割对象的可用性。"""
from configparser import ConfigParser

import numpy as np
import pandas as pd
from scipy import ndimage as nd

from heflow.pathology.contours import roi
from heflow.pathology.domains import BOX,distances

TARGETS=['Necrosis','PAN','PNZ','LE']


def read_criteria(path):
    """边缘形态门槛单独传入，保持筛查组件及复核键不变。"""
    ini = ConfigParser(interpolation=None)
    with path.open(encoding='utf-8-sig') as f:
        ini.read_file(f)
    return ini['boundary']


def domains(s,c,lesions,edges,brain,criteria):
    shape=s['tissue'].shape
    region=np.full(shape,'Other',dtype='<U18')
    grade=np.full(shape,'',dtype='<U1')
    segment=np.full(shape,'',dtype='<U8')
    region[(s['gm']>0)|(s['wm']>0)]='Brain_like'
    region[s['low']>0]='Low_other'
    region[c['dist40']<0]='Internal_review'
    region[c['check']>0]='Low_review'
    grade[c['check']>0]='C'
    if brain:
        region[c['le10']]='LE'
        grade[c['le10']]=brain[0]['grade']
    core=c['core']>0
    region[core]='Necrosis'
    for d in lesions:
        if d['grade']!='C':
            grade[c['core']==int(d['component'])]=d['grade']
    if core.any():
        region[c['edge']]='Edge_unresolved'
        grade[c['edge']]=''
        allowed=c['band_support']&c['tumor_support']&~c['vessel']
        for d in edges:
            hit=roi(shape,d['roi_xy_um'])&allowed
            if d['feature']=='PAN':
                hit &= (c['hyper'] >= criteria.getfloat('pan_min_hyper'))
                hit &= (c['stain'] >= criteria.getfloat('pan_min_stain'))
                hit &= (c['nuc_ratio'] >= criteria.getfloat('pan_min_nuc_ratio'))
                hit &= (c['he_ratio'] > criteria.getfloat('pan_he_ratio_gt'))
            if d['feature']=='PNZ':
                hit &= (c['hyper'] < criteria.getfloat('pnz_hyper_lt'))
                hit &= (c['stain'] < criteria.getfloat('pnz_stain_lt'))
            lab,n=nd.label(hit,BOX)
            hit &= np.bincount(lab.ravel())[lab] >= criteria.getint('min_connected_bins')
            region[hit]=d['feature']
            grade[hit]='C' if d['feature']=='Rim_review' else 'B'
            segment[hit]=d['segment']
    region[~s['robust']]='Thin_support'
    region[s['fold']]='Dark_review'
    region[s['gap']]='Gap'
    region[~s['covered']]='Uncovered'
    grade[~s['robust']|s['fold']]=''
    return dict(region=region,grade=grade,segment=segment,d_gap_um=distances(s['gap']))


def object_use(df):
    # TE 可读数不参与入组，避免人为剔除低 rbRNA 造成翻译上调假象。
    core=df.region.eq('Necrosis')
    signal=df.dapi_link&df.adequate_rna
    paired=df.paired_nucleus&df.adequate_rna
    single=paired&df.single_link
    supported=df.robust&~df.fold&~df.gap
    caution=df.region.isin(['Low_other','Low_review','Internal_review','Rim_review'])
    primary=single&supported&df.he_regional&~df.technical_caution&~core&~caution
    expanded=signal&supported&~core
    evidence=np.select([single,paired,signal,df.dapi_link,df.adequate_rna],
                       ['Paired_unique','Paired_competing','DAPI_RNA','Nuclear_only','RNA_only'],default='Limited')
    return dict(evidence=evidence,paired_rna=paired,paired_te=df.paired_nucleus&df.te_precision,
                core_review=core&single&supported&df.he_regional,niche_primary=primary,
                niche_expanded=expanded,te_descriptive=primary&df.te_precision)


def transfer_qc(sources,plate,sm):
    counts=pd.read_csv(sources/plate/'counts.csv')
    t=counts.loc[(counts.sample_id==sm)&counts.reference.ne('unlabelled')&counts.hint_joint].copy()
    t['n_agree']=t.n*t.reference.eq(t.expression_hint)
    summary=t.groupby('expression_hint')[['n','n_agree']].sum()
    summary['agreement']=summary.n_agree/summary.n
    # 用本样本可比较簇筛出具备足够支持的解读线索，不假设真实未知簇与参考簇同分布。
    summary['allow_hint']=(summary.n>=100)&(summary.agreement>=.90)
    return summary


def assign_lineage(df,summary):
    unresolved=df.rough_celltype.isin(['necrosis','unresolved'])
    concordant=df.hint_joint&df.expression_hint.isin(summary.index[summary.allow_hint])
    proposed=unresolved&df.paired_rna&df.single_link&concordant
    cell=df.rough_celltype.mask(unresolved,'unresolved')
    cell=cell.mask(proposed,df.expression_hint+'_candidate')
    return dict(new_hint=proposed,lineage_review=cell,niche_identity=cell.where(df.niche_primary,'not_in_primary'))
