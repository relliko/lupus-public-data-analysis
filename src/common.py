import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import gzip, io, pandas as pd, numpy as np, os, pickle
D=DATA
def read_matrix(gse):
    meta={}; lines=[]
    with gzip.open(f'{D}/{gse}_series_matrix.txt.gz','rt',errors='replace') as f:
        intab=False
        for l in f:
            if l.startswith('!series_matrix_table_begin'): intab=True; continue
            if l.startswith('!series_matrix_table_end'): break
            if intab: lines.append(l)
            elif l.startswith('!Sample_'):
                parts=l.rstrip('\n').split('\t'); k=parts[0]; v=[p.strip('"') for p in parts[1:]]
                if k=='!Sample_characteristics_ch1':
                    # each line one field
                    key=None
                    vals=[]
                    for x in v:
                        if ': ' in x: kk,vv=x.split(': ',1); key=key or kk; vals.append(vv)
                        else: vals.append(None)
                    kk=key or 'char'
                    while kk in meta: kk+='_'
                    meta[kk]=vals
                else:
                    kk=k[8:]
                    while kk in meta: kk+='_'
                    meta[kk]=v
    X=pd.read_csv(io.StringIO(''.join(lines)),sep='\t',index_col=0)
    X.columns=[c.strip('"') for c in X.columns]; X.index=[str(i).strip('"') for i in X.index]
    M=pd.DataFrame(meta); M.index=M['geo_accession']
    return X,M
def annot(gpl):
    rows=[]
    with gzip.open(f'{D}/{gpl}.annot.gz','rt',errors='replace') as f:
        t=False
        for l in f:
            if l.startswith('!platform_table_begin'): t=True; next(f); continue
            if l.startswith('!platform_table_end'): break
            if t:
                p=l.split('\t'); rows.append((p[0],p[2]))
    a=pd.DataFrame(rows)
    a.columns=['ID','sym']; a=a[a.sym!='']; a=a[~a.sym.str.contains('///')]
    return dict(zip(a.ID,a.sym))
def to_genes(X,gpl):
    m=annot(gpl); X=X.apply(pd.to_numeric,errors='coerce')
    if X.max().max()>100: X=np.log2(X.clip(lower=1))
    X=X.loc[X.index.isin(m.keys())]; X['sym']=[m[i] for i in X.index]
    X['mean']=X.drop(columns='sym').mean(1)
    X=X.sort_values('mean',ascending=False).drop_duplicates('sym').set_index('sym').drop(columns='mean')
    return X
