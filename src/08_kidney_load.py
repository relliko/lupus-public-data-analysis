import os,sys,re,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
from scipy import stats
O=RESULTS
gi=pd.read_csv(D+'/hs_gene_info.gz',sep='\t',usecols=[1,2],dtype=str); e2s=dict(zip(gi.GeneID,gi.Symbol))
def entrez(X):
    X=X.apply(pd.to_numeric,errors='coerce'); X.index=[e2s.get(re.sub(r'_at$','',i)) for i in X.index]
    X=X[X.index.notna()]; return X.groupby(level=0).mean()
def rm(gse,suffix=''):
    X,M=read_matrix(gse+suffix) if not suffix else read_matrix_f(gse+suffix); return X,M
def read_matrix_f(name):
    import load; return load.read_matrix(name)
K={}
X,M=read_matrix('GSE32591'); X=entrez(X)
for comp,key in [('Glom','Glomeruli'),('TI','Tubulointerstitium')]:
    s=M.source_name_ch1.str.startswith(key); K[f'ERCB_{comp}']=(X.loc[:,s.values],M[s].source_name_ch1.str.contains('LN').map({True:'LN',False:'CTRL'}))
X,M=read_matrix('GSE112943'); G=to_genes(X,'GPL10558'); s=M.tissue.isin(['Kidney Control','Lupus Nephritis'])
K['GSE112943_kidney']=(G.loc[:,s.values],M[s].tissue.map({'Lupus Nephritis':'LN','Kidney Control':'CTRL'}))
X,M=read_matrix('GSE200306'); X=X.apply(pd.to_numeric,errors='coerce')
t=M.title.str.lower(); code=M.title.str.extract(r'\[(.*)\]')[0]; comp=np.where(t.str.contains('glom')|(M.source_name_ch1.str.contains('Healthy')&code.str.contains(r'(XNG|YG)')),'Glom','TI'); first=t.str.contains('first'); hc=M.source_name_ch1.str.contains('Healthy')
M['comp']=comp; M['first']=first; M['hc']=hc; M['pt']=t.str.extract(r'patient (\d+)')[0]
M['resp']=M['clinical response group'].fillna('HC')
pickle.dump((X,M),open(D+'/gse200306.pkl','wb'))
for c in ['Glom','TI']:
    s=(M.comp==c)&(hc|first); K[f'GSE200306_{c}']=(X.loc[:,s.values],np.where(hc[s],'CTRL','LN'))
X,M=read_matrix('GSE113342'); X=X.apply(pd.to_numeric,errors='coerce')
src=M.source_name_ch1; M['comp']=np.where(src.str.contains('glom'),'Glom','TI'); M['first']=src.str.contains('first'); M['hc']=src.str.contains('donor|control',case=False)
M['pt']=M.title.str.extract(r'Patient (\d+)')[0]; M['resp']=M['12 month response']
pickle.dump((X,M),open(D+'/gse113342.pkl','wb'))
for c in ['Glom','TI']:
    s=(M.comp==c)&(M.hc|M['first']); K[f'GSE113342_{c}']=(X.loc[:,s.values],np.where(M.hc[s],'CTRL','LN'))
pickle.dump(K,open(D+'/kidney.pkl','wb'))
for k,(X,y) in K.items(): print(k,X.shape,pd.Series(y).value_counts().to_dict())
