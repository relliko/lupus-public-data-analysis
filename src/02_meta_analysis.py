import os,sys,re; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
from scipy import stats
from statsmodels.stats.multitest import multipletests
O=RESULTS
A=pickle.load(open(D+'/all.pkl','rb'))
def num(s): return pd.to_numeric(s,errors='coerce')
S={}  # gse -> DataFrame(sample, subject, sle(bool), sledai, visit)
G,M=A['GSE65391']; M=M[M.set!='Technical_Replicate']
S['GSE65391']=pd.DataFrame({'subj':M.subject,'sle':M['disease state']=='SLE','sledai':num(M.sledai),'visit':num(M.visit),'tissue':'WB'})
G,M=A['GSE49454']
sub=M.title.str.extract(r'^(.*?)V(\d+)$')
S['GSE49454']=pd.DataFrame({'subj':sub[0].fillna(M.title),'sle':M.group=='SLE','sledai':num(M.sledai),'visit':num(sub[1]).fillna(1),'tissue':'WB'})
G,M=A['GSE61635']
S['GSE61635']=pd.DataFrame({'subj':M.index,'sle':M.diagnosis.str.contains('SLE'),'sledai':np.nan,'visit':1,'tissue':'WB'})
G,M=A['GSE50772']
S['GSE50772']=pd.DataFrame({'subj':M.index,'sle':M['disease status']=='SLE','sledai':np.nan,'visit':1,'tissue':'PBMC'})
G,M=A['GSE121239']
sub=M.title.str.extract(r'PBMC_(SLE\d+)_v(\d+)')
S['GSE121239']=pd.DataFrame({'subj':sub[0].fillna(M.title),'sle':M['disease state']!='Healthy','sledai':num(M.sledai),'visit':num(sub[1]).fillna(1),'tissue':'PBMC'})
G,M=A['GSE81622']
S['GSE81622']=pd.DataFrame({'subj':M.index,'sle':M.title.str.startswith('SLE'),'sledai':np.nan,'visit':1,'tissue':'PBMC'})
pickle.dump(S,open(D+'/samples.pkl','wb'))
# case-control effect sizes, first visit per subject
ES={}; VAR={}
for g,s in S.items():
    X=A[g][0]; s=s.loc[s.index.intersection(X.columns)]
    s=s.sort_values('visit').groupby('subj').head(1)
    X=X[s.index]; X=X[X.mean(1)>X.mean(1).quantile(0.25)]  # drop low-expressed
    a=X.loc[:,s.sle.values]; b=X.loc[:,~s.sle.values]; n1,n2=a.shape[1],b.shape[1]
    sp=np.sqrt(((n1-1)*a.var(1)+(n2-1)*b.var(1))/(n1+n2-2))
    d=(a.mean(1)-b.mean(1))/sp; J=1-3/(4*(n1+n2)-9); gg=d*J
    v=(n1+n2)/(n1*n2)+gg**2/(2*(n1+n2))
    ES[g]=gg; VAR[g]=v; print(g,'SLE',n1,'HC',n2,'genes',len(gg))
E=pd.DataFrame(ES); V=pd.DataFrame(VAR)
ok=E.notna().sum(1)>=5; E=E[ok]; V=V[ok]
w=1/V; fe=(E*w).sum(1)/w.sum(1); Q=(w*(E.sub(fe,axis=0))**2).sum(1); k=E.notna().sum(1)
C=w.sum(1)-(w**2).sum(1)/w.sum(1); tau2=((Q-(k-1))/C).clip(lower=0)
ws=1/(V.add(tau2,axis=0)); re_=(E*ws).sum(1)/ws.sum(1); se=np.sqrt(1/ws.sum(1)); z=re_/se
p=2*stats.norm.sf(abs(z)); fdr=multipletests(p,method='fdr_bh')[1]
I2=((Q-(k-1))/Q).clip(lower=0)
R=pd.DataFrame({'g_meta':re_,'se':se,'z':z,'p':p,'fdr':fdr,'I2':I2,'k':k,'n_same_sign':(np.sign(E).eq(np.sign(re_),axis=0)).sum(1)}).join(E.add_prefix('g_'))
R=R.sort_values('z',ascending=False); R.to_csv(O+'/meta_sle_vs_hc.csv')
print('sig fdr<0.01 & |g|>0.8:',((R.fdr<0.01)&(R.g_meta.abs()>0.8)).sum())
print(R.head(30)[['g_meta','fdr','I2','n_same_sign']].round(3).to_string())
print(R.tail(20)[['g_meta','fdr','I2','n_same_sign']].round(3).to_string())
