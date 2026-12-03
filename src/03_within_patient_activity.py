import os,sys,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
from scipy import stats
from statsmodels.stats.multitest import multipletests
O=RESULTS
A=pickle.load(open(D+'/all.pkl','rb')); S=pickle.load(open(D+'/samples.pkl','rb'))
Z={}; N={}
for g in ['GSE65391','GSE49454','GSE121239']:
    X=A[g][0]; s=S[g]; s=s.loc[s.index.intersection(X.columns)]; s=s[s.sle & s.sledai.notna()]
    cnt=s.groupby('subj').size(); rng=s.groupby('subj').sledai.agg(lambda x:x.max()-x.min())
    keep=cnt[(cnt>=2)&(rng>0)].index; s=s[s.subj.isin(keep)]
    X=X[s.index]; X=X[X.mean(axis=1)>X.mean(axis=1).quantile(0.25)]
    Xc=X.T.groupby(s.subj.values).transform(lambda c:c-c.mean()).T
    yc=s.sledai-s.groupby('subj').sledai.transform('mean')
    r=Xc.apply(lambda row: np.corrcoef(row.values,yc.values)[0,1],axis=1)
    df=len(s)-len(keep)-1
    Z[g]=np.arctanh(r); N[g]=df
    print(g,'patients',len(keep),'samples',len(s))
Zd=pd.DataFrame(Z); Zd=Zd.dropna(thresh=3)
# weighted stouffer on fisher z
zs=sum(Zd[g]*np.sqrt(N[g]-2) for g in Zd)/np.sqrt(len(Zd.columns))
w=pd.Series({g:N[g] for g in Zd}); rmeta=np.tanh((Zd*w).sum(axis=1)/w.sum())
p=2*stats.norm.sf(abs(zs)); R=pd.DataFrame({'r_within':rmeta,'z':zs,'p':p,'fdr':multipletests(p,method='fdr_bh')[1]}).join(np.tanh(Zd).add_prefix('r_'))
R['consistent']=(np.sign(Zd).eq(np.sign(rmeta),axis=0)).all(axis=1)
R=R.sort_values('z',ascending=False); R.to_csv(O+'/within_patient_sledai.csv')
print(R.head(40).round(3).to_string()); print(R.tail(15).round(3).to_string())
print('fdr<0.05 consistent pos',((R.fdr<.05)&R.consistent&(R.r_within>0)).sum(),'neg',((R.fdr<.05)&R.consistent&(R.r_within<0)).sum())
