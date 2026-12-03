import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import sys,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'04_module_mixed_models.py')).read().split('res=[]')[0])
from sklearn.metrics import roc_auc_score
res=[]
for g in ['GSE65391','GSE121239','GSE49454']:
    X=A[g][0]; M=A[g][1]; s=S[g]; s=s.loc[s.index.intersection(X.columns)]; s=s[s.sle&s.sledai.notna()]
    sc=scores(X[s.index]); sc.columns=[c.replace('/','_').replace('(','_').replace(')','') for c in sc.columns]
    d=sc.join(s).sort_values(['subj','visit'])
    d['next_sledai']=d.groupby('subj').sledai.shift(-1)
    d=d.dropna(subset=['next_sledai'])
    d['flare']=((d.next_sledai-d.sledai)>=4).astype(int)   # SELENA-like: rise ≥4
    print(g,'transitions',len(d),'flares',d.flare.sum(),'patients',d.subj.nunique())
    for m in sc.columns:
        f=f'flare ~ {m} + sledai'
        try:
            fit=smf.gee(f,'subj',d,family=__import__('statsmodels.api').api.families.Binomial()).fit()
            res.append((g,m,fit.params[m],fit.pvalues[m],roc_auc_score(d.flare,d[m]) if d.flare.nunique()>1 else np.nan))
        except Exception as e: print(m,e)
R=pd.DataFrame(res,columns=['cohort','module','logOR_perSD_adj_current_sledai','p','AUC_alone'])
R.to_csv(O+'/flare_prediction.csv',index=False); print(R.round(3).to_string(index=False))
