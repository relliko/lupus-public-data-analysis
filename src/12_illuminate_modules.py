import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import sys,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'04_module_mixed_models.py')).read().split('def scores')[0])
from scipy import stats
X,M=pickle.load(open(D+'/illuminate.pkl','rb'))
def scores(X):
    Z=X.sub(X.mean(axis=1),axis=0).div(X.std(axis=1),axis=0)
    return pd.DataFrame({m.replace('/','_').replace('(','_').replace(')',''):Z.loc[Z.index.intersection(g)].mean() for m,g in MOD.items()})
S=scores(X)
num=lambda c: pd.to_numeric(M[c],errors='coerce')
d=S.copy(); d['sle']=(M.group=='SLE').astype(int); d['sledai']=num('sledai_at_baseline'); d['dsdna']=np.log10(num('antidsdna_at_baseline (iu)').clip(lower=1))
d['lowC3']=(M['c3base (low < 0.9 g/l; normal >= 0.9 g/l; h = high)']=='L').astype(float); d['lowC4']=(M['c4base (low < 0.1 g/l; normal >= 0.1 g/l; h = high)']=='L').astype(float)
d['age']=num('age_at_baseline'); d['sex']=M['Sex']; d['race']=M['race']; d['batch']=M['batch']
out=[]
for m in S.columns:
    a=d.loc[d.sle==1,m]; b=d.loc[d.sle==0,m]; g=(a.mean()-b.mean())/np.sqrt((a.var()+b.var())/2)
    out.append((m,'SLE_vs_HC',g,stats.ttest_ind(a,b).pvalue,len(a)))
    s=d[d.sle==1].dropna(subset=['sledai','dsdna','age'])
    for y in ['sledai','dsdna','lowC3','lowC4']:
        f=f'{m} ~ {y} + age + C(sex) + C(race) + C(batch)'
        fit=smf.ols(f,s).fit(); sd=s[y].std()
        out.append((m,y,fit.params[y]*sd,fit.pvalues[y],len(s)))   # SD of module per SD of predictor
R=pd.DataFrame(out,columns=['module','test','effect','p','n'])
R.to_csv(O+'/illuminate_modules.csv',index=False)
print(R.pivot(index='module',columns='test',values='effect').round(3).to_string())
print(R.pivot(index='module',columns='test',values='p').map(lambda x:f'{x:.1e}').to_string())
# partial: plasmablast vs sledai adjusting IFN
s=d[d.sle==1].dropna(subset=['sledai','dsdna','age'])
for f in ['sledai ~ Plasmablast + IFN + dsdna + lowC3 + age + C(sex)+C(race)+C(batch)','sledai ~ IFN + age + C(sex)+C(race)+C(batch)','sledai ~ Plasmablast + age + C(sex)+C(race)+C(batch)']:
    fit=smf.ols(f,s).fit(); print(f); print(fit.params.filter(regex='Plasma|IFN|dsdna|lowC3').round(3).to_dict(), fit.pvalues.filter(regex='Plasma|IFN|dsdna|lowC3').map(lambda x:f'{x:.1e}').to_dict())
print(d[d.sle==1][['sledai']].describe().T)
