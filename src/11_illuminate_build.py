import os,sys,re,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
import statsmodels.formula.api as smf
from scipy import stats
O=RESULTS
mp=dict(l.rstrip('\n').split('\t') for l in open(D+'/hta_map.tsv'))
chunks=[]
for ch in pd.read_csv(D+'/GSE88884_ILLUMINATE1and2_SLEbaselineVsHealthy_preprocessed.txt.gz',sep='\t',index_col=0,chunksize=20000):
    ch.index=[i.split(':')[0] for i in ch.index]; ch=ch[ch.index.isin(mp.keys())]; chunks.append(ch.astype('float32'))
X=pd.concat(chunks); X['sym']=[mp[i] for i in X.index]; X['m']=X.drop(columns='sym').mean(axis=1)
X=X.sort_values('m',ascending=False).drop_duplicates('sym').set_index('sym').drop(columns='m')
_,M=read_matrix('GSE88884')
cel=M.supplementary_file.str.extract(r'_(A\d+\.CEL)')[0]; M.index=cel
X=X[[c for c in X.columns if c in M.index]]; M=M.loc[X.columns]
print(X.shape, M.group.value_counts().to_dict())
pickle.dump((X,M),open(D+'/illuminate.pkl','wb'))
