import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import sys,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'09_kidney_vs_control.py')).read().split('LG={}')[0])
import statsmodels.formula.api as smf
rows=[]; generows=[]
for name,norm in [('GSE200306',{'complete response':'CR','Partial Response':'PR','No Response':'NR'}),('GSE113342',{'complete':'CR','partial':'PR','none':'NR'})]:
    X,M=pickle.load(open(D+f'/{name.lower()}.pkl','rb')); X=X.dropna()
    M=M[~M.hc].copy(); M['R']=M.resp.map(norm)
    for c in ['Glom','TI']:
        m=M[(M.comp==c)]; Xc=X[m.index]; S=scores(Xc)
        b=m[m['first']]
        # baseline: CR vs NR, and responder(CR+PR) vs NR
        for contrast,(A,B) in {'CR_vs_NR':(['CR'],['NR']),'anyResp_vs_NR':(['CR','PR'],['NR'])}.items():
            ia=b.index[b.R.isin(A)]; ib=b.index[b.R.isin(B)]
            for mod in S.columns:
                t=stats.ttest_ind(S.loc[ia,mod],S.loc[ib,mod]); d=(S.loc[ia,mod].mean()-S.loc[ib,mod].mean())/np.sqrt((S.loc[ia,mod].var()+S.loc[ib,mod].var())/2)
                rows.append((name,c,'baseline',contrast,mod,len(ia),len(ib),d,t.pvalue))
            if name=='GSE200306' and contrast=='anyResp_vs_NR':
                t=stats.ttest_ind(Xc[ia],Xc[ib],axis=1); d=(Xc[ia].mean(axis=1)-Xc[ib].mean(axis=1))/np.sqrt((Xc[ia].var(axis=1)+Xc[ib].var(axis=1))/2)
                g=pd.DataFrame({'d_resp_minus_NR':d,'p':t.pvalue}); g['fdr']=multipletests(g.p.fillna(1),method='fdr_bh')[1]; g['comp']=c; generows.append(g)
        # change first->second within patient
        piv=S.join(m[['pt','first','R']]).groupby(['pt','first']).mean(numeric_only=True)
        for mod in S.columns:
            w=piv[mod].unstack('first').dropna()
            if w.shape[1]<2: continue
            delta=(w[False]-w[True]); R=m.groupby('pt').R.first().reindex(delta.index)
            for grp in ['CR','PR','NR']:
                dd=delta[R==grp]
                if len(dd)>=3: rows.append((name,c,'change_2nd_minus_1st',grp,mod,len(dd),0,dd.mean()/dd.std(),stats.ttest_1samp(dd,0).pvalue))
R=pd.DataFrame(rows,columns=['dataset','comp','analysis','contrast','module','nA','nB','effect','p'])
R.to_csv(O+'/kidney_response_modules.csv',index=False)
pd.set_option('display.width',250)
print(R[R.analysis=='baseline'].pivot_table(index=['module'],columns=['dataset','comp','contrast'],values='effect').round(2).to_string())
print(R[R.analysis=='baseline'].pivot_table(index=['module'],columns=['dataset','comp','contrast'],values='p').map(lambda x:f'{x:.2g}').to_string())
print(R[R.analysis!='baseline'].pivot_table(index=['module'],columns=['dataset','comp','contrast'],values='effect').round(2).to_string())
print(R[R.analysis!='baseline'].pivot_table(index=['module'],columns=['dataset','comp','contrast'],values='p').map(lambda x:f'{x:.2g}').to_string())
G=pd.concat(generows); G.to_csv(O+'/kidney_baseline_genes_resp_vs_NR_GSE200306.csv')
for c in ['Glom','TI']:
    g=G[G.comp==c].sort_values('p'); print('== genes',c,'(positive d = higher in responders)'); print(g.head(25).round(4).to_string())
