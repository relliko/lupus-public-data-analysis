import os,sys,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
import statsmodels.formula.api as smf
O=RESULTS
A=pickle.load(open(D+'/all.pkl','rb')); S=pickle.load(open(D+'/samples.pkl','rb'))
MOD={'IFN':'IFI44L IFI27 RSAD2 MX1 ISG15 IFI44 HERC5 OAS1 OAS3 EPSTI1 SPATS2L USP18 CMPK2 IFIT1 IFIT3 LY6E'.split(),
 'Plasmablast':'MZB1 TXNDC5 IGJ JCHAIN TNFRSF17 CD38 ELL2 FCRL5 IGLL1 POU2AF1 PRDM1 SDC1'.split(),
 'CellCycle':'TOP2A CDC20 CCNB2 UBE2C NUSAP1 CCNA2 AURKB TK1 MKI67 RRM2'.split(),
 'Neutrophil_granule(LDG)':'MMP8 LTF CAMP DEFA4 ELANE MPO CEACAM8 LCN2 OLFM4 BPI CTSG AZU1'.split(),
 'Neutrophil_mature':'MMP9 CKAP4 PADI4 MCEMP1 FCGR3B CXCR2 CMTM2 ARG1'.split(),
 'Monocyte':'CSF1R MS4A7 CPVL CD14 LYZ FCN1 VCAN'.split(),
 'Basophil/mast':'FCER1A HDC MS4A2 CPA3 GATA2 ENPP3'.split(),
 'T/NK':'KLRB1 CD3E CD2 GZMK IL7R CCR7 LEF1 TCF7 NKG7 GNLY'.split(),
 'B_naive':'MS4A1 CD79A CD79B CD19 FCER2 TCL1A BANK1 PAX5'.split(),
 'Complement/inflam':'C1QA C1QB C1QC'.split()}
def scores(X):
    Z=X.sub(X.mean(axis=1),axis=0).div(X.std(axis=1),axis=0)
    return pd.DataFrame({m:Z.loc[Z.index.intersection(g)].mean() for m,g in MOD.items()})
res=[]
for g in ['GSE65391','GSE49454','GSE121239']:
    X=A[g][0]; M=A[g][1]; s=S[g]; s=s.loc[s.index.intersection(X.columns)]; s=s[s.sle&s.sledai.notna()]
    sc=scores(X[s.index]); d=sc.join(s)
    if g=='GSE65391':
        d['steroid']=pd.to_numeric(M.loc[d.index,'oral_steroids_category'],errors='coerce'); d['ivs']=pd.to_numeric(M.loc[d.index,'steroid_iv_category'],errors='coerce')
        d['neut']=pd.to_numeric(M.loc[d.index,'neutrophil_percent'],errors='coerce'); cov=' + steroid + ivs'
    elif g=='GSE49454':
        d['steroid']=pd.to_numeric(M.loc[d.index,'cs mg/d'],errors='coerce'); d['neut']=np.nan; cov=' + steroid'
    else: cov=''
    d=d.rename(columns=lambda c:c.replace('/','_').replace('(','_').replace(')',''))
    for m in [c.replace('/','_').replace('(','_').replace(')','') for c in MOD]:
        for adj in ['none','steroid']+(['steroid+neut'] if g=='GSE65391' else []):
            if adj!='none' and cov=='': continue
            f=f'{m} ~ sledai'+('' if adj=='none' else cov)+(' + neut' if adj=='steroid+neut' else '')
            dd=d.dropna(subset=['sledai',m]+(['steroid'] if adj!='none' else [])+(['neut'] if 'neut' in adj else []))
            try:
                fit=smf.mixedlm(f,dd,groups=dd['subj']).fit(reml=True)
                b=fit.params['sledai']; p=fit.pvalues['sledai']
            except Exception as e: b=p=np.nan
            res.append((g,m,adj,len(dd),b*4,p))  # effect per 4 SLEDAI points (≈ clinically meaningful)
R=pd.DataFrame(res,columns=['cohort','module','adjust','n','beta_per4SLEDAI_SD','p'])
R.to_csv(O+'/module_sledai_mixedmodels.csv',index=False)
print(R.pivot_table(index='module',columns=['cohort','adjust'],values='beta_per4SLEDAI_SD').round(3).to_string())
print(R.pivot_table(index='module',columns=['cohort','adjust'],values='p').map(lambda x:f'{x:.0e}').to_string())
