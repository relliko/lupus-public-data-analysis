import os,sys,re,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
from scipy import stats
from statsmodels.stats.multitest import multipletests
O=RESULTS
K=pickle.load(open(D+'/kidney.pkl','rb'))
MOD={'IFN':'IFI44L IFI27 RSAD2 MX1 ISG15 IFI44 HERC5 OAS1 OAS3 EPSTI1 IFIT1 IFIT3 IFI6 STAT1 IRF7 BST2 MX2 OAS2 IFITM1 IFI35'.split(),
 'PlasmaCell':'MZB1 TXNDC5 JCHAIN IGJ TNFRSF17 CD38 SDC1 PRDM1 XBP1 POU2AF1 IGHG1 IGKC IGHM'.split(),
 'B_cell':'MS4A1 CD19 CD79A CD79B CD22 BANK1 PAX5 CR2 FCRL1 BLK'.split(),
 'T_cell':'CD3E CD3D CD2 CD8A CD4 CD247 LCK ZAP70 GZMK CCR7'.split(),
 'Myeloid_mono_mac':'CD14 CD68 CD163 FCGR1A FCGR3A CSF1R ITGAM LYZ MS4A7 C1QA C1QB'.split(),
 'Neutrophil':'FCGR3B CXCR2 S100A8 S100A9 MPO ELANE LTF CAMP PADI4 MMP9'.split(),
 'Complement':'C1QA C1QB C1QC C3 C4A C4B C2 CFB C5AR1 C3AR1 CFD'.split(),
 'Cytotoxic_NK':'GZMB PRF1 NKG7 GNLY KLRD1 KLRK1 NCR1'.split()}
LEADS='C5AR1 C3AR1 SYK JAK1 JAK2 JAK3 TYK2 STING1 TMEM173 CGAS MB21D1 SIGLEC5 LTB4R CD38 TNFRSF17 TNFRSF13B TNFRSF13C CD19 MS4A1 SDC1 MZB1 POU2AF1 IFNAR1 IFNAR2 IRF7 STAT1 CD40LG CD40 BTK TLR7 TLR9 IL6 IL6R CXCL10 CXCL13 ITGAM FCGR3B PADI4'.split()
def hedges(X,y):
    a=X.loc[:,y=='LN']; b=X.loc[:,y=='CTRL']; n1,n2=a.shape[1],b.shape[1]
    sp=np.sqrt(((n1-1)*a.var(axis=1)+(n2-1)*b.var(axis=1))/(n1+n2-2)); g=(a.mean(axis=1)-b.mean(axis=1))/sp*(1-3/(4*(n1+n2)-9))
    p=stats.ttest_ind(a,b,axis=1).pvalue; return g,pd.Series(p,index=X.index)
def scores(X):
    Z=X.sub(X.mean(axis=1),axis=0).div(X.std(axis=1),axis=0)
    return pd.DataFrame({m:Z.loc[Z.index.intersection(g)].mean() for m,g in MOD.items() if len(Z.index.intersection(g))>=3})
LG={}; MG={}
for k,(X,y) in K.items():
    y=np.asarray(y); X=X.dropna()
    g,p=hedges(X,y); LG[k]=g.reindex(LEADS)
    S=scores(X); sg,sp=hedges(S.T,y); MG[k]=sg
LG=pd.DataFrame(LG).dropna(how='all'); MG=pd.DataFrame(MG)
print('=== module effect LN vs control (Hedges g)'); print(MG.round(2).to_string())
print('=== lead genes LN vs control'); print(LG.round(2).to_string())
LG.to_csv(O+'/kidney_leads_LN_vs_ctrl.csv'); MG.to_csv(O+'/kidney_modules_LN_vs_ctrl.csv')
