import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import pandas as pd,numpy as np,re,warnings; warnings.filterwarnings('ignore')
from scipy.stats import fisher_exact, hypergeom
from statsmodels.stats.multitest import multipletests
O=RESULTS; E=os.path.join(DATA,'enrichr')
cc=pd.read_csv(O+'/meta_sle_vs_hc.csv',index_col=0); wp=pd.read_csv(O+'/within_patient_sledai.csv',index_col=0)
c=cc[(cc.fdr<0.01)&(cc.n_same_sign>=5)]
SIG={'SLE_vs_healthy':(set(c[c.g_meta>0].sort_values('z',ascending=False).index[:300]),set(c[c.g_meta<0].sort_values('z').index[:300]))}
w=wp[(wp.fdr<0.05)&wp.consistent]
SIG['flare_activity']=(set(w[w.r_within>0].index[:300]),set(w[w.r_within<0].sort_values('z').index[:300]))
measured=set(cc.index)|set(wp.index)
def lib(name):
    d={}
    for l in open(f'{E}/{name}.txt'):
        p=l.rstrip('\n').split('\t'); t=p[0]; genes={g.split(',')[0] for g in p[2:] if g}
        m=re.match(r'(.*?)[ ]?(up|Up|UP|Down|DN|down)$',t)
        if not m: continue
        drug=m.group(1).strip(); dirn='up' if m.group(2).lower()=='up' else 'down'
        d.setdefault(drug,{})[dirn]=genes
    return d
out=[]
for L in ['Ginkgo_reFRAME_DrugSeq_2026','LINCS_L1000_Chem_Pert_Consensus_Sigs','Sciplex_Drug_Perturbation_Signatures_2025','LINCS_L1000_CRISPR_KO_Consensus_Sigs']:
    d=lib(L); U=set().union(*[g for v in d.values() for g in v.values()])&measured; N=len(U)
    for sname,(up,dn) in SIG.items():
        up_=up&U; dn_=dn&U
        for drug,v in d.items():
            if 'up' not in v or 'down' not in v: continue
            du=v['up']&U; dd=v['down']&U
            rev=len(up_&dd)+len(dn_&du); mim=len(up_&du)+len(dn_&dd)
            # hypergeom for reversal: draws = |dd|+|du| vs "reverse targets" (dn_ for du, up_ for dd) — approximate via combined set
            K=len(up_)+len(dn_); n=len(du)+len(dd)
            exp=(len(dd)*len(up_)+len(du)*len(dn_))/N
            p_rev=hypergeom.sf(rev-1,N,K,n) if rev>0 else 1.0
            out.append((L,sname,drug,len(du),len(dd),rev,mim,round(exp,2),p_rev,(rev-mim)/max(n,1)))
R=pd.DataFrame(out,columns=['library','signature','perturbation','n_up','n_down','reversed','mimicked','expected','p_rev','net'])
R['fdr']=R.groupby(['library','signature']).p_rev.transform(lambda p: multipletests(p,method='fdr_bh')[1])
R=R.sort_values(['library','signature','p_rev']); R.to_csv(O+'/reversal_all.csv',index=False)
for (L,s),g in R.groupby(['library','signature']):
    g=g[g.reversed>g.mimicked*2]
    print('====',L,s, 'n sig fdr<.05:',(g.fdr<.05).sum()); print(g.head(25)[['perturbation','reversed','mimicked','expected','p_rev','fdr']].to_string(index=False))
# positive controls in reFRAME
pc=R[(R.library=='Ginkgo_reFRAME_DrugSeq_2026')&R.perturbation.str.contains('itinib|Prednisol|Dexameth|Hydroxychloro|Mycophen|Bortezomib|Methylpred',case=False)]
pc['rank_pct']=None
for s in SIG:
    sub=R[(R.library=='Ginkgo_reFRAME_DrugSeq_2026')&(R.signature==s)].reset_index(drop=True)
    sub['pct']=sub.p_rev.rank(pct=True)
    print('== controls',s); print(sub[sub.perturbation.str.contains('Baricitinib|Tofacitinib|Ruxolitinib|Upadacitinib|Prednisolone::|Dexamethasone|Hydroxychloro|Mycophenol|Bortezomib',case=False)][['perturbation','reversed','mimicked','expected','p_rev','pct']].to_string(index=False))
