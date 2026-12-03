import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import json,pandas as pd,numpy as np
O=RESULTS
rows=json.load(open(O+'/ot_sle.json'))
T=[]
for r in rows:
    t=r['target']; ds={d['id']:d['score'] for d in r['datatypeScores']}
    tr=t.get('tractability') or []
    def has(mod,labels): return any(x['modality']==mod and x['value'] and x['label'] in labels for x in tr)
    T.append(dict(sym=t['approvedSymbol'],ot=r['score'],gen=ds.get('genetic_association',0),drug=ds.get('known_drug',0),lit=ds.get('literature',0),animal=ds.get('animal_model',0),
      sm_clin=has('SM',['Approved Drug','Advanced Clinical','Phase 1 Clinical']),ab_clin=has('AB',['Approved Drug','Advanced Clinical','Phase 1 Clinical']),
      sm_pred=has('SM',['Structure with Ligand','High-Quality Ligand','High-Quality Pocket','Druggable Family']),ab_pred=has('AB',['UniProt loc high conf','GO CC high conf','UniProt SigP or TMHMM','UniProt loc med conf']),
      protac=has('PR',['Approved Drug','Advanced Clinical','Phase 1 Clinical','Literature','UniProt Ubiquitination','Database Ubiquitination','Half-life Data','Small Molecule Binder'])))
T=pd.DataFrame(T).set_index('sym')
cc=pd.read_csv(O+'/meta_sle_vs_hc.csv',index_col=0); wp=pd.read_csv(O+'/within_patient_sledai.csv',index_col=0)
D=cc[['g_meta','fdr','I2','n_same_sign']].join(wp[['r_within','z','fdr','consistent']].rename(columns={'z':'z_act','fdr':'fdr_act'}),how='outer').join(T,how='left')
D[['gen','drug','lit','animal','ot']]=D[['gen','drug','lit','animal','ot']].fillna(0)
for c in ['sm_clin','ab_clin','sm_pred','ab_pred']: D[c]=D[c].fillna(False).astype(bool)
D['tractable']=D.sm_clin|D.ab_clin|D.sm_pred|D.ab_pred
# evidence components (0-1)
D['e_expr']=(D.g_meta.abs().clip(upper=1.5)/1.5).where((D.fdr<0.01)&(D.n_same_sign>=5),0).fillna(0)
D['e_act']=(D.z_act.abs().clip(upper=6)/6).where((D.fdr_act<0.05)&D.consistent.fillna(False),0).fillna(0)
D['e_gen']=D.gen.clip(upper=1)
# direction concordant: up in SLE and up with activity (or both down)
D['concord']=np.sign(D.g_meta)==np.sign(D.r_within)
D['score']=(D.e_expr+1.5*D.e_act*D.concord+1.5*D.e_gen)+0.5*D.tractable
D=D.sort_values('score',ascending=False); D.to_csv(O+'/target_priority_all.csv')
cols=['g_meta','r_within','gen','drug','tractable','sm_clin','ab_clin','ab_pred','score']
print('--- top 40 overall'); print(D[cols].head(40).round(2).to_string())
print('--- genetic support >0.3 AND activity-tracking concordant'); print(D[(D.gen>0.3)&(D.e_act>0)&D.concord][cols].head(30).round(2).to_string())
print('--- surface (AB) activity-tracking up genes, top by activity'); s=D[D.ab_pred&(D.r_within>0)&(D.e_act>0)&(D.g_meta>0.3)].sort_values('z_act',ascending=False); print(s[cols].head(30).round(2).to_string())
