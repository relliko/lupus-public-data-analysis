import os
DATA=os.environ.get('LUPUS_DATA','data')
RESULTS=os.environ.get('LUPUS_RESULTS','results')
os.makedirs(RESULTS,exist_ok=True)
import json,requests,sys
url='https://api.platform.opentargets.org/api/v4/graphql'
q='''query($i:Int!){disease(efoId:"MONDO_0007915"){name associatedTargets(page:{index:$i,size:500}){count rows{target{approvedSymbol tractability{modality label value}} score datatypeScores{id score}}}}}'''
rows=[]
for i in range(20):
    r=requests.post(url,json={'query':q,'variables':{'i':i}},timeout=120).json()
    if 'errors' in r: print(r['errors']); break
    d=r['data']['disease']; rr=d['associatedTargets']['rows']; rows+=rr
    if i==0: print(d['name'],d['associatedTargets']['count'])
    if len(rr)<500: break
json.dump(rows,open(os.path.join(RESULTS,'ot_sle.json'),'w')); print(len(rows))
