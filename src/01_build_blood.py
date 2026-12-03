"""Build gene-level expression matrices for the six blood/PBMC SLE cohorts.
GSE72326 is excluded: its SLE and control samples duplicate GSE49454."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from common import *
out={}
for gse,gpl in [('GSE65391','GPL10558'),('GSE49454','GPL10558'),('GSE61635','GPL570'),('GSE50772','GPL570'),('GSE121239','GPL13158'),('GSE81622','GPL10558')]:
    X,M=read_matrix(gse); G=to_genes(X,gpl)
    print(gse,'probes',X.shape,'genes',G.shape)
    out[gse]=(G,M)
pickle.dump(out,open(D+'/all.pkl','wb'))
