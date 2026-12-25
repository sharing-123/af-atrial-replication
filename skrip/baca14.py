# Hanya membaca berkas untuk skrip 14: indeks = simbol gen, y = AF
import pandas as pd,numpy as np,json
def baca():
    m=json.load(open('ekst/peta_ensg_tambahan.json'));A=pd.read_csv('ekst/GSE282504/GSE282504.tsv.gz',sep='\t',index_col=0);A=A[A.index.astype(str).str.startswith('ENSG')];A.index=[m.get(i) for i in A.index]
    assert A.shape[1]==30 and A.notna().all().all()
    n=json.load(open('ekst/peta_enst.json'));B=pd.read_csv('ekst/GSE219054/GSE219054_Homo_counts_allsamples.txt.gz',sep='\t',index_col=0);B.index=[n.get(str(i).split('.')[0]) for i in B.index];B=B[B.index.notna()].groupby(level=0).sum() # transkrip -> gen
    y=lambda D:np.array([c.startswith('AF') for c in D])
    return {'GSE282504 (kiri)':(A,y(A),True),'GSE219054 (kiri)':(B,y(B),True)}
