# Apakah GSE41177 dan GSE79768 (kelompok peneliti sama) memuat pasien yang sama?
# Probe sidik jari dipilih HANYA dari kestabilan dalam-orang antar-lokasi, tanpa probe Y/XIST; label AF tidak dipakai.
import warnings;warnings.filterwarnings('ignore')
from geo import *
import gzip
with gzip.open(D+'GPL570.annot.gz','rt',encoding='utf-8',errors='ignore') as f:
    for l in f:
        if l.startswith('!platform_table_begin'):break
    A=pd.read_csv(f,sep='\t',index_col=0,comment='!',low_memory=False)
chrom=A['Chromosome location'].astype(str);sex=chrom.str.contains(r'^[XY]|\b[XY][pq]',regex=True)|A['Gene symbol'].astype(str).str.contains('XIST|JPX|TSIX')
autos=A.index[~sex]
X1,P1=load('GSE41177');X2,P2=load('GSE79768');X3,P3=load('GSE115574')
def pr(X,P,f,a,b): 
    P=P.assign(id=P.title.map(f));i=P[a(P)].set_index('id').geo_accession;j=P[b(P)].set_index('id').geo_accession;k=i.index.intersection(j.index);return X[i[k]],X[j[k]],k
a=pr(X1,P1,lambda t:('AF' if t.startswith('AF') else 'SR')+t.split('_')[-1].strip(),lambda P:P.organ=='left atrial appendage',lambda P:P.organ!='left atrial appendage')
b=pr(X2,P2,lambda t:('AF' if t.startswith('Atrial Fib') else 'SR')+t.split('_')[-1],lambda P:P.title.str.contains('left'),lambda P:P.title.str.contains('right'))
c=pr(X3,P3,lambda t:t[:4],lambda P:P.title.str.endswith('L'),lambda P:P.title.str.endswith('R'))
z=lambda M:(M-M.mean(1,keepdims=True))/(M.std(1,keepdims=True)+1e-9)
def rp(u): return (z(u[0].values)*z(u[1].values)).mean(1)
idx=X1.index
# probe dipilih di GSE115574 saja (dataset ketiga) supaya kalibrasi di dua dataset sasaran tidak melingkar
r=pd.Series(rp(c),index=X3.index).reindex(idx);sd=X3.std(1).reindex(idx)
for th,s in((.9,.5),(.85,.5),(.8,.6)):
    k=idx[(r>th)&(sd>s)&idx.isin(autos)]
    Z1l,Z1r=[z(x.loc[k].values) for x in a[:2]];Z2l,Z2r=[z(x.loc[k].values) for x in b[:2]]
    m1=z((Z1l+Z1r)/2);m2=z((Z2l+Z2r)/2);cc=lambda U,V:np.corrcoef(U.T,V.T)[:U.shape[1],U.shape[1]:]
    W1,W2=cc(Z1l,Z1r),cc(Z2l,Z2r);C=cc(m1,m2);off=lambda W:W[~np.eye(len(W),dtype=bool)]
    g1=(P1.set_index('geo_accession').loc[a[0].columns]);g2=P2.set_index('geo_accession').loc[b[0].columns]
    R=pd.DataFrame([(a[2][i],g1.gender.iloc[i],g1.age.iloc[i].strip('Y'),b[2][j],g2.gender.iloc[j],str(g2.age.iloc[j]),C[i,j],C[i,j]==C[i].max() and C[i,j]==C[:,j].max()) for i in range(C.shape[0]) for j in range(C.shape[1])],columns='id41177 sex1 age1 id79768 sex2 age2 r timbal_balik'.split())
    R['usia_sex_sama']=(R.sex1==R.sex2)&(R.age1==R.age2)
    print(f'\nprobe {len(k)} | orang sama: 41177 min {np.diag(W1).min():.2f} med {np.median(np.diag(W1)):.2f}; 79768 min {np.diag(W2).min():.2f} med {np.median(np.diag(W2)):.2f} | orang beda 99p {np.quantile(off(W1),.99):.2f} {np.quantile(off(W2),.99):.2f} | benar terbaik {(W1.argmax(1)==np.arange(len(W1))).mean():.2f} {(W2.argmax(1)==np.arange(len(W2))).mean():.2f}')
    print(R.sort_values('r',ascending=False).head(8).round(2).to_string(index=False));print('pasangan usia+sex sama:');print(R[R.usia_sex_sama].round(2).to_string(index=False))
    if th==.85: R.sort_values('r',ascending=False).to_csv('hasil/pasien_ganda.csv',index=False)
