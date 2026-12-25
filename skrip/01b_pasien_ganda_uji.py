# Konfirmasi pasien ganda pada data ternormalisasi kuantil + peluang kebetulan kecocokan usia/seks
from lib import *
import json
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'01_pasien_ganda.py')).read()
pre=src.split('# probe dipilih di GSE115574')[0].replace('from geo import *','')
exec(pre.replace("X1,P1=load('GSE41177');X2,P2=load('GSE79768');X3,P3=load('GSE115574')","X1,P1=load('GSE41177');X2,P2=load('GSE79768');X3,P3=load('GSE115574');X1,X2,X3=[qnorm(X.dropna()) for X in (X1,X2,X3)];_i=X1.index.intersection(X2.index).intersection(X3.index);X1,X2,X3=X1.loc[_i],X2.loc[_i],X3.loc[_i]"))
idx=X1.index;r=pd.Series(rp(c),index=idx);sd=X3.std(1);k=idx[(r>.85)&(sd>.5)&idx.isin(autos)]
Z=[z(x.loc[k].values) for x in (a[0],a[1],b[0],b[1])];m1=z((Z[0]+Z[1])/2);m2=z((Z[2]+Z[3])/2)
C=np.corrcoef(m1.T,m2.T)[:m1.shape[1],m1.shape[1]:]
g1=P1.set_index('geo_accession').loc[a[0].columns];g2=P2.set_index('geo_accession').loc[b[0].columns]
M=(g1.gender.values[:,None]==g2.gender.values[None])&(g1.age.str.strip('Y').astype(int).values[:,None]==g2.age.astype(int).values[None])
pd.DataFrame(C,index=a[2],columns=b[2]).to_csv(H+'matriks_pasien_ganda.csv');o=np.argsort(-C.ravel());top=[(a[2][i//C.shape[1]],b[2][i%C.shape[1]],round(float(C.ravel()[i]),3),bool(M.ravel()[i])) for i in o[:8]]
q=np.random.default_rng(0);cnt=0;B=200000
i4=[(i//C.shape[1],i%C.shape[1]) for i in o[:4]]
p1=q.random((B,len(C))).argsort(1);p2=q.random((B,C.shape[1])).argsort(1);cnt=int(np.all([M[p1[:,i],p2[:,j]] for i,j in i4],0).sum())
within=np.r_[np.diag(np.corrcoef(Z[0].T,Z[1].T)[:19,19:]),np.diag(np.corrcoef(Z[2].T,Z[3].T)[:13,13:])]
R=dict(probe=len(k),top8=top,jumlah_pasangan_usia_seks_sama=int(M.sum()),total_pasangan=int(M.size),p_empat_teratas_cocok=(cnt+1)/(B+1),dalam_orang_median=float(np.median(within)),dalam_orang_min=float(within.min()))
# pasangan dataset lain
nm={'GSE115574':X3};Xd,Pd=load('GSE14975');nm['GSE14975']=qnorm(Xd.dropna()).reindex(idx)
lain={}
def fp(X): return z(X.loc[k].values)
al={'GSE41177':X1,'GSE79768':X2,**nm}
import itertools
for u,v in itertools.combinations(al,2):
    A_,B_=fp(al[u]),fp(al[v]);cc=np.corrcoef(np.nan_to_num(A_).T,np.nan_to_num(B_).T)[:A_.shape[1],A_.shape[1]:];lain[u+'/'+v]=dict(maks=round(float(cc.max()),3),di_atas_045=int((cc>.45).sum()))
R['semua_pasangan']=lain
json.dump(R,open(H+'pasien_ganda_uji.json','w'),indent=1);print(json.dumps(R))
