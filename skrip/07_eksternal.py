# SATU KALI JALAN. Berhenti bila hasil sudah ada atau hash gen beku tidak cocok.
from lib import *
import json,hashlib,datetime
from sklearn.metrics import roc_auc_score as auc
assert hashlib.sha256(open('hasil/gen_skor.json','rb').read()).hexdigest() in open('hasil/hash_gen_beku.txt').read(),'gen berubah'
assert not os.path.exists('hasil/eksternal.json'),'sudah pernah dibuka'
J=json.load(open('hasil/gen_skor.json'));up,dn=J['naik'],J['turun'];M=pd.read_csv('hasil/meta_gen.csv',index_col=0)
def rna(D):
    D=D[~D.index.isna()];c=D/D.sum()*1e6;c=c[(c>=1).sum(1)>=c.shape[1]/2];c=np.log2(c+1);c=c.loc[c.mean(1).sort_values(ascending=False).index];c=c[~c.index.duplicated()];return qnorm(c)
A=pd.read_csv('ekst/GSE128188_CountsV2_EdgeR.txt.gz',sep='\t',index_col=0).astype(float);af1={'5','14','25','28','31'}
L=[c for c in A if c.endswith('LA')];R_=[c for c in A if c.endswith('RA')];yf=lambda c:np.array([x.split('-')[0] in af1 for x in c])
B=pd.read_csv('ekst/GSE138252_human_merged_genebody_exp.txt.gz',sep='\t',index_col=0).drop(columns='length').astype(float)
b1=['DL_af13_129la','DL_af13_55la','DL_AF_1_afla106','DL_AF_2_afla275','DL_AF_3_afla271'];b0=['CL_ctl_1_h86la','CL_ctl_2_h87la','CL_ctl_3_ctla67','CL_h77la','CL_h83la_ctla83']
C=pd.read_csv('ekst/GSE269882_countdata_all.csv.gz',index_col=0).astype(float);m=json.load(open('ekst/ensembl_symbol.json'));C.index=[m.get(i) for i in C.index];C.columns=C.columns.astype(str)
per='1747 2060 2097 2202 2205'.split();par='1067 1230 1381 1529 1535'.split();sr='1191 1291 1309 1322 1380 1391 1398 1426 1430'.split();po='1246 1258 1267 1280 1346 1377 1394 1409'.split()
X,P=genes('GSE2240-GPL96','GPL96');k=P.title.str.startswith('atrial').values;X=qnorm(X.loc[:,k].dropna().astype(float));q4=mutu(X);X=X.loc[:,q4>=.9];y4=P.title.reindex(X.columns).str.contains('fibrillation').values if P.index.equals(P.geo_accession) else P.set_index('geo_accession').title[X.columns].str.contains('fibrillation').values
K={'GSE128188 (kiri)':(rna(A[L]),yf(L)),'GSE138252 (inti kardiomiosit, kiri)':(rna(B[b1+b0]),np.arange(10)<5),'GSE269882 (kanan)':(rna(C[per+par+sr]),np.arange(19)<10),'GSE2240 (kanan)':(X,y4)}
Kx={'GSE128188 (kanan, pasien sama)':(rna(A[R_]),yf(R_)),'GSE269882 AF pascaoperasi':(rna(C[po+sr]),np.arange(17)<8),'GSE269882 persisten saja':(rna(C[per+sr]),np.arange(14)<5)}
r=np.random.default_rng(7);O={};SC=[];GE={}
def satu(nm,X,y):
    s=score(X,up,dn).values;g,v=hedges(s[None],y,False);a=auc(y,s);i1,i0=np.where(y)[0],np.where(~y)[0]
    bs=[auc(np.r_[np.ones(len(i1)),np.zeros(len(i0))],s[np.r_[r.choice(i1,len(i1)),r.choice(i0,len(i0))]]) for _ in range(2000)]
    pm=np.array([hedges(s[None],r.permutation(y),False)[0][0] for _ in range(5000)])
    ada=[x for x in up+dn if x in X.index];sg=np.array([1 if x in set(up) else -1 for x in ada]);gg,_=hedges(X.values,y);gg=pd.Series(gg,index=X.index);GE[nm]=gg
    # kompetitif: gen acak dari semesta yang sama, dipadankan desil ekspresi kohort
    U=X.loc[X.index.intersection(M.index)];d=pd.qcut(U.mean(1).rank(method='first'),10,labels=False);Z=((U.sub(U.mean(1),axis=0)).div(U.std(1),axis=0)).fillna(0).values;pos={t:np.where(d.values==t)[0] for t in range(10)};da=d[ada].values
    kg=[]
    for _ in range(2000):
        j=np.array([r.choice(pos[t]) for t in da]);kg.append((Z[j]*sg[:,None]).mean(0))
    kg=hedges(np.array(kg),y,False)[0]
    h=(gg[ada].values*sg>0);bgd=(np.sign(gg.reindex(M.index))==np.sign(M.g))[gg.reindex(M.index).notna()].mean()
    O[nm]=dict(AF=int(y.sum()),SR=int((~y).sum()),gen_ada=len(ada),g=float(g[0]),v=float(v[0]),lo=float(g[0]-1.96*v[0]**.5),hi=float(g[0]+1.96*v[0]**.5),auc=float(a),auc_lo=float(np.quantile(bs,.025)),auc_hi=float(np.quantile(bs,.975)),p_perm=float((1+(pm>=g[0]).sum())/5001),p_kompetitif=float((1+(kg>=g[0]).sum())/2001),g_acak_median=float(np.median(kg)),searah=float(h.mean()),searah_latar=float(bgd),p_searah=float(stats.binomtest(int(h.sum()),len(h),min(max(bgd,.01),.99),alternative='greater').pvalue),rho_min=float(mutu(X).min()))
    SC.extend((nm,c,bool(l),float(t)) for c,l,t in zip(X.columns,y,s));return kg
KG=[satu(n,*x) for n,x in K.items()]
def gab(ns):
    G_=np.array([[O[n]['g'] for n in ns]]);W_=np.array([[O[n]['v'] for n in ns]]);a,s,t,I,Q=rem(G_,W_);return dict(g=float(a[0]),lo=float(a[0]-1.96*s[0]),hi=float(a[0]+1.96*s[0]),p=float(2*stats.norm.sf(abs(a[0]/s[0]))),tau2=float(t[0]),I2=float(I[0]))
N=list(K);O['UTAMA gabungan 4']=gab(N);O['kiri saja']=gab(N[:2]);O['kanan saja']=gab(N[2:])
W4=np.tile([O[n]['v'] for n in N],(2000,1));kk=rem(np.c_[tuple(KG)],W4)[0];O['UTAMA gabungan 4']['p_kompetitif']=float((1+(kk>=O['UTAMA gabungan 4']['g']).sum())/2001)
for n,x in Kx.items(): satu(n,*x)
O['waktu']=datetime.datetime.utcnow().isoformat()+'Z';json.dump(O,open('hasil/eksternal.json','w'),indent=1)
pd.DataFrame(SC,columns='kohort sampel AF skor'.split()).to_csv('hasil/eksternal_skor.csv',index=False);pd.DataFrame(GE).reindex(up+dn).to_csv('hasil/eksternal_gen_inti.csv');pd.DataFrame(GE).to_csv('hasil/eksternal_g_semua.csv')
for n,v in O.items(): print(n,json.dumps(v) if isinstance(v,str) else {a:(round(b,4) if isinstance(b,float) else b) for a,b in v.items()})
