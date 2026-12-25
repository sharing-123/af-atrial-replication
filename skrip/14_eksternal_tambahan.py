# Uji tambahan (AMANDEMEN A4). SATU KALI JALAN. Argumen "cek" hanya mencetak format berkas, tanpa skor.
from lib import *
import json,hashlib,datetime,re
from sklearn.metrics import roc_auc_score as auc
assert hashlib.sha256(open('hasil/gen_skor.json','rb').read()).hexdigest() in open('hasil/hash_gen_beku.txt').read(),'gen berubah'
cek='cek' in sys.argv;assert cek or not os.path.exists('hasil/eksternal_tambahan.json'),'sudah pernah dibuka'
J=json.load(open('hasil/gen_skor.json'));up,dn=J['naik'],J['turun'];M=pd.read_csv('hasil/meta_gen.csv',index_col=0);r=np.random.default_rng(14)
if cek:
    x=pd.ExcelFile('ekst/GSE282504/GSE282504_processed_data.xlsx')
    for s in x.sheet_names: d=x.parse(s);print(s,d.shape,d.columns.tolist());print(d.iloc[:2].T.head(12).to_string())
    for f in ('Homo_counts','Human_counts'): d=pd.read_csv(f'ekst/GSE219054/GSE219054_{f}_allsamples.txt.gz',sep='\t');print(f,d.shape,d.columns.tolist());print(d.iloc[:2].T.head(6).to_string())
    sys.exit()
from baca14 import baca
def siap(D,hitungan):
    D=D[D.index.notna()].astype(float);c=D/D.sum()*1e6 if hitungan else D
    c=c[(c>=1).sum(1)>=c.shape[1]/2];c=np.log2(c+1);c=c.loc[c.mean(1).sort_values(ascending=False,kind='stable').index];return c[~c.index.duplicated()]
O={};SC=[];GE={};KG=[]
for nm,(D,y,hit) in baca().items():
    R=siap(D,hit);ada=[g for g in up+dn if g in R.index];C=R.corr('spearman');iu=np.triu_indices(len(C),1)
    o=dict(AF=int(y.sum()),SR=int((~y).sum()),satuan='counts' if hit else 'FPKM/TPM',gen=len(R),gen_ada=len(ada),pct_naik_mentah=float((R.loc[:,y].mean(1)>R.loc[:,~y].mean(1)).mean()),median_AF=float(R.loc[:,y].median().median()),median_SR=float(R.loc[:,~y].median().median()),rho_min=float(mutu(R).min()),rho_median=float(np.median(C.values[iu])),kembar=[(C.index[a],C.index[b],float(C.values[a,b])) for a,b in zip(*iu) if C.values[a,b]>.995])
    lg=np.log2(D.groupby(level=0).max()/(D.sum()/1e6 if hit else 1)+1)
    if {'RPS4Y1','XIST'}<=set(lg.index): m=(lg.loc['RPS4Y1']>lg.loc['XIST']).values;o.update(pria_AF=int(m[y].sum()),pria_SR=int(m[~y].sum()))
    O[nm]=o
    if len(R)<10000 or len(ada)<.8*len(up+dn): o['dikeluarkan']=True;continue
    X=qnorm(R);s=score(X,up,dn).values;g,v=hedges(s[None],y,False);i1,i0=np.where(y)[0],np.where(~y)[0]
    bs=[auc(np.r_[np.ones(len(i1)),np.zeros(len(i0))],s[np.r_[r.choice(i1,len(i1)),r.choice(i0,len(i0))]]) for _ in range(2000)]
    pm=np.array([hedges(s[None],r.permutation(y),False)[0][0] for _ in range(5000)])
    sg=np.array([1 if x in set(up) else -1 for x in ada]);gg=pd.Series(hedges(X.values,y)[0],index=X.index);GE[nm]=gg
    U=X.loc[X.index.intersection(M.index)];d=pd.qcut(U.mean(1).rank(method='first'),10,labels=False);Z=U.sub(U.mean(1),axis=0).div(U.std(1),axis=0).fillna(0).values;pos={t:np.where(d.values==t)[0] for t in range(10)};da=d[ada].values
    kg=hedges(np.array([(Z[np.array([r.choice(pos[t]) for t in da])]*sg[:,None]).mean(0) for _ in range(2000)]),y,False)[0];KG.append(kg)
    h=gg[ada].values*sg>0;q=gg.reindex(M.index);bg=(np.sign(q)==np.sign(M.g))[q.notna()].mean()
    o.update(g=float(g[0]),v=float(v[0]),lo=float(g[0]-1.96*v[0]**.5),hi=float(g[0]+1.96*v[0]**.5),auc=float(auc(y,s)),auc_lo=float(np.quantile(bs,.025)),auc_hi=float(np.quantile(bs,.975)),p_perm=float((1+(pm>=g[0]).sum())/5001),p_kompetitif=float((1+(kg>=g[0]).sum())/2001),searah=float(h.mean()),searah_latar=float(bg))
    SC.extend((nm,c,bool(l),float(t)) for c,l,t in zip(X.columns,y,s))
def gab(L):
    a,s,t,I,Q=rem(np.array([[o['g'] for o in L]]),np.array([[o['v'] for o in L]]));return dict(k=len(L),g=float(a[0]),lo=float(a[0]-1.96*s[0]),hi=float(a[0]+1.96*s[0]),p=float(2*stats.norm.sf(abs(a[0]/s[0]))),tau2=float(t[0]),I2=float(I[0]))
E=json.load(open('hasil/eksternal.json'));L4=[E[k] for k in list(E)[:4]];B=[o for o in O.values() if 'g' in o]
if B:
    O['TAMBAHAN gabungan']=gab(B);kk=rem(np.c_[tuple(KG)],np.tile([o['v'] for o in B],(2000,1)))[0];O['TAMBAHAN gabungan']['p_kompetitif']=float((1+(kk>=O['TAMBAHAN gabungan']['g']).sum())/2001)
    O['post hoc semua kohort']=gab(L4+B);O['post hoc atrium kiri']=gab(L4[:2]+B)
O['waktu']=datetime.datetime.now(datetime.timezone.utc).isoformat();json.dump(O,open('hasil/eksternal_tambahan.json','w'),indent=1)
pd.DataFrame(SC,columns='kohort sampel AF skor'.split()).to_csv('hasil/eksternal_tambahan_skor.csv',index=False);pd.DataFrame(GE).to_csv('hasil/eksternal_tambahan_g.csv')
print(json.dumps(O,indent=0))
