from lib import *
import json
C=pd.read_csv('hasil/kurasi_literatur.csv',dtype=str).fillna('');C=C[C.gen!=''];M=pd.read_csv('hasil/meta_gen.csv',index_col=0)
N=['GSE41177','GSE79768','GSE115574','GSE14975'];G=M[['g_'+n for n in N]].values;W=M[['v_'+n for n in N]].values;pos={g:i for i,g in enumerate(M.index)}
AL={'SEPTIN6':'SEPT6'};O={}
def sub(ix): m,s,*_=rem(G[:,ix],W[:,ix]);return m/s
pola={}
for d in C.dataset.unique():
    u=[i for i,n in enumerate(N) if n in d];v=[i for i in range(4) if i not in u]
    if u and v: zu,zv=sub(u),sub(v);pola[d]=(zu,zv,(np.sign(zu)*zv>1.645),(np.sign(zu)==np.sign(zv)))
rows=[]
for r in C.itertuples():
    for g in dict.fromkeys(r.gen.split()):
        g=g if g in pos else AL.get(g,g);i=pos.get(g)
        e=dict(id=r.id,gen=g,dataset=r.dataset,terukur=i is not None,bisa_uji=(i is not None) and r.dataset in pola)
        if e['bisa_uji']: zu,zv,rp,sm=pola[r.dataset];e.update(z_pakai=zu[i],z_uji=zv[i],replikasi=bool(rp[i]),searah=bool(sm[i]))
        rows.append(e)
P=pd.DataFrame(rows);P.to_csv('hasil/pasangan_artikel_gen.csv',index=False);Q=P[P.bisa_uji].copy();Q.replikasi=Q.replikasi.astype(float);Q.searah=Q.searah.astype(float)
r=np.random.default_rng(0)
def boot(col):
    a=Q.groupby('gen')[col].agg(['sum','count']).values.astype(float);k=r.integers(0,len(a),(2000,len(a)));s=a[k].sum(1);return np.quantile(s[:,0]/s[:,1],[.025,.975]).tolist()
w=Q.dataset.value_counts(normalize=True)
bg=float(sum(w[d]*pola[d][2].mean() for d in w.index));bgs=float(sum(w[d]*pola[d][3].mean() for d in w.index))
# latar dipadankan |z| acuan (tetangga 200 terdekat)
def padan(k):
    o=[]
    for x in Q.itertuples(): zu=np.abs(pola[x.dataset][0]);j=np.argpartition(np.abs(zu-abs(x.z_pakai)),200)[:200];o.append(pola[x.dataset][k][j].mean())
    return float(np.mean(o))
O.update(artikel=int(C.id.nunique()),artikel_dengan_dataset=int((C.dataset!='').sum()),artikel_bisa_uji=int(Q.id.nunique()),pasangan=len(P),pasangan_uji=len(Q),gen_uji=int(Q.gen.nunique()),replikasi=float(Q.replikasi.mean()),replikasi_ik=boot('replikasi'),latar_semua_gen=bg,latar_padan_z=padan(2),searah=float(Q.searah.mean()),searah_ik=boot('searah'),searah_latar=bgs,searah_latar_padan=padan(3))
sig=Q[Q.z_pakai.abs()>1.96];O['jika_acuan_p05']=dict(n=len(sig),replikasi=float(sig.replikasi.mean()),searah=float(sig.searah.mean()))
O['gen_acuan_p05']=float((Q.z_pakai.abs()>1.96).mean())
u=P[P.terukur].groupby('gen').id.nunique().sort_values(ascending=False);allg=set(P.gen);mu=M.loc[u.index]
O['unik']=dict(gen=len(allg),terukur=len(u),inti=int(mu.inti.sum()),pct_inti=float(mu.inti.mean()),pct_inti_semua=float(M.inti.mean()),searah4=float(mu.searah.mean()),searah4_semua=float(M.searah.mean()),fdr05=int((mu.fdr<.05).sum()),nominal=float((mu.z.abs()>1.96).mean()),nominal_semua=float((M.z.abs()>1.96).mean()),inti_terbit=mu.index[mu.inti].tolist(),fisher_p=float(stats.fisher_exact([[mu.inti.sum(),(~mu.inti).sum()],[M.inti.sum()-mu.inti.sum(),(~M.inti).sum()-(~mu.inti).sum()]])[1]))
top=u.head(20);O['paling_sering']=[dict(gen=g,n=int(k),g=round(float(M.g[g]),2),fdr=round(float(M.fdr[g]),3),inti=bool(M.inti[g]),searah=bool(M.searah[g])) for g,k in top.items()]
O['rho_popularitas_z']=[float(x) for x in stats.spearmanr(u.values,M.z.abs()[u.index])]
A=pd.read_csv('hasil/kurasi_literatur.csv',dtype=str).fillna('');b=A.dataset.str.contains('41177')&A.dataset.str.contains('79768');O['gabung_41177_79768']=dict(artikel_semua=int(b.sum()),dari=len(A),teks_penuh_terbaca=int((A.teks_penuh=='True').sum()))
O['inti_belum_terbit']=int((~M.index[M.inti].isin(allg)).sum())
json.dump(O,open('hasil/replikasi_literatur.json','w'),indent=1);print(json.dumps(O))
