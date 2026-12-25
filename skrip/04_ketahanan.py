# sensitivitas, LODO, perancu, daya. Memakai gen_skor.json yang sudah beku
from lib import *
import json
S,PH=cohorts();J=json.load(open(H+'gen_skor.json'));up,dn=J['naik'],J['turun'];core=up+dn;sg=np.r_[np.ones(len(up)),-np.ones(len(dn))]
from sklearn.metrics import roc_auc_score as auc
N=list(S);ix=S[N[0]][0].index;V={n:(X.values,y) for n,(X,y) in S.items()};ci=ix.get_indexer(core);O={}
def ringkas(G,W,nm):
    mu,se,_,I2,_=rem(G,W);z=mu/se;same=np.abs(np.sign(G).sum(1))==G.shape[1];O[nm]=dict(k=G.shape[1],arah_inti_sama=float((np.sign(mu[ci])==sg).mean()),inti_p05=float(((z[ci]*sg)>1.645).mean()),g_inti_median=float(np.median(mu[ci]*sg)));return mu,se,z
G,W=meta(V);mu,se,z=ringkas(G,W,'utama')
g2,w2=meta({n:(X.values,y) for n,(X,y) in cohorts(drop=False)[0].items()} if False else V,mod=False);ringkas(g2,w2,'g tak termoderasi')
Sd,_=cohorts(drop=False);Gd,Wd=meta({n:(X.reindex(ix).values,y) for n,(X,y) in Sd.items()}) if all(len(X.index.intersection(ix))==len(ix) for X,_ in Sd.values()) else meta({n:(X.reindex(ix).fillna(X.values.mean()).values,y) for n,(X,y) in Sd.items()});ringkas(Gd,Wd,'pasien ganda tidak dibuang')
ringkas(G[:,:3],W[:,:3],'tanpa GSE14975');ringkas(G[:,1:],W[:,1:],'tanpa GSE41177');ringkas(G[:,2:3],W[:,2:3],'GSE115574 saja (MR berat)')
# kovariat: OLS y~AF+kov, g=t*sqrt(1/a+1/b)*J
MAC=[g for g in ['CD68','CD163','C1QA','C1QB','CSF1R','MRC1'] if g not in core];FIB=['COL1A1','COL1A2','DCN','LUM','PDGFRA']
def adj(X,y,C):
    D=np.c_[np.ones(len(y)),y.astype(float),C];b=np.linalg.pinv(D);B=X@b.T;r=X-B@D.T;df=len(y)-np.linalg.matrix_rank(D);s2,d0=squeeze((r**2).sum(1)/df,df)
    v=(b@b.T)[1,1];t=B[:,1]/np.sqrt(s2*v);a,bb=y.sum(),(~y).sum();d=df+min(d0,200);g=(1-3/(4*d-1))*B[:,1]/np.sqrt(s2);return g,v+g**2/(2*(a+bb))
raw,_=cohorts(raw=True)
def male(n): X=raw[n][0].loc[:,S[n][0].columns];return (X.loc['201909_at']>X.loc['221728_x_at']).values.astype(float)
sc=lambda X,L:score(X,[g for g in L if g in X.index],[]).values
for nm,f in (('koreksi seks',lambda n,X:male(n)),('koreksi makrofag',lambda n,X:sc(X,MAC)),('koreksi makrofag+fibroblas',lambda n,X:np.c_[sc(X,MAC),sc(X,FIB)])):
    r=[]
    for n,(X,y) in S.items():
        if nm=='koreksi makrofag+fibroblas' and n=='GSE41177' : pass
        r.append(adj(X.values,y,f(n,X)))
    ringkas(np.c_[tuple(a for a,_ in r)],np.c_[tuple(b for _,b in r)],nm)
O['penanda']=dict(makrofag=MAC,fibroblas=FIB)
K={}
for n,(X,y) in S.items():
    s=score(X,up,dn).values;K[n]=dict(rho_makrofag=float(stats.spearmanr(s,sc(X,MAC))[0]),rho_fibroblas=float(stats.spearmanr(s,sc(X,FIB))[0]),g_makrofag=float(hedges(sc(X,MAC)[None],y,False)[0][0]),g_fibroblas=float(hedges(sc(X,FIB)[None],y,False)[0][0]))
O['komposisi']=K
# LODO: seleksi di 3 dataset (z permutasi ringkas: ambang |z| teratas sejumlah gen inti, searah 3/3), uji di yang keempat
L={};shr=[]
for i,n in enumerate(N):
    o=[j for j in range(4) if j!=i];m,s,*_=rem(G[:,o],W[:,o]);zz=m/s;sm=np.abs(np.sign(G[:,o]).sum(1))==3;c=np.where(sm)[0];c=c[np.argsort(-np.abs(zz[c]))[:max(len(core),50)]]
    X,y=S[n];S_=score(X,ix[c[zz[c]>0]].tolist(),ix[c[zz[c]<0]].tolist()).values;g,v=hedges(S_[None],y,False);gh=G[c,i]*np.sign(zz[c])
    L[n]=dict(n=len(c),auc=float(auc(y,S_)),g=float(g[0]),v=float(v[0]),searah=float((gh>0).mean()),g_seleksi=float(np.abs(m[c]).mean()),g_uji=float(gh.mean()))
gm=rem(np.array([[a['g'] for a in L.values()]]),np.array([[a['v'] for a in L.values()]]));L['gabungan']=dict(g=float(gm[0][0]),lo=float(gm[0][0]-1.96*gm[1][0]),hi=float(gm[0][0]+1.96*gm[1][0]),I2=float(gm[3][0]))
w=np.array([1/L[n]['v'] for n in N]);sh=float((w*[L[n]['g_uji'] for n in N]).sum()/(w*[L[n]['g_seleksi'] for n in N]).sum());L['susut']=sh;O['LODO']=L
# daya: uji-t dua sisi, FDR 0.05 kira2 lewat ambang alfa Bonferroni-ish: alfa = .05*|terdeteksi|/m dicari iteratif
from scipy.stats import nct,t as td
def pw(d,n,al): df=2*n-2;c=td.ppf(1-al/2,df);nc=d*np.sqrt(n/2);return np.clip(nct.sf(c,df,nc)+nct.cdf(-c,df,nc),0,1)
Dd={}
for lab,f in (('apa adanya',1.),('susut LODO',max(sh,.05))):
    d=np.abs(mu[ci])*f;Dd[lab]=dict(median_g=float(np.median(d)))
    for n in (5,10,15,20,30,50,100,150,200): Dd[lab][str(n)]=float(np.nanmean(pw(d,n,1e-3)))
    Dd[lab]['n_50persen']=next((n for n in range(3,3000) if np.nanmean(pw(d,n,1e-3))>=.5),None);Dd[lab]['n_80persen']=next((n for n in range(3,3000) if np.nanmean(pw(d,n,1e-3))>=.8),None)
O['daya_alfa0.001']=Dd
json.dump(O,open(H+'ketahanan.json','w'),indent=1);print(json.dumps(O))
