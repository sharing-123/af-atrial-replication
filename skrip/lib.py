import warnings;warnings.filterwarnings('ignore')
import os,sys;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from geo import *
from scipy import stats
from scipy.special import digamma,polygamma
H=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','hasil','')
# pasien ganda: tiap pasien dipakai sekali, disimpan di dataset tempat kelompoknya lebih langka
DROP={'GSE41177':['AF_LAA_2','AF_LAA_7','AF_LAA_8'],'GSE79768':['Sinus Rhythm_left atrial_76']}
def qnorm(X):
    V=X.values;o=np.sort(V,0).mean(1);return pd.DataFrame(o[np.clip(np.round(stats.rankdata(V,axis=0)).astype(int)-1,0,len(o)-1)],index=X.index,columns=X.columns)
def mutu(X): 
    C=X.corr('spearman').values.copy();np.fill_diagonal(C,np.nan);return np.nanmedian(C,0)
def cohorts(drop=True,raw=False,norm=True,qc=.90):
    S={};PH={}
    for n,f,af in [('GSE41177',lambda P:P.organ=='left atrial appendage',lambda P:P.title.str.startswith('AF')),
                ('GSE79768',lambda P:P.title.str.contains('left'),lambda P:P.condition=='Atrial Fibrillation'),
                ('GSE115574',lambda P:P.title.str.endswith('L'),lambda P:P.title.str.startswith('AF')),
                ('GSE14975',lambda P:P.title.notna(),lambda P:P.title.str.contains('patient'))]:
        X,P=load(n);k=f(P).values.copy()
        if drop: k&=~P.title.str.strip().isin(DROP.get(n,[])).values
        S[n]=(X.loc[:,k].astype(float),af(P).values[k].astype(bool));PH[n]=P[k]
    if raw: return S,PH
    a=annot('GPL570');ix=None
    for X,y in S.values():
        i=X.dropna().index;ix=i if ix is None else ix.intersection(i)
    ix=ix.intersection(a.index)
    m=sum(X.loc[ix].mean(1).rank(pct=True) for X,y in S.values())/len(S) # tanpa label
    m=m.sort_values(ascending=False);m=m[~a[m.index].duplicated().values];m=m[m>m.quantile(.25)]
    S={n:(X.loc[m.index].set_axis(a[m.index].values),y) for n,(X,y) in S.items()}
    for n,(X,y) in S.items():
        if qc: k=mutu(X)>=qc;X=X.loc[:,k];y=y[k];PH[n]=PH[n][k]
        S[n]=(qnorm(X) if norm else X,y)
    return S,PH
def trigi(x):
    y=.5+1/x
    for _ in range(50): 
        t=polygamma(1,y);d=t*(1-t/x)/polygamma(2,y);y+=d
        if -d/y<1e-8:break
    return y
def squeeze(s2,d):
    z=np.log(np.maximum(s2,1e-10));e=z-digamma(d/2)+np.log(d/2);v=e.var(ddof=1)-polygamma(1,d/2)
    if v<=0: return np.full_like(s2,np.exp(e.mean())),np.inf
    d0=2*trigi(v);s0=np.exp(e.mean()+digamma(d0/2)-np.log(d0/2));return (d0*s0+d*s2)/(d0+d),d0
def hedges(V,y,mod=True):
    a,b=y.sum(),(~y).sum();d=a+b-2;A,B=V[:,y],V[:,~y];md=A.mean(1)-B.mean(1)
    s2=((A-A.mean(1,keepdims=True))**2).sum(1)+((B-B.mean(1,keepdims=True))**2).sum(1);s2/=d
    if mod: s2,d0=squeeze(s2,d);d=d+min(d0,200)
    J=1-3/(4*d-1);g=J*md/np.sqrt(s2);return g,(a+b)/(a*b)+g**2/(2*(a+b))
def rem(G,W):  # DerSimonian-Laird; G,W: gen x dataset (efek, varians)
    w=1/W;m=(w*G).sum(1)/w.sum(1);Q=(w*(G-m[:,None])**2).sum(1);k=G.shape[1]
    t=np.clip((Q-(k-1))/(w.sum(1)-(w**2).sum(1)/w.sum(1)),0,None) if k>1 else 0*Q
    u=1/(W+t[:,None]);mu=(u*G).sum(1)/u.sum(1);se=1/np.sqrt(u.sum(1))
    return mu,se,t,(np.clip((Q-(k-1))/np.maximum(Q,1e-12),0,None) if k>1 else 0*Q),Q
def meta(S,mod=True):
    r=[hedges(X.values if hasattr(X,'values') else X,y,mod) for X,y in S.values()];return np.c_[tuple(a for a,b in r)],np.c_[tuple(b for a,b in r)]
def fdr(z,null):  # FDR permutasi gabungan antar-gen, dua sisi
    o=np.abs(z);n=np.sort(np.abs(null).ravel());p=(1+len(n)-np.searchsorted(n,o,'left'))/(1+len(n))
    from statsmodels.stats.multitest import multipletests as mt
    return p,mt(p,method='fdr_bh')[1]
def score(X,up,dn):
    Z=X.sub(X.mean(1),axis=0).div(X.std(1).replace(0,np.nan),axis=0)
    u=[g for g in up if g in Z.index];d=[g for g in dn if g in Z.index]
    return (Z.loc[u].sum()-Z.loc[d].sum())/(Z.loc[u+d].notna().sum())
