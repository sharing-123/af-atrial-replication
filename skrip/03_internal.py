from lib import *
import json
S,PH=cohorts();ix=list(S.values())[0][0].index;V={n:(X.values,y) for n,(X,y) in S.items()};N=list(V)
G,W=meta(V);mu,se,t2,I2,Q=rem(G,W);z=mu/se
r=np.random.default_rng(1);B=1000
import concurrent.futures as cf
def one(seed):
    q=np.random.default_rng(seed);P={n:(X,q.permutation(y)) for n,(X,y) in V.items()};g,w=meta(P);m,s,*_=rem(g,w);return (m/s).astype('f4'),(np.abs(np.sign(g).sum(1))==4)
def auc_all(V): 
    o=[]
    for X,y in V.values(): R=X.argsort(1).argsort(1)+1.;a,b=y.sum(),(~y).sum();o.append((R[:,y].sum(1)-a*(a+1)/2)/(a*b))
    return np.c_[tuple(o)]
def pil(V): A=auc_all(V)-.5;return (np.abs(np.sign(A).sum(1))==4)&(np.abs(A)>.2).all(1)
if __name__=='__main__':
    with cf.ProcessPoolExecutor(12) as ex: O=list(ex.map(one,range(B),chunksize=20))
    nul=np.array([a for a,_ in O]);dirn=np.array([b for _,b in O]);p,q=fdr(z,nul);same=np.abs(np.sign(G).sum(1))==4
    core=(q<.05)&same
    # jumlah gen inti pada label acak: ambang |z| yang sama
    cut=np.abs(z[q<.05]).min() if (q<.05).any() else np.inf;nc=((np.abs(nul)>=cut)&dirn).sum(1)
    A=auc_all(V);pk=pil(V)
    pn=[]
    for i in range(300): q_=np.random.default_rng(9000+i);pn.append(pil({n:(X,q_.permutation(y)) for n,(X,y) in V.items()}).sum())
    T=pd.DataFrame(G,columns=['g_'+n for n in N],index=ix).assign(**{'v_'+n:W[:,i] for i,n in enumerate(N)},**{'auc_'+n:A[:,i] for i,n in enumerate(N)},g=mu,se=se,tau2=t2,I2=I2,z=z,p=p,fdr=q,searah=same,inti=core,pilot4=pk)
    T.index.name='gen';T.sort_values('z',key=abs,ascending=False).to_csv('hasil/meta_gen.csv');np.save('hasil/null_z.npy',nul)
    from statsmodels.stats.multitest import multipletests as mt
    tunggal={}
    for n,(X,y) in V.items():
        g,w=hedges(X,y);a=X[:,y];b=X[:,~y];tt=stats.ttest_ind(a,b,axis=1).pvalue;tunggal[n]=int(mt(np.nan_to_num(tt,nan=1),method='fdr_bh')[0].sum())
    R=dict(gen=len(ix),fdr05=int((q<.05).sum()),fdr10=int((q<.1).sum()),inti=int(core.sum()),naik=int((core&(mu>0)).sum()),turun=int((core&(mu<0)).sum()),ambang_z=float(cut),null_median=float(np.median(nc)),null_95=float(np.quantile(nc,.95)),p_jumlah=float((1+(nc>=core.sum()).sum())/(B+1)),searah=float(same.mean()),searah_null=float(dirn.mean()),pilot4=int(pk.sum()),pilot_null_median=float(np.median(pn)),pilot_null95=float(np.quantile(pn,.95)),pilot_p=float((1+(np.array(pn)>=pk.sum()).sum())/301),I2_median=float(np.median(I2)),I2_inti=float(np.median(I2[core])) if core.any() else None,deg_tunggal=tunggal,korelasi=pd.DataFrame(G,columns=N).corr('spearman').round(3).to_dict())
    c=T[T.inti];
    if len(c)<10: c=T[T.searah]; c=c.loc[c.z.abs().nlargest(50).index]
    if len(c)>200: c=c.loc[c.z.abs().nlargest(200).index]
    R['skor_n']=len(c);json.dump(dict(naik=c.index[c.z>0].tolist(),turun=c.index[c.z<0].tolist()),open('hasil/gen_skor.json','w'),indent=0)
    json.dump(R,open('hasil/internal.json','w'),indent=1);print(json.dumps(R,indent=0));print(T.sort_values('z',key=abs,ascending=False)[['g','se','I2','z','fdr','searah','pilot4']].head(25).round(3).to_string())
