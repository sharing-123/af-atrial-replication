# AMANDEMEN A5: sidik jari tingkat probe dari CEL. Hasil: hasil/cel_pasien_ganda.json
from lib import *
import json
P=pd.read_csv('ekst/probe/probe.csv.gz');P.columns=['x','y','ps'];P=P[~P.ps.str.startswith('AFFX')].sort_values('ps',kind='stable');ix=(P.y*1164+P.x).values;kode=pd.factorize(P.ps)[0];n=np.bincount(kode)
aw=np.r_[0,np.cumsum(n)[:-1]];ok11=n[kode]==11;ix=ix[ok11];nps=ok11.sum()//11
R={};HD={};MED={}
for g in('GSE41177','GSE79768'):
    H=pd.read_csv(f'hasil/cel_tajuk_{g}.csv',dtype=str).fillna('');V=np.load(f'ekst/cel/{g}.npy',mmap_mode='r');X=np.array(V[:,ix]).T;MED[g]=pd.Series(np.median(X,0),index=H.gsm)
    X=qnorm(pd.DataFrame(X)).values;X=X.reshape(nps,11,-1);E=np.median(X,1);R[g]=((X-E[:,None])).reshape(nps*11,-1);HD[g]=(H,E)
def pas(g):
    _,p=load(g);t=p.title.str.strip();out={}
    for i,s in t.items():
        af='AF' if s.startswith(('AF','Atrial')) else 'SR';k=af+s.split('_')[-1];out.setdefault(k,{})['b' if ('LAPV' in s or 'right' in s) else 'a']=i
    return out
Q={g:pas(g) for g in R};B={}
for g in R:
    pos={s:i for i,s in enumerate(HD[g][0].gsm)};K=[k for k,v in Q[g].items() if v['a'] in pos and v['b'] in pos];B[g]=(K,R[g][:,[pos[Q[g][k]['a']] for k in K]],R[g][:,[pos[Q[g][k]['b']] for k in K]])
def rr(a,b): a=a-a.mean(1,keepdims=True);b=b-b.mean(1,keepdims=True);return (a*b).sum(1)/np.sqrt((a**2).sum(1)*(b**2).sum(1)+1e-12)
s=[rr(a,b) for _,a,b in B.values()];sd=[((a+b)/2).std(1) for _,a,b in B.values()]
hasil={}
for amb in(.7,.8,.9):
    k=(s[0]>amb)&(s[1]>amb)&(sd[0]>.25)&(sd[1]>.25);Z=[]
    for _,a,b in B.values(): Z.append([(q[k]-q[k].mean(1,keepdims=True))/q[k].std(1,keepdims=True) for q in(a,b)])
    m=[(z[0]+z[1])/2 for z in Z];n1=m[0].shape[1];C=np.corrcoef(m[0].T,m[1].T)[:n1,n1:];K1,K2=B['GSE41177'][0],B['GSE79768'][0];o=np.argsort(-C.ravel());top=[(K1[i//len(K2)],K2[i%len(K2)],round(float(C.ravel()[i]),3),bool(C[i//len(K2)].argmax()==i%len(K2) and C[:,i%len(K2)].argmax()==i//len(K2))) for i in o[:7]]
    dl=[np.corrcoef(z[0].T,z[1].T)[:z[0].shape[1],z[0].shape[1]:] for z in Z];hasil[str(amb)]=dict(probe=int(k.sum()),atas=top,dalam_orang=[round(float(np.diag(d).min()),3) for d in dl],antar_orang_maks_dalam_seri=[round(float((d-9*np.eye(len(d))).max()),3) for d in dl])
    if amb==.8: pd.DataFrame(C,index=K1,columns=K2).to_csv('hasil/matriks_cel.csv')
h1,h2=HD['GSE41177'][0],HD['GSE79768'][0];O=dict(probe_uji=int(nps*11),ambang=hasil,array_identik=int(h1.md5.isin(h2.md5).sum()),tgl={g:HD[g][0].set_index('gsm').pindai.to_dict() for g in R})
_,p=load('GSE41177');la=p.title.str.contains('LAA');sr=p.title.str.startswith('Sinus');M=MED['GSE41177'];O['median_mentah_41177']=dict(SR=[round(float(M[i]),2) for i in p.index[la&sr]],AF_median=float(M[p.index[la&~sr]].median()),AF_min=float(M[p.index[la&~sr]].min()),AF_maks=float(M[p.index[la&~sr]].max()))
json.dump(O,open('hasil/cel_pasien_ganda.json','w'),indent=1)
for a,v in hasil.items(): print(a,json.dumps(v))
print('array identik',O['array_identik'],O['median_mentah_41177'])
for a,b in [('SR1','SR76'),('AF2','AF19'),('AF7','AF32'),('AF8','AF34')]:
    for g,k in(('GSE41177',a),('GSE79768',b)): H=HD[g][0].set_index('gsm');print(g,k,[(i,H.pindai[i],H.dat[i]) for i in Q[g][k].values()])
