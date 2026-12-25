# hasil/ -> docs/evidence.json, the only numbers the 3D page is allowed to show
import json,numpy as np,pandas as pd
j=lambda n:json.load(open(f'hasil/{n}.json'));C=pd.read_csv('hasil/matriks_cel.csv',index_col=0);T=pd.read_csv('hasil/tanggal_pindai.csv');M=pd.read_csv('hasil/meta_gen.csv',index_col=0);Q=pd.read_csv('hasil/pasangan_artikel_gen.csv');L=j('replikasi_literatur');E=j('eksternal');X=j('eksternal_tambahan');MU=j('mutu')
q=Q[Q.bisa_uji.astype(str)=='True'];rep=int((q.replikasi.astype(str).isin(['True','1','1.0'])).sum());assert len(q)==L['pasangan_uji'] and abs(rep/len(q)-L['replikasi'])<1e-9,(len(q),rep,L['replikasi'])
s=pd.concat([pd.read_csv('hasil/eksternal_skor.csv'),pd.read_csv('hasil/eksternal_tambahan_skor.csv')]);K=list(E)[:4]+['GSE282504 (kiri)']
O=dict(pairs=dict(rows=list(C.index),cols=list(C),r=C.round(3).values.tolist()),
 scans={g:[[t,int(((d.tgl==t)&d.AF).sum()),int(((d.tgl==t)&~d.AF).sum())] for t in sorted(d.tgl.unique())] for g,d in T.groupby('seri',sort=False)},
 genes=dict(n=len(M),core=int(M.inti.sum()),up=int((M.inti&(M.g>0)).sum()),g=M.g.round(2).tolist(),p=(-np.log10(M.p)).round(2).tolist(),inti=M.inti.astype(int).tolist()),
 claims=dict(n=len(q),replicated=rep,rate=L['replikasi'],lo=L['replikasi_ik'][0],hi=L['replikasi_ik'][1],background=L['latar_padan_z'],articles=L['artikel']),
 cohorts=[dict(id=k.split(' ')[0],g=o['g'],lo=o['lo'],hi=o['hi'],auc=o['auc'],af=s[(s.kohort==k)&s.AF].skor.round(3).tolist(),sr=s[(s.kohort==k)&~s.AF].skor.round(3).tolist()) for k in K for o in [E.get(k) or X[k]]],
 pooled={a:E['UTAMA gabungan 4'][a] for a in('g','lo','hi','p')},shift=[MU['GSE41177']['pct_naik_mentah'],MU['GSE41177']['pct_naik_norm']])
json.dump(O,open('docs/evidence.json','w'),separators=(',',':'));print(rep,len(q),{g:len(v) for g,v in O['scans'].items()},[ (c['id'],round(min(c['af']+c['sr']),2),round(max(c['af']+c['sr']),2)) for c in O['cohorts']],max(O['genes']['p']),min(O['genes']['g']),max(O['genes']['g']))
