# dampak pasien ganda dan matriks tak ternormalisasi terhadap daftar gen (ambang |z| final yang sama)
from lib import *
import json
M=pd.read_csv('hasil/meta_gen.csv',index_col=0);cut=json.load(open('hasil/internal.json'))['ambang_z'];fin=set(M.index[M.inti]);O={}
for nm,k in {'mentah, pasien ganda ada':dict(drop=False,norm=False,qc=0),'mentah, tanpa ganda':dict(drop=True,norm=False,qc=0),'normal, pasien ganda ada':dict(drop=False),'final':dict()}.items():
    S,_=cohorts(**k);ix=list(S.values())[0][0].index;G,W=meta(S);mu,se,_,I2,_=rem(G,W);z=pd.Series(mu/se,index=ix);same=np.abs(np.sign(G).sum(1))==4;c=(z.abs()>=cut).values&same;s=set(ix[c])
    O[nm]=dict(AF_SR=[f'{y.sum()}/{(~y).sum()}' for _,y in S.values()],inti=int(c.sum()),naik=int((c&(z>0).values).sum()),sama_final=len(s&fin),jaccard=len(s&fin)/len(s|fin),rho_41177_79768=float(stats.spearmanr(G[:,0],G[:,1])[0]))
json.dump(O,open('hasil/dampak.json','w'),indent=1);print(json.dumps(O))
print('naik',M.index[M.inti&(M.g>0)].tolist());print('turun',M.index[M.inti&(M.g<0)].tolist());print(M.loc[[g for g in ['KCNK3','JPH2','PITX2','KCNA5','RCAN1','NPC2','C1QC','HEXB','SLC6A6'] if g in M.index],['g','fdr','I2','searah','inti']].round(3).to_string())
