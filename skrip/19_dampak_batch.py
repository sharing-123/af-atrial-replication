# Eksploratif: seberapa jauh gen inti dan klaim literatur bergantung pada 2 dataset yang batch-nya berimpit dengan irama
from lib import *
import json
M=pd.read_csv('hasil/meta_gen.csv',index_col=0);D=['GSE41177','GSE79768','GSE115574','GSE14975'];G=M[['g_'+d for d in D]].values;W=M[['v_'+d for d in D]].values;I=M.inti.values
def m(ix): a,s,*_=rem(G[:,ix],W[:,ix]);return a,a/s
gb,zb=m([2,3]);gc,zc=m([0,1]);sg=np.sign(M.g.values);p=2*stats.norm.sf(abs(zb))
from statsmodels.stats.multitest import multipletests as mt
O=dict(inti=int(I.sum()),inti_p05_seimbang=float((p[I]<.05).mean()),semua_p05_seimbang=float((p<.05).mean()),inti_g_seimbang=float(np.median(sg[I]*gb[I])),inti_g_berimpit=float(np.median(sg[I]*gc[I])),rho_semua=float(stats.spearmanr(gb,gc)[0]),fdr05_seimbang=int((mt(p,method='fdr_bh')[1]<.05).sum()))
K=pd.read_csv('hasil/kurasi_literatur.csv',dtype=str).fillna('');K=K[K.gen!='']
s=K.dataset.str.split().map(set);b={'GSE41177','GSE79768'};O.update(artikel=len(K),artikel_salah_satu=int(s.map(lambda x:bool(x&b)).sum()),artikel_hanya_berimpit=int(s.map(lambda x:x<=b).sum()))
json.dump(O,open('hasil/dampak_batch.json','w'),indent=1);print(O)
