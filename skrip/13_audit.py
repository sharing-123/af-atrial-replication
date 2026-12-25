# cocokkan angka kunci dengan hasil/, dan hitung ulang uji utama dari skor per pasien
from lib import *
import json
j=lambda n:json.load(open(f'hasil/{n}.json'));E=j('eksternal');MU=j('mutu');ok=[]
def c(n,a,b,t=1e-6): ok.append(abs(a-b)<=t);print('OK ' if ok[-1] else 'SALAH',n,a,b)
R,_=cohorts(raw=True,drop=False);c('AF awal',sum(y.sum() for _,y in R.values()),42);c('SR awal',sum((~y).sum() for _,y in R.values()),29)
c('AF akhir',sum(MU[k]['AF'] for k in MU),38);c('SR akhir',sum(MU[k]['SR'] for k in MU),27);K=list(E)[:4];c('AF ekst',sum(E[k]['AF'] for k in K),30);c('SR ekst',sum(E[k]['SR'] for k in K),39)
o=[MU[k]['pct_naik_mentah'] for k in list(MU)[1:]];c('rentang min',round(min(o),2),.44);c('rentang maks',round(max(o),2),.50)
s=pd.read_csv('hasil/eksternal_skor.csv');G=[];W=[]
for k in K: # rumus ditulis ulang, tidak memakai hedges()
    d=s[s.kohort==k];a,b=d[d.AF].skor.values,d[~d.AF].skor.values;n,m=len(a),len(b);sp=np.sqrt(((n-1)*a.var(ddof=1)+(m-1)*b.var(ddof=1))/(n+m-2));g=(a.mean()-b.mean())/sp*(1-3/(4*(n+m-2)-1));c('g '+k,g,E[k]['g'],1e-6);G.append(g);W.append((n+m)/(n*m)+g*g/(2*(n+m)))
s5=pd.read_csv('hasil/eksternal_tambahan_skor.csv');T5=j('eksternal_tambahan');a,b=s5[s5.AF].skor.values,s5[~s5.AF].skor.values;n,m=len(a),len(b);sp=np.sqrt(((n-1)*a.var(ddof=1)+(m-1)*b.var(ddof=1))/(n+m-2));g5=(a.mean()-b.mean())/sp*(1-3/(4*(n+m-2)-1));v5=(n+m)/(n*m)+g5*g5/(2*(n+m));c('g GSE282504',g5,T5['GSE282504 (kiri)']['g']);c('AUC GSE282504',(a[:,None]>b).mean(),T5['GSE282504 (kiri)']['auc'])
from statsmodels.stats.meta_analysis import combine_effects
r=combine_effects(np.array(G),np.array(W),method_re='dl').summary_frame().loc['random effect'];P=E['UTAMA gabungan 4'];c('gabungan',r.eff,P['g'],1e-6);c('batas bawah',r.ci_low,P['lo'],1e-3);c('batas atas',r.ci_upp,P['hi'],1e-3)
r5=combine_effects(np.array(G+[g5]),np.array(W+[v5]),method_re='dl').summary_frame().loc['random effect'];c('gabungan 5',r5.eff,T5['post hoc semua kohort']['g']);c('batas bawah 5',r5.ci_low,T5['post hoc semua kohort']['lo'],1e-3)
tp=pd.read_csv('hasil/tanggal_pindai.csv')
for q in('GSE41177','GSE79768'): d=tp[tp.seri==q];c('hari pindai bersama '+q,len(set(d[d.AF].tgl)&set(d[~d.AF].tgl)),0)
mc=pd.read_csv('hasil/matriks_cel.csv',index_col=0);v=mc.stack().sort_values(ascending=False);c('4 pasangan CEL',float(set(v.index[:4])=={('AF2','AF19'),('AF7','AF32'),('SR1','SR76'),('AF8','AF34')}),1)
import hashlib;c('hash gen beku',float(hashlib.sha256(open('hasil/gen_skor.json','rb').read()).hexdigest() in open('hasil/hash_gen_beku.txt').read()),1)
M=pd.read_csv('hasil/meta_gen.csv',index_col=0);x=M.sample(300,random_state=1);gc=[q for q in M if q.startswith('g_')];vc=[q for q in M if q.startswith('v_')]
D1=[];D0=[];neg=[]
for _,a in x.iterrows():  # statsmodels tidak memotong tau2 negatif; untuk gen itu pembanding yang benar adalah efek tetap
    r=combine_effects(a[gc].values.astype(float),a[vc].values.astype(float),method_re='dl');f=r.summary_frame()
    if a.tau2>0: D1.append(abs(f.loc['random effect','eff']-a.g))
    else: neg.append(r.tau2<=0);D0.append(abs(f.loc['fixed effect','eff']-a.g))
print('gen tau2>0',len(D1),'tau2=0',len(D0));c('meta tau2>0',max(D1),0,1e-6);c('meta tau2=0 (efek tetap)',max(D0),0,1e-6);c('tau2 mentah <=0 pada semua gen tau2=0',float(all(neg)),1)
c('gen inti',M.inti.sum(),134)
print('SEMUA COCOK' if all(ok) else 'ADA YANG SALAH')
