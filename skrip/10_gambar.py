from lib import *
import json,matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':9,'axes.titleweight':'bold','axes.titlelocation':'left','figure.dpi':110})
R_,B_,K_,L_='#C44E52','#2F6DA8','#333333','#B8BEC6';F='gambar/';os.makedirs(F,exist_ok=True)
def sv(f,n): f.savefig(F+n+'.png',dpi=300,bbox_inches='tight',facecolor='w');f.savefig(F+n+'.tif',dpi=300,bbox_inches='tight',facecolor='w',pil_kwargs=dict(compression='tiff_lzw'));plt.close(f)
M=pd.read_csv('hasil/meta_gen.csv',index_col=0);j=lambda n:json.load(open(f'hasil/{n}.json'));PG,MU,IN,LI,EX,KE,DA=map(j,['pasien_ganda_uji','mutu','internal','replikasi_literatur','eksternal','ketahanan','dampak'])
# 1 alur
f,a=plt.subplots(figsize=(7,4.3));a.axis('off');a.set(xlim=(0,10),ylim=(0,6.2))
def bx(x,y,w,h,t,c='#EEF2F6'): a.add_patch(plt.Rectangle((x,y),w,h,fc=c,ec=K_,lw=.7));a.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=7)
bx(.1,5.1,4.6,1,'Four left atrial microarray datasets\nGSE41177, GSE79768, GSE115574, GSE14975\n42 AF and 29 SR arrays')
bx(.1,3.55,4.6,1,'Integrity checks\n4 patients in two datasets: one copy each removed\n2 failed arrays removed; quantile normalization')
bx(.1,2.0,4.6,1,'Meta-analysis of 15,636 genes\n38 AF and 27 SR patients\n134 core genes (51 up, 83 down), then frozen')
bx(.1,.4,4.6,1,'Single core-gene score, opened once in 4 cohorts\n30 AF and 39 SR patients',c='#FBECEC')
bx(5.4,5.1,4.5,1,'203 AF articles in Europe PMC\nusing at least one of the four datasets')
bx(5.4,3.55,4.5,1,'146 articles kept after curation\n667 article-gene claims, 452 genes')
bx(5.4,2.0,4.5,1,'567 claims from 128 articles\ntested in datasets the article did not use')
for y in (5.1,3.55,2.0): a.annotate('',(2.4,y-.55 if y>2.1 else 1.4),(2.4,y),arrowprops=dict(arrowstyle='->',lw=.8))
for y in (5.1,3.55): a.annotate('',(7.65,y-.55),(7.65,y),arrowprops=dict(arrowstyle='->',lw=.8))
sv(f,'Fig1')
# 2 integritas
f,ax=plt.subplots(1,3,figsize=(7.2,2.7),gridspec_kw=dict(wspace=.55,width_ratios=[1.15,1,1]))
v=pd.read_csv('hasil/matriks_pasien_ganda.csv',index_col=0).values.ravel();ax[0].hist(v,40,color=L_)
for t in PG['top8'][:4]: ax[0].plot([t[2]]*2,[0,20],color=R_,lw=1.3)
ax[0].set(ylim=(0,27),title='A  Shared patients',xlabel='Fingerprint correlation between\npatients of GSE41177 and GSE79768',ylabel='Patient pairs (n = 247)');ax[0].text(.98,.98,'red: 4 closest pairs,\nsame age and sex',color=R_,fontsize=6.5,transform=ax[0].transAxes,ha='right',va='top')
S,PH=cohorts(norm=False,qc=0);X,y=S['GSE41177'];me=X.median().values;q=mutu(X)
for l,c,xx in((False,B_,0),(True,R_,1)): k=y==l;ax[1].scatter(np.random.default_rng(1).normal(xx,.07,k.sum()),me[k],c=c,s=16)
i=np.argmin(q);ax[1].annotate('failed array\nGSM1005420',(0,me[i]),(.25,me[i]-.05),fontsize=6.5);ax[1].set(xticks=[0,1],xticklabels=['SR','AF'],xlim=(-.5,1.5),title='B  GSE41177 as deposited',ylabel='Median log2 expression per array')
n=list(MU);p=np.arange(4);ax[2].bar(p-.2,[100*MU[k]['pct_naik_mentah'] for k in n],.38,color=L_,label='as deposited');ax[2].bar(p+.2,[100*MU[k]['pct_naik_norm'] for k in n],.38,color=B_,label='normalized');ax[2].axhline(50,color=K_,lw=.6,ls=':');ax[2].set(xticks=p,ylabel='Genes higher in AF (%)',title='C  Direction of change',ylim=(0,125));ax[2].set_xticklabels(n,rotation=40,ha='right');ax[2].legend(frameon=False,fontsize=6.5,loc='upper right',ncol=1);sv(f,'Fig2')
# 3 meta
f,ax=plt.subplots(1,2,figsize=(7.2,4.6),gridspec_kw=dict(wspace=.45,width_ratios=[1,1.05]));P=-np.log10(M.p);ax[0].scatter(M.g,P,s=3,c=L_,lw=0,rasterized=True)
for s,c in((1,R_),(-1,B_)): k=M.inti&(np.sign(M.g)==s);ax[0].scatter(M.g[k],P[k],s=9,c=c,lw=0)
for g,o in {'GALNT16':(-8,5),'TRDN':(6,-2),'RCAN1':(4,3),'RORB':(6,3),'JPH1':(6,-6),'SLC6A6':(5,-1),'CXCR4':(-30,2),'TYROBP':(6,-2),'KCNK3':(4,3)}.items(): ax[0].annotate(g,(M.g[g],P[g]),xytext=o,textcoords='offset points',fontsize=6.5,style='italic')
ax[0].set(xlabel='Pooled effect (Hedges g, AF vs SR)',ylabel='-log10 permutation P',title='A  Meta-analysis')
T=pd.concat([M[M.inti&(M.g>0)].head(12),M[M.inti&(M.g<0)].head(12)]).sort_values('g');c=[x for x in M if x.startswith('g_')];im=ax[1].imshow(np.c_[T[c].values,T.g],cmap='RdBu_r',vmin=-3,vmax=3,aspect='auto');ax[1].set(xticks=range(5),yticks=range(len(T)),title='B  Leading core genes');ax[1].set_xticklabels([x[2:] for x in c]+['Pooled'],rotation=40,ha='right');ax[1].set_yticklabels(T.index,style='italic',fontsize=6.5);ax[1].axvline(3.5,color='w',lw=2);f.colorbar(im,ax=ax[1],shrink=.5,label='Hedges g');sv(f,'Fig3')
# 4 literatur
f,ax=plt.subplots(1,2,figsize=(7.2,3.3),gridspec_kw=dict(wspace=.5));b=[LI['replikasi'],LI['latar_padan_z'],LI['latar_semua_gen']];ax[0].bar(range(3),[100*x for x in b],color=[R_,L_,L_],width=.6);lo,hi=LI['replikasi_ik'];ax[0].errorbar(0,100*b[0],[[100*(b[0]-lo)],[100*(hi-b[0])]],c=K_,capsize=3,lw=1);ax[0].set(xticks=range(3),ylabel='Replicated in unused datasets (%)',title='A  567 published claims',ylim=(0,32));ax[0].set_xticklabels(['Published\ngenes','Matched\nbackground','All genes'])
for i,x in enumerate(b): ax[0].text(i+(.08 if i==0 else 0),100*x+(.6 if i else .6),f'{100*x:.1f}',ha='left' if i==0 else 'center',fontsize=7)
D=pd.DataFrame(LI['paling_sering'][:15])[::-1];ax[1].barh(D.gen,D.g,color=[(R_ if a else L_) for a in D.inti]);ax[1].axvline(0,color=K_,lw=.6);ax[1].set(xlabel='Pooled effect (Hedges g)',title='B  Most often published genes');ax[1].set_yticks(range(len(D)));ax[1].set_yticklabels([f'{g} ({n})' for g,n in zip(D.gen,D.n)],fontsize=6.5);ax[1].text(.98,.02,'red: core gene\n(n): articles',transform=ax[1].transAxes,ha='right',fontsize=6.5);sv(f,'Fig4')
# 5 eksternal
f,ax=plt.subplots(1,2,figsize=(7.4,3.2),gridspec_kw=dict(wspace=.75));k=list(EX)[:4];lab=['GSE128188\nleft, tissue','GSE138252\nleft, nuclei','GSE269882\nright, tissue','GSE2240\nright, tissue'];e=pd.read_csv('hasil/eksternal_skor.csv')
for i,n in enumerate(k):
    for l,c,dx in((False,B_,-.17),(True,R_,.17)): z=e[(e.kohort==n)&(e.AF==l)].skor;ax[0].scatter(np.random.default_rng(i).normal(i+dx,.04,len(z)),z,s=11,c=c,lw=0);ax[0].hlines(z.mean(),i+dx-.12,i+dx+.12,color=K_,lw=1)
ax[0].axhline(0,color=K_,lw=.4,ls=':');ax[0].set(xticks=range(4),ylabel='Core-gene score',title='A  Score by rhythm (blue SR, red AF)');ax[0].set_xticklabels(lab,fontsize=6.2)
for i,n in enumerate(k): o=EX[n];ax[1].errorbar(o['g'],4-i,xerr=[[o['g']-o['lo']],[o['hi']-o['g']]],fmt='s',c=K_,ms=4,lw=1,capsize=2);ax[1].text(3.4,4-i,f"{o['g']:.2f} ({o['lo']:.2f} to {o['hi']:.2f})",fontsize=6.5,va='center')
o=EX['UTAMA gabungan 4'];ax[1].fill([o['lo'],o['g'],o['hi'],o['g']],[0,.25,0,-.25],color=R_);ax[1].text(3.4,0,f"{o['g']:.2f} ({o['lo']:.2f} to {o['hi']:.2f})",fontsize=6.5,va='center',weight='bold');ax[1].axvline(0,color=K_,lw=.6);ax[1].set(yticks=[4,3,2,1,0],xlim=(-1.6,3.3),xlabel='Hedges g (95% CI)',title='B  Prespecified primary test');ax[1].set_yticklabels([x.replace('\n',' ') for x in lab]+['Pooled'],fontsize=6.5);sv(f,'Fig5')
# 6 daya
f,a=plt.subplots(figsize=(3.8,2.9));n=[5,10,15,20,30,50,100,150,200]
for l,c,t in(('apa adanya',L_,'Effects as estimated'),('susut LODO',R_,'Effects corrected for selection')): a.plot(n,[100*KE['daya_alfa0.001'][l][str(x)] for x in n],'-o',c=c,ms=3,label=t)
a.axvspan(2,15,color='#F1F3F5',zorder=0);a.text(4,103,'datasets\nin use',fontsize=6.5,va='bottom');a.axhline(80,ls=':',c=K_,lw=.6);a.set(xlabel='Patients per group',ylabel='Core genes detected (%)',ylim=(0,118),yticks=[0,20,40,60,80,100]);a.legend(frameon=False,fontsize=6.5,loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2,columnspacing=1);sv(f,'Fig6')
