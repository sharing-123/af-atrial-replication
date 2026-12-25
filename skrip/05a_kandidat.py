# tabel kerja kurasi: gen kandidat per artikel (judul+abstrak) dan dataset yang dipakai (abstrak+teks penuh)
from lib import *
import json,re
sys.stdout.reconfigure(encoding='utf-8')
R=json.load(open('literatur/epmc.json'));A=annot('GPL570');sym=set(A.values)|{'SEPTIN6','H2AC18'}
STOP=set('AF AMI MI CAD HF PCR ROC AUC SVM GEO DEG DEGS KEGG PPI RNA DNA ATP ROS SR ACS CHD LASSO GO BP CC MF NK RF WAS SET REST IMPACT CAT MICE LARGE MAX GC CI OR T CELL DC TF ECM APC MET CS ICM DCM FC II III AIS AS SCD PC CP HR PAM ACE AR CA2 NHS BMI CKD PBMC MAP GSEA GSVA STAR EMT PD COPE DES LAD MS ICA SLE T2DM TG RAN SHE NOV PIP CLOCK SI STRING DAVID ORA GBM RFE MCC DAB PTM CIBERSORT MR OSA VHD LAA RAA HTN IV III TCF MCODE ANN KNN PV'.split())
G4=['GSE41177','GSE79768','GSE115574','GSE14975'];rows=[]
for r in R:
    t=re.sub('<[^>]+>','',r.get('title','')+' || '+r.get('abstractText',''));p=r.get('pmcid');f=f'literatur/xml/{p}.xml';full=''
    if p and os.path.exists(f):
        x=open(f,encoding='utf-8',errors='ignore').read();b=x.find('<body');e=x.rfind('</body>');full=re.sub('<[^>]+>',' ',x[b:e]) if b>0 else ''
    g=[w for w in dict.fromkeys(re.findall(r'\b[A-Z][A-Za-z0-9\-]{1,10}\b',t)) if w in sym and w not in STOP]
    ds=[d for d in G4 if d in t or d in full]
    rows.append(dict(id=r.get('pmid') or p or r['id'],pmcid=p,src=r['source'],tahun=r.get('pubYear'),doi=r.get('doi'),judul=r.get('title'),n_gen=len(g),gen=' '.join(g),dataset=' '.join(ds),teks_penuh=bool(full),abstrak=t))
T=pd.DataFrame(rows).drop_duplicates('id');T.to_csv('literatur/kandidat.csv',index=False)
print('artikel',len(T),'teks penuh',T.teks_penuh.sum(),'ada dataset',(T.dataset!='').sum(),'gen 1-20',T.n_gen.between(1,20).sum(),'41177+79768',(T.dataset.str.contains('41177')&T.dataset.str.contains('79768')).sum())
