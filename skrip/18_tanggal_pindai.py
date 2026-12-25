# Tanggal pindai keempat dataset; GSE115574 & GSE14975 cukup potongan awal berkas CEL
from lib import *
import json,re,zlib,urllib.request,concurrent.futures as cf
def get(u,h={}):
    for k in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=40).read()
        except Exception as e: er=e
    return b''
def tgl(b):
    for enc in('latin1','utf-16-be','utf-16-le'):
        for o in(0,1):
            t=b[o:].decode(enc,'ignore');m=re.search(r'(\d{4}-\d\d-\d\d)T\d\d:\d\d',t) or re.search(r'(\d\d/\d\d/\d\d) \d\d:\d\d:\d\d',t)
            if m: a=m.group(1);return a if '-' in a else f'20{a[6:]}-{a[:2]}-{a[3:5]}'
    return ''
S,PH=cohorts(drop=False,raw=True);rows=[]
for g,(X,y) in S.items():
    if g in('GSE41177','GSE79768'): d=pd.read_csv(f'hasil/cel_tajuk_{g}.csv').set_index('gsm').pindai.str[:10].to_dict()
    else:
        t=get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=gsm&form=text&view=brief').decode('utf8','ignore');u=dict((a.split('/')[-1].split('_')[0].split('.')[0],a) for a in re.findall(r'ftp://\S+?\.cel\.gz',t,re.I))
        f=lambda i:(i,tgl(zlib.decompressobj(31).decompress(get(u[i].replace('ftp://','https://'),{'Range':'bytes=0-30000'})))) if i in u else (i,'')
        with cf.ThreadPoolExecutor(4) as p: d=dict(p.map(f,X.columns))
    rows+=[(g,i,bool(l),d.get(i,'')) for i,l in zip(X.columns,y)]
D=pd.DataFrame(rows,columns='seri gsm AF tgl'.split());D.to_csv('hasil/tanggal_pindai.csv',index=False);O={}
for g,d in D.groupby('seri',sort=False):
    c=pd.crosstab(d.tgl,d.AF);b=c[(c>0).all(axis=1)];O[g]=dict(n=len(d),tanpa_tgl=int((d.tgl=='').sum()),hari=len(c),hari_campuran=len(b),array_hari_campuran=int(b.values.sum()));print(g,O[g]);print(c.T.to_string())
json.dump(O,open('hasil/tanggal_pindai.json','w'),indent=1)
