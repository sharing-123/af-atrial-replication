# kumpulkan artikel AF yang memakai >=1 dari 4 dataset; teks penuh OA dari Europe PMC
import json,os,sys,urllib.request,urllib.parse,datetime
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
B='https://www.ebi.ac.uk/europepmc/webservices/rest/'
import gzip,time
def get(u):
    for i in range(6):
        try:
            r=urllib.request.urlopen(urllib.request.Request(u,headers={'Accept-Encoding':'gzip'}),timeout=45);x=r.read();return gzip.decompress(x) if x[:2]==b'\x1f\x8b' else x
        except Exception as e:
            if getattr(e,'code',0)==404: raise
            time.sleep(2+2*i);err=e
    raise err
def s(q,full=True):
    o=[];c='*'
    while True:
        r=json.loads(get(B+'search?'+urllib.parse.urlencode(dict(query=q,format='json',pageSize=25 if full else 1,resultType='core' if full else 'lite',cursorMark=c))))
        if not full: return r['hitCount']
        o+=r['resultList']['result']
        if r.get('nextCursorMark',c)==c or not r['resultList']['result']: return o
        c=r['nextCursorMark']
G=['GSE41177','GSE79768','GSE115574','GSE14975'];any_='('+' OR '.join(G)+')'
Q={'main':any_+' AND (TITLE:"atrial fibrillation" OR ABSTRACT:"atrial fibrillation")',
 'both':'GSE41177 AND GSE79768','both_AF':'GSE41177 AND GSE79768 AND (TITLE:"atrial fibrillation" OR ABSTRACT:"atrial fibrillation")',
 'replik':any_+' AND (ABSTRACT:"replicability" OR ABSTRACT:"reproducibility" OR ABSTRACT:"replication" OR ABSTRACT:"meta-analysis") AND "atrial fibrillation"',
 'overlap':'GSE41177 AND GSE79768 AND ("same patients" OR "overlapping patients" OR "duplicate samples" OR "overlapping samples" OR "patient overlap" OR "sample overlap")',
 'judul':'(TITLE:"atrial fibrillation") AND (TITLE:replicability OR TITLE:reproducibility OR TITLE:"meta-analysis") AND (TITLE:transcriptome OR TITLE:transcriptomic OR TITLE:"gene expression" OR TITLE:"RNA-seq" OR TITLE:microarray)'}
n={k:s(q,False) for k,q in Q.items()};n['tanggal']=str(datetime.date.today());json.dump(dict(q=Q,n=n),open('hasil/pencarian.json','w'),indent=1);print(n)
sys.stdout.reconfigure(encoding='utf-8')
for k in('replik','overlap','judul'):
    print('--',k);[print(' ',r.get('pmid'),r.get('pubYear'),r['title'][:150]) for r in s(Q[k])[:30]]
R=s(Q['main']);json.dump(R,open('literatur/epmc.json','w'))
print('artikel',len(R),'OA',sum(r.get('isOpenAccess')=='Y' for r in R),'preprint',sum(r['source']=='PPR' for r in R),'PMC',sum('pmcid' in r for r in R))
def g(r):
    p=r.get('pmcid');f=f'literatur/xml/{p}.xml'
    if not p or os.path.exists(f): return
    try: x=get(B+p+'/fullTextXML');open(f,'wb').write(x)
    except Exception as e: return p
with ThreadPoolExecutor(6) as ex: bad=[x for x in ex.map(g,R) if x]
print('gagal',len(bad),'xml',len(os.listdir('literatur/xml')))
