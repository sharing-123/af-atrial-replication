import pandas as pd,json,urllib.request,urllib.parse,time
from concurrent.futures import ThreadPoolExecutor
def tanya(L,scope):
    def f(b):
        for k in range(4):
            try:
                q=urllib.parse.urlencode(dict(q=','.join(b),scopes=scope,fields='symbol',species='human')).encode()
                return json.load(urllib.request.urlopen(urllib.request.Request('https://mygene.info/v3/query',q),timeout=40))
            except Exception as e: time.sleep(2*(k+1));er=e
        raise er
    m={}
    with ThreadPoolExecutor(4) as p:
        for R in p.map(f,[L[i:i+1000] for i in range(0,len(L),1000)]):
            for x in R:
                if 'symbol' in x: m.setdefault(x['query'],x['symbol'])
    return m
m=json.load(open('ekst/ensembl_symbol.json'));a=pd.read_csv('ekst/GSE282504/GSE282504.tsv.gz',sep='\t',index_col=0)
a=a[(a>0).any(axis=1)];L=[i for i in a.index if i.startswith('ENSG') and i not in m];print('ENSG dipetakan ulang',len(L));m.update(tanya(L,'ensembl.gene'));json.dump(m,open('ekst/peta_ensg_tambahan.json','w'))
t=pd.read_csv('ekst/GSE219054/GSE219054_Homo_counts_allsamples.txt.gz',sep='\t',index_col=0);L=[i.split('.')[0] for i in t[(t>0).any(axis=1)].index if str(i).startswith('ENST')]
n=tanya(L,'ensembl.transcript');json.dump(n,open('ekst/peta_enst.json','w'));J=json.load(open('hasil/gen_skor.json'));I=J['naik']+J['turun'];A={m.get(i) for i in a.index}
print('ENST',len(L),'terpeta',len(n),'simbol unik',len(set(n.values())),'inti ada',sum(g in set(n.values()) for g in I),'| ENSG inti ada',sum(g in A for g in I),'dari',len(I));print('hilang ENSG',[g for g in I if g not in A])
