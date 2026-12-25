# peta Ensembl -> simbol lewat mygene.info; hasil tiap potongan disimpan sehingga bisa dilanjutkan
import json,gzip,os,subprocess
from concurrent.futures import ThreadPoolExecutor
ids=[l.split(',')[0].strip('"') for l in gzip.open('ekst/GSE269882_countdata_all.csv.gz','rt')][1:];os.makedirs('ekst/peta',exist_ok=True)
def q(i):
    f=f'ekst/peta/{i}.json'
    for _ in range(6):
        if os.path.exists(f):
            try: return json.load(open(f,encoding='utf-8'))
            except Exception: os.remove(f)
        open(f'ekst/peta/{i}.q','w').write('scopes=ensembl.gene&fields=symbol&species=human&q='+','.join(ids[i:i+400]))
        subprocess.run(['curl','-s','-f','--compressed','-m','60','-d',f'@ekst/peta/{i}.q','-o',f,'https://mygene.info/v3/query'])
    raise SystemExit(f'gagal {i}')
with ThreadPoolExecutor(6) as ex: R=[x for r in ex.map(q,range(0,len(ids),400)) for x in r]
m={x['query']:x['symbol'] for x in R if 'symbol' in x};json.dump(m,open('ekst/ensembl_symbol.json','w'));print('id',len(ids),'terpetakan',len(m))
