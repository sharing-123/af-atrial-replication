# Download every public input file (about 90 MB; add --cel for the 331 MB of raw CEL archives)
import os,sys,urllib.request
from concurrent.futures import ThreadPoolExecutor
G='https://ftp.ncbi.nlm.nih.gov/geo/';s=lambda g:f'{G}series/{g[:-3]}nnn/{g}/';D=os.environ.get('AF_DATA','data').rstrip('/')+'/'
F={D+f'{g}.txt.gz':s(g)+f'matrix/{g}_series_matrix.txt.gz' for g in('GSE41177','GSE79768','GSE115574','GSE14975')}
F[D+'GSE2240-GPL96.txt.gz']=s('GSE2240')+'matrix/GSE2240-GPL96_series_matrix.txt.gz'
F.update({D+f'{p}.annot.gz':f'{G}platforms/{d}/{p}/annot/{p}.annot.gz' for p,d in(('GPL570','GPLnnn'),('GPL96','GPLnnn'))})
F.update({'ekst/'+f:s(f.split('_')[0])+'suppl/'+f for f in('GSE128188_CountsV2_EdgeR.txt.gz','GSE138252_human_merged_genebody_exp.txt.gz','GSE269882_countdata_all.csv.gz')})
F.update({'ekst/'+f.split('_')[0]+'/'+f:s(f.split('_')[0])+'suppl/'+f for f in('GSE282504_processed_data.xlsx','GSE219054_Homo_counts_allsamples.txt.gz','GSE219054_Human_counts_allsamples.txt.gz')})
if '--cel' in sys.argv: F.update({f'ekst/cel/{g}/raw.tar':s(g)+f'suppl/{g}_RAW.tar' for g in('GSE41177','GSE79768')})
def get(kv):
    f,u=kv
    if os.path.exists(f): return f+' (exists)'
    os.makedirs(os.path.dirname(f) or '.',exist_ok=True)
    for k in range(4):
        try:
            with urllib.request.urlopen(u,timeout=60) as r,open(f+'.part','wb') as o:
                while b:=r.read(1<<20): o.write(b)
            os.replace(f+'.part',f);return f
        except Exception as e: er=e
    raise RuntimeError(f'{u}: {er}')
with ThreadPoolExecutor(4) as p:
    for x in p.map(get,F.items()): print(x,flush=True)
