# Pembaca cepat: hanya mengubah format GSE282504 xlsx -> tsv.gz, tanpa skor.
import zipfile,re,html,gzip
z=zipfile.ZipFile('ekst/GSE282504/GSE282504_processed_data.xlsx');ss=[html.unescape(''.join(re.findall(r'<t[^>]*>([^<]*)</t>',x))) for x in re.findall(r'<si>(.*?)</si>',z.read('xl/sharedStrings.xml').decode('utf8'),re.S)]
t=z.read('xl/worksheets/sheet1.xml').decode('utf8');n=0
def kol(r):
    k=0
    for c in r: k=k*26+ord(c)-64
    return k-1
with gzip.open('ekst/GSE282504/GSE282504.tsv.gz','wt',encoding='utf8',compresslevel=3) as f:
    for row in re.finditer(r'<row [^>]*?>(.*?)</row>',t,re.S):
        d={}
        for m in re.finditer(r'<c r="([A-Z]+)\d+"([^>]*?)(?:/>|>(.*?)</c>)',row.group(1),re.S):
            v=re.search(r'<v>([^<]*)</v>',m.group(3) or '');v=v.group(1) if v else ''
            d[kol(m.group(1))]=ss[int(v)] if 't="s"' in m.group(2) and v else v
        a=[d.get(i,'').replace('\t',' ').replace('\n',' ') for i in range(max(d)+1)] if d else [];f.write('\t'.join(a)+'\n');n+=1
        if n<4: print(len(a),[(i,x[:30]) for i,x in enumerate(a)])
print('baris',n)
