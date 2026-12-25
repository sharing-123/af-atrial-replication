# tar GEO -> hasil/cel_tajuk.csv + ekst/cel/<gse>.npy (log2 intensitas, 1164x1164 per array)
import tarfile,gzip,struct,sys,re,hashlib,numpy as np,pandas as pd
def calvin(b):
    p=[0]
    def i(f):
        v=struct.unpack_from('>'+f,b,p[0]);p[0]+=struct.calcsize('>'+f);return v[0]
    def s():
        n=i('i');v=b[p[0]:p[0]+n];p[0]+=n;return v
    def w():
        n=i('i');v=b[p[0]:p[0]+2*n].decode('utf-16-be','ignore');p[0]+=2*n;return v
    def hdr():
        d=dict(tipe=s().decode(),id=s().decode('latin1'),tgl=w(),lok=w());
        for _ in range(i('i')):
            k=w();v=s();t=w();d[k]=v.decode('utf-16-be','ignore').strip('\0') if 'plain' in t else v.rstrip(b'\0').decode('latin1') if 'ascii' in t else v[:4].hex()
        d['induk']=[hdr() for _ in range(i('i'))];return d
    i('B');i('B');i('i');g=i('I');H=hdr();p[0]=g;i('I');ds=i('I');i('i');w();p[0]=ds;fe=i('I');i('I');w()
    for _ in range(i('i')): w();s();w()
    c=i('I')
    for _ in range(c): w();i('b');i('i')
    n=i('I');return H,np.frombuffer(b,'>f4',n,fe)
def v4(b):
    _,ver,c,r,n,L=struct.unpack_from('<6i',b,0);h=b[24:24+L].decode('latin1');p=24+L
    for _ in range(2): k=struct.unpack_from('<i',b,p)[0];p+=4+k
    p+=4*4;a=np.frombuffer(b,np.dtype([('m','<f4'),('s','<f4'),('n','<i2')]),n,p);return h,a['m']
def teks(b):
    t=b.decode('latin1');h=t[:t.index('[INTENSITY]')];q=t[t.index('CellHeader'):];q=q[q.index('\n'):q.index('[MASKS]')] if '[MASKS]' in q else q[q.index('\n'):]
    a=np.array(q.split(),float).reshape(-1,5);o=np.zeros(1164*1164);o[(a[:,1]*1164+a[:,0]).astype(int)]=a[:,2];return h,o
g=sys.argv[1];T=tarfile.open(f'ekst/cel/{g}/raw.tar');R=[];V=[]
for m in T:
    if not re.search(r'\.cel(\.gz)?$',m.name,re.I): continue
    b=T.extractfile(m).read();b=gzip.decompress(b) if m.name.lower().endswith('gz') else b
    f='calvin' if b[0]==59 else 'v4' if struct.unpack_from('<i',b,0)[0]==64 else 'teks';h,x=dict(calvin=calvin,v4=v4,teks=teks)[f](b);h=str(h);assert len(x)==1164**2,(m.name,len(x))
    d=re.search(r'\d\d/\d\d/\d\d \d\d:\d\d:\d\d|\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d',h);dat=re.search(r"([^\s\[\]\\']+?):CLS",h)
    R.append(dict(seri=g,gsm=m.name.split('_')[0].split('.')[0],berkas=m.name,format=f,pindai=d.group() if d else '',dat=dat.group(1) if dat else '',md5=hashlib.md5(np.asarray(x,'<f4').tobytes()).hexdigest()));V.append(np.log2(np.maximum(np.asarray(x,float),1)).astype('f4'))
    if len(R)==1: print(h[:900])
np.save(f'ekst/cel/{g}.npy',np.array(V));D=pd.DataFrame(R);D.to_csv(f'hasil/cel_tajuk_{g}.csv',index=False);print(D[['gsm','berkas','format','pindai','dat']].to_string())
