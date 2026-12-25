# Probe coordinates of HG-U133 Plus 2.0 from Bioconductor -> ekst/probe/probe.csv.gz
import io,os,tarfile,urllib.request,warnings;warnings.filterwarnings('ignore')
import rdata
u='https://bioconductor.org/packages/release/data/annotation/src/contrib/hgu133plus2probe_2.18.0.tar.gz'
t=tarfile.open(fileobj=io.BytesIO(urllib.request.urlopen(u,timeout=60).read()));os.makedirs('ekst/probe',exist_ok=True)
open('ekst/probe/p.rda','wb').write(t.extractfile('hgu133plus2probe/data/hgu133plus2probe.rda').read())
x=rdata.read_rda('ekst/probe/p.rda')['hgu133plus2probe'];x.iloc[:,[1,2,3]].to_csv('ekst/probe/probe.csv.gz',index=False);print(x.shape)
