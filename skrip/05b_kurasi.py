# keputusan kurasi manual (dibaca satu per satu dari judul+abstrak). KEEP = hanya gen ini; BUANG = artikel dikeluarkan + alasan
from lib import *
import json
T=pd.read_csv('literatur/kandidat.csv',dtype=str).fillna('')
KEEP={'PPR1347870':'GGPS1 ZDHHC4 ZDHHC5 ZDHHC20 AKT1','42021365':'ANGPTL2 LTBP2','40977740':'S100A8 S100A9','39742001':'APLP1 CREB1 CREBBP PRMT1 IRAK1 PLXND1','40102753':'TMEM45A ITGB2 NFKBIA','42254027':'CDKN2D FYTTD1 LRR1 POPDC3',
'41357167':'BAX CTNNB1 DPYSL2 EPHX1 GLUL GNB2 MIF MYC TLR4','38505024':'CXCL16 HLA-DPB1','37620966':'SLC31A1 LIAS','38656659':'GLUL NCF2 S100A12 SRGN','40855347':'ALOX15 SNX5 CA9 PROK2','39845021':'YBX1 CDC5L MAPK14 RAB5A',
'PPR857804':'HSPB1 ALOX15 ETV4 ACO1 CHAC1 FH PARP15 IFNG ACSL1 FABP4 IL1B','38178669':'TNF CASP8','38025532':'STAT2 PSMB9 TNFSF13B','36671813':'MNDA CYBB CD86 FCGR2C NCF2 LCP2 TLR8 HLA-DRA LCP1 PTPN22','33706714':'BECN1 GAPDH ATG7 MAPK3 BCL2L1 MYC',
'36226239':'NPC2 ODC1 SNAP29 LAPTM5 ST8SIA5 FCGR3B','41490034':'CMKLR1','42835149':'ANGPTL2 CP','31894294':'ACAT1 CRADD GIN1 FTX XIST','34453039':'CXCL12 CXCR4','40223983':'SPEG','36952494':'EIF4E3 ZNF595 ZNF700 MATR3 ACKR4 ANXA3 RNF166','33015181':'ELOVL2 CCR2 WEE1',
'34474184':'SPP1','34350834':'FBXW7 EGFR CXCR2 ROCK1 UBE2D1','37169841':'TRAF6','33834070':'RHOA CCR2 CASP8 SYNPO2L','41536676':'MYLK IGFBP2','36398072':'TGFBI CXCL12 C3 FN1 COL1A2 ACTB VCAM1 MMP2','42363518':'TNNI1','41262879':'BCL6 DUSP3 IL6R','35607269':'CXCR4 TYROBP SNAI2 S100A4 IGFBP3 CSNK2A1 CHGB VCAN APOE C1QC THBS2',
'40688308':'BGN COL1A1 COL1A2 COL3A1 FMOD THBS2 TIMP1','42499091':'ATP6AP1 PKM SPTBN1','42185861':'ANXA4','42444907':'S100A8 S100A9 IGFBP2','42784636':'NPPA ACE POMC'}
B={**{k:'preprint dari artikel yang sudah masuk' for k in 'PPR236799 PPR185831 PPR437254 PPR420490 PPR691779 PPR253425'.split()},
**{k:'mekanistik/eksperimental, gen bukan temuan analisis dataset' for k in '39160527 41849072 43121009 43027327 41159262 42592859 42747659 43170331 40010738 35677105 36468256 37580750 38790263 36513971 34938350 42755675 41461312 42000000 40788381 36979891'.split()},
**{k:'tanpa klaim gen AF pada jaringan (genetika/tinjauan/penanda sel)' for k in 'PPR1290147 40843175 37304952 40130991 42724651 39257896 34249084 35154514 35410298 34540918'.split()}}
ad={'CP','GIN1','ACE'};A=set(annot('GPL570').values)
rows=[]
for r in T.itertuples():
    if r.id in B: rows.append((r.id,r.tahun,r.doi,r.judul,r.dataset,r.teks_penuh,'',B[r.id]));continue
    g=(KEEP.get(r.id) or r.gen).split()
    st='' if 1<=len(g)<=20 else ('tanpa gen di judul/abstrak' if not g else '>20 gen')
    rows.append((r.id,r.tahun,r.doi,r.judul,r.dataset,r.teks_penuh,' '.join(g) if not st else '',st))
C=pd.DataFrame(rows,columns='id tahun doi judul dataset teks_penuh gen dikeluarkan'.split());C.to_csv('hasil/kurasi_literatur.csv',index=False)
i=C[C.gen!=''];print('artikel',len(C),'masuk',len(i),'alasan',C.dikeluarkan.value_counts().to_dict(),'gen unik',len(set(' '.join(i.gen).split())),'tahun',i.tahun.min(),i.tahun.max());print(i.dataset.value_counts().to_string())
