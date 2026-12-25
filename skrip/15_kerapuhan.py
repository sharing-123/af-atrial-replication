# Hartung-Knapp dan leave-one-out untuk gabungan post hoc; menulis hasil/kerapuhan.json
import json,numpy as np
from scipy import stats
E=json.load(open('hasil/eksternal.json'));T=json.load(open('hasil/eksternal_tambahan.json'));L={k:E[k] for k in list(E)[:4]};L['GSE282504 (kiri)']=T['GSE282504 (kiri)']
def dl(g,v):
    w=1/v;m=(w*g).sum()/w.sum();k=len(g);t=max(0,((w*(g-m)**2).sum()-(k-1))/(w.sum()-(w**2).sum()/w.sum()));u=1/(v+t);m=(u*g).sum()/u.sum();s=u.sum()**-.5
    h=np.sqrt((u*(g-m)**2).sum()/(k-1)/u.sum());c=stats.t.ppf(.975,k-1);return dict(g=m,lo=m-1.96*s,hi=m+1.96*s,hk_lo=m-c*h,hk_hi=m+c*h,hk_p=2*stats.t.sf(abs(m/h),k-1))
f=lambda K:dl(np.array([L[k]['g'] for k in K]),np.array([L[k]['v'] for k in K]))
O={'lima':f(list(L)),'utama4':f(list(L)[:4]),**{'tanpa '+x:f([k for k in L if k!=x]) for x in L}};json.dump(O,open('hasil/kerapuhan.json','w'),indent=1)
for k,v in O.items(): print(k,{a:round(b,3) for a,b in v.items()})
