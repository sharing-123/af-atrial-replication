from lib import *
import json
S,PH=cohorts(norm=False,qc=0);o={}
for n,(X,y) in S.items():
    q=mutu(X);d=X.values[:,y].mean(1)-X.values[:,~y].mean(1)
    o[n]=dict(median_AF=float(X.loc[:,y].median().mean()),median_SR=float(X.loc[:,~y].median().mean()),pct_naik_mentah=float((d>0).mean()),dibuang={X.columns[i]:[PH[n].title.iloc[i],round(float(q[i]),3)] for i in np.where(q<.9)[0]},min_rho_lolos=float(q[q>=.9].min()))
S,PH=cohorts()
for n,(X,y) in S.items(): d=X.values[:,y].mean(1)-X.values[:,~y].mean(1);o[n].update(AF=int(y.sum()),SR=int((~y).sum()),pct_naik_norm=float((d>0).mean()))
json.dump(o,open(H+'mutu.json','w'),indent=1);print(json.dumps(o,indent=0))
