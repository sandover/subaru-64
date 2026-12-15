import json,numpy as np
from pathlib import Path
rows=json.loads(Path('paired.json').read_text())
bands=np.array([r['band'] for r in rows])
a,b=[np.array([r[name] for r in rows]) for name in ('own','other')]
m=np.median(a[:,1:],axis=1)[:,None]
s=1.4826*np.median(abs(a[:,1:]-m),axis=1)[:,None]
def score(x):return ((x-m)/s).clip(-5,5)
def summary(x):
    return [round(float(x[0]),3),int(sum(x[1:]>=x[0])),len(x)-1]
def combine(x):
    return (x[bands=='r'].mean(0)+x[bands!='r'].mean(0))/2
for f in ['g','i','gi','r']:
    keep=np.isin(bands,list(f))
    print(f,'own, opposite, difference',*[summary(x[keep].mean(0)) for x in (score(a),score(b),score(a)-score(b))])
obs=combine(score(a)-score(b))
print('joint',summary(obs))
for mag in [24,24.8,25,25.4]:
    inj=combine(score(a+10**(.4*(25-mag)))-score(b))
    print(mag,'ideal flux added in measurement space',np.round(np.quantile(inj[1:],[.1,.5,.9]),3),'above max',sum(inj[1:]>obs[1:].max()))

assert summary(obs)[1:] == [2,432]
