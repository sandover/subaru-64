import numpy as np
d=np.load('wide.npz')
band=d['band']
a,b,f,r,inj=d['results'].transpose(1,0,2)
offset=d['offset']
ok=np.isfinite(d['results']).all((0,1))
outer=ok&(np.max(abs(offset),axis=1)>25)
near=ok&~outer
near[0]=False
m=np.median(a[:,near],axis=1)[:,None]
s=1.4826*np.median(abs(a[:,near]-m),axis=1)[:,None]
def score(x):return ((x-m)/s).clip(-5,5)
def summary(k,x):
    print(k,round(x[0],3),*[f'{sum(x[g]>=x[0])}/{sum(g)}' for g in (near,outer)])
def combine(x,mask=band!='u'):
    return (x[mask&(band=='r')].mean(0)+x[mask&(band!='r')].mean(0))/2
v=score(a)-score(b)
print('motion arcseconds',np.linalg.norm(d['xy'][0]-d['xy'][-1])*3600)
for name,y in [('paired',v),('own',score(a)),('fixed',score(f)),('reverse',score(r)),('own-fixed',score(a)-score(f)),('own-reverse',score(a)-score(r))]:
    summary(name,combine(y))
for k in ['g','i','r']:
    summary(k,v[band==k].mean(0))
for i in range(2):
    summary('split'+str(i),combine(v,np.arange(len(band))%5%2==i))
for i in range(len(band)):
    summary('drop'+str(i),combine(v,np.arange(len(band))!=i))
for mag in [24.8,25,25.4]:
    y=combine(score(a+inj*10**(.4*(25-mag)))-score(b))
    print('injected',mag,np.quantile(y[outer],[.1,.5,.9]),np.mean(y[outer]>=combine(v)[0]))

for track, count in [(combine(v),66),(combine(v,np.arange(15)%5%2==0),30),
                     (combine(v,np.arange(15)%5%2==1),1135),
                     (combine(score(a)-score(f)),495)]:
    assert sum(outer)==4888
    assert sum(track[outer] >= track[0]) == count
