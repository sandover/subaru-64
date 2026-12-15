from pathlib import Path
from astropy.io import fits
import numpy as np,json,itertools
from scipy.ndimage import gaussian_filter,maximum_filter
from scipy.spatial import cKDTree
cat=np.loadtxt('stars.csv',skiprows=1,delimiter=',')
origin=np.array([352.4967,.6867])
def uv(p):return (p-origin)*[3599.74,3600]
ref=uv(cat[:,:2])
use=(cat[:,2]>12)&(cat[:,2]<19)
bright=ref[use]
def tris(p):
    j=cKDTree(p).query(p,k=8)[1]
    t=np.unique(np.sort(np.vstack([j[:,[0,x,y]] for x,y in itertools.combinations(range(1,8),2)]),axis=1),axis=0)
    d=np.linalg.norm(p[t[:,[1,2,0]]]-p[t[:,[2,0,1]]],axis=2)
    return np.take_along_axis(t,d.argsort(1),1),np.sort(d,axis=1)
t,d=tris(bright)
tree=cKDTree(d)
def design(p):
    x,y=p.T
    return np.c_[x,y,x*x,x*y,y*y,np.ones(len(x))]
def solve(image,target):
    from scipy.ndimage import median_filter
    im=gaussian_filter(median_filter(image,size=3).astype("f"),1.9)
    im-=gaussian_filter(im,6)
    y,x=np.where((im==maximum_filter(im,11))&(im>35))
    keep=(x>65)&(x<2075)&(y>35)&(y<4070)
    x,y=x[keep],y[keep]
    i=im[y,x].argsort()[::-1][:300]
    pix=np.c_[x[i],y[i]].astype(float)
    for i,(x,y) in enumerate(pix.astype(int)):
        box=image[y-6:y+7,x-6:x+7].astype(float)
        box=(box-np.median(box)).clip(0)
        if box.sum():pix[i]+=np.array([box.sum(0),box.sum(1)])@np.arange(-6,7)/box.sum()
    ti,di=tris(pix)
    dist,j=tree.query(di*.238)
    ids=np.where(dist<1.2)[0]
    if len(ids)<2:return
    best=0
    pt=cKDTree(bright)
    for a,b in zip(pix[ti[ids]],bright[t[j[ids]]]):
        pp=a-a.mean(0)
        u,_,v=np.linalg.svd(pp.T@(b-b.mean(0)))
        mat=u@v*.238
        if np.linalg.norm(pp@mat-(b-b.mean(0)))>1.8:continue
        pred=(pix-a.mean(0))@mat+b.mean(0)
        dd,ii=pt.query(pred,distance_upper_bound=2)
        n=sum(dd<2)
        if n>best:
            best=n
            hit=dd<2
            m=np.linalg.lstsq(np.c_[bright[ii[hit]],np.ones(n)],pix[hit],rcond=None)[0]
            if best>45:break
    if best<14:return
    for tol in (10,5,3,2):
        guess=np.c_[ref,np.ones(len(ref))]@m if m.shape[0]==3 else design(ref)@m
        e,ix=cKDTree(pix).query(guess)
        k=e<tol
        if len(set(ix[k]))<20:return
        m=np.linalg.lstsq(design(ref[k]),pix[ix[k]],rcond=None)[0]
    if abs(abs(np.linalg.det(m[:2]))-17.65)>1:return
    pred=design(target)@m
    return dict(n=int(k.sum()),median_arcsec=float(np.median(e[k])*.238),positions=pred.tolist(),matrix=m.tolist())
out={}
for r in json.loads(Path('wfi.json').read_text()):
    key=r['dp_id']
    if not Path(key+'.fits').exists():continue
    with fits.open(key+'.fits') as h:
        for i in [7,6]:
            s=solve(h[i].data,uv(r['start_mid_end_deg']))
            print(key,i,(s['n'],s['median_arcsec'],s['positions'][1]) if s else '-',flush=True)
            if s:
                x,y=s['positions'][1]
                if 60<x<2085 and 10<y<4085:
                    out[key]=dict(chip=i,**s)
                    break
    Path('solution.json').write_text(json.dumps(out,indent=2))
