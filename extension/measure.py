import json,numpy as np
import sys
alternate = "--alternate" in sys.argv
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import gaussian_filter,map_coordinates
def design(p):
    x,y=((p-[352.4967,.6867])*[3599.74,3600]).T
    return np.c_[x,y,x*x,x*y,y*y,np.ones(len(x))]
def mad(a):return 1.4826*np.median(abs(a-np.median(a)))
cat=np.loadtxt('stars.csv',delimiter=',',skiprows=1)
sol=json.loads(Path('solution.json').read_text())
rows=json.loads(Path('alternate.json' if alternate else 'wfi.json').read_text())
path=np.array([r['start_mid_end_deg'] for r in rows])
axis=np.arange(-20,21,2.5)
grid=np.array([(0,0)]+[(x,y) for x in axis for y in axis if np.hypot(x,y)>=5])
store=[]
for i,r in enumerate(rows):
    key=r['dp_id']
    h=sol[key]
    m=np.array(h['matrix'])
    with fits.open(key+'.fits') as f: im=f[h['chip']].data.astype(float)
    stars=design(cat[:,:2])@m
    widths=[]
    mags=[]
    for (x,y),g in zip(stars,cat[:,2]):
        if not (80<x<2060 and 40<y<4050 and 15<g<19.5):continue
        u,v=round(x),round(y)
        box=im[v-10:v+11,u-10:u+11]
        yy,xx=np.mgrid[-10:11,-10:11]
        rad=(xx+u-x)**2+(yy+v-y)**2
        sub=box-np.median(box[rad>64])
        if sub.max()>40000 or sub.max()<120 or rad.ravel()[sub.argmax()]>5:continue
        keep=rad<36
        sig=np.sum(sub[keep]*rad[keep])/(2*sub[keep].sum())
        if 1<sig<10:
            widths.append(sig**.5)
            mags.append(g+2.5*np.log10(sub[keep].sum()))
    sigma=np.median(widths)
    print(key,'stars',len(widths),'FWHM arcsec',round(sigma*2.355*.2375,3),'g proxy ZP',np.median(mags),mad(np.array(mags)))
    # Gaussian stellar profile convolved with the predicted trail.
    yy,xx=np.mgrid[-12:13,-12:13]
    def profile(dx,dy):
        p=np.exp(-((xx-dx)**2+(yy-dy)**2)/(2*sigma**2))
        return p/p.sum()
    def flux(track):
        pp=design(track)@m
        shift=pp[2]-pp[0]
        centers=design(track[1]+grid/[3599.74,3600])@m
        vals=[]; recovery=[]
        for x,y in centers:
            u,v=round(x),round(y)
            z=im[v-12:v+13,u-12:u+13]
            assert z.shape==(25,25)
            psf=np.mean([profile(x-u+t*shift[0],y-v+t*shift[1]) for t in np.linspace(-.5,.5,9)],0)
            w=psf-psf.mean()
            w/=np.sum(w*psf)
            vals.append((w*z).sum())
            recovery.append((w*(z+psf*10**(.4*(np.median(mags)-25)))).sum())
        return np.array(vals),np.array(recovery)
    a,inj=flux(path[i])
    b=flux(np.tile(path[:2,1].mean(0),(3,1)))[0] if i<2 else a
    c=flux(path[1-i,::-1])[0] if i<2 else a
    noise=mad(a[1:])
    obs=(np.array([a,b,c,inj])-np.median(a[1:]))/noise
    print('raw flux, median, scatter',a[0],np.median(a[1:]),noise,'5x g proxy',np.median(mags)-2.5*np.log10(5*noise))
    print('moving, fixed, reverse, injected',obs[:,0],sum(a[1:]>=a[0]),len(a)-1)
    store.append(obs)
v=np.array(store)
for group in [v[:2],v]:
    for name,x in zip(['moving','fixed','reverse','injected'],group.clip(-5,5).mean(0)):
        print(len(group),name,round(x[0],3),sum(x[1:]>=x[0]),len(x)-1)
np.savez_compressed('alternate.npz' if alternate else 'wfi-samples.npz',values=v,grid=grid)
