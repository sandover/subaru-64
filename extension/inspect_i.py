from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
import numpy as np,warnings
warnings.simplefilter('ignore',FITSFixedWarning)
d=np.load('august.npz')
s=d['scores'][9:12]
for label,v in zip(['moving','fixed','reverse'],s.mean(0)):
    print(label,v[0],sum(v[1:]>=v[0]))
for k in [9,10,11]:
    n=565672+k
    p=next(p for p in Path('.').glob(f'{n}-*.fits.fz'))
    with fits.open(p) as h:
        im=h[1].data
        sig=h[1].header['FWHM']/2.355
        pos=d['sky'][k]
        xy=WCS(h[1].header,naxis=2).all_world2pix(pos+d['grid']/[3600*np.cos(np.deg2rad(pos[1])),3600],0)
        vals=[]
        for x,y in xy:
            u,v=round(x),round(y)
            patch=im[v-12:v+13,u-12:u+13].astype(float)
            dy,dx=np.mgrid[-12:13,-12:13]
            rad=np.hypot(dx+u-x,dy+v-y)
            bg=patch[rad>=8]
            b=np.median(bg)
            sd=1.4826*np.median(abs(bg-b))
            z=(patch-b)/sd
            model=np.exp(-.5*(rad/sig)**2)
            inner=rad<2.5*sig
            amp=(model*z).sum()/(model**2).sum()
            residual=z-model*amp
            vals.append([np.max(z[inner]),np.max(abs(residual[inner])),amp,np.sum(z[rad<1.5*sig]),np.sum(np.clip(z[rad<1.5*sig],-3,3))])
        m=np.array(vals)
        print(n,'pixel peak, largest residual, fit height, sum, clipped sum',m[0],(m[1:]>=m[0]).sum(0))
