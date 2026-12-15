"""Simulate isolated sources on the DECam offset tracks, keeping the actual backgrounds."""
from pathlib import Path
import numpy as np
import json
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from scipy.ndimage import gaussian_filter,map_coordinates
import warnings
warnings.simplefilter('ignore',FITSFixedWarning)
def response(sigma,xy):
    axis=np.arange(-40,41)
    def sample(dx,dy):
        psf=np.exp(-.5*((axis[:,None]-dy)**2+(axis[None,:]-dx)**2)/sigma**2)
        psf/=psf.sum()
        img=gaussian_filter(psf,sigma)-gaussian_filter(psf,4*sigma)
        return map_coordinates(img,[[40+dy],[40+dx]],order=1)[0]
    phase=np.linspace(0,1,7)
    table=np.array([[sample(dx,dy) for dx in phase] for dy in phase])
    return map_coordinates(table,(xy[:,::-1]%1).T*6,order=1)/table[0,0]
def simulate(name):
    saved=np.load(name+'.npz')
    rows=[s.split() for s in Path(name+'.txt').read_text().splitlines() if len(s.split()[0])==6 and s.split()[0].isdigit()]
    assert len(rows)==len(saved['sky'])
    amps=[]
    for (num,band,sha,score,zp,noise),pos in zip(rows,saved['sky']):
        f=next(p for p in Path('.').glob(num+'-*.fits.fz'))
        with fits.open(f) as h:
            w=WCS(h[1].header,naxis=2)
            xy=w.all_world2pix(pos+saved['grid']/[3600*np.cos(np.deg2rad(pos[1])),3600],0)
            amp=response(h[1].header['FWHM']/2.35482,xy)
            amps.append(amp*10**(.4*(float(zp)-25))/float(noise))
    a=saved['scores'][:,0,:]
    valid=np.isfinite(saved['scores']).all((0,1))
    valid[0]=False
    obs=a.mean(0)
    print(name,'nominal',obs[0],'max offset',obs[valid].max())
    for magnitude in [24.8,25,25.4]:
        v=np.clip(a+np.array(amps)*10**(.4*(25-magnitude)),-5,5).mean(0)[valid]
        print(magnitude,'quantiles',np.quantile(v,[.1,.5,.9]),'above best control',sum(v>obs[valid].max()),len(v))
for name in ['august','early']:
    if Path(name+'.txt').exists():simulate(name)
