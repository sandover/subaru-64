from pathlib import Path
import numpy as np,sys,warnings,json
from astropy.wcs import FITSFixedWarning
warnings.simplefilter('ignore',FITSFixedWarning)
sys.path.insert(0,str(Path('..').resolve()))
from flux import Detector,scatter
rows=sorted((r for r in json.loads(Path('approximate.json').read_text()) if r['utc_start'].startswith('2013-08')),key=lambda r:r['expnum'])
sky=np.array([r['forecast_deg'] for r in rows])
axis=np.arange(-25,26,2.5)
grid=np.array([(0,0)]+[(x,y) for x in axis for y in axis if np.hypot(x,y)>=5])
samples=[]
for k,r in enumerate(rows):
    p=Path(str(r['expnum'])+'-N2.fits.fz')
    assert p.exists(),p
    obj=Detector(p)
    def value(pos):
        xy=obj.wcs.all_world2pix(pos+grid/[3600*np.cos(np.deg2rad(pos[1])),3600],0)
        return obj.value(xy)
    assert r['band']==rows[(k+3)%6]['band']
    a,b,c,d=[value(pos) for pos in (sky[k],sky[:3].mean(0),sky[3:].mean(0),sky[(k+3)%6])]
    noise=scatter(a[1:])
    base=np.nanmedian(a[1:])
    scores=np.clip((np.array([a,b,c,d])-base)/noise,-5,5)
    samples.append(scores)
    print(r['expnum'],r['band'],obj.sha,round(float(scores[0,0]),3),obj.zpt,round(float(noise),3))
v=np.array(samples)
ok=np.isfinite(v).all((0,1))
assert ok[0]
ok[0]=False
print(len(v),'frames, span arcsec',np.linalg.norm(sky[0]-sky[-1])*3600)
for t,w in [('all',v),('Aug5',v[:3]),('Aug6',v[3:])]:
    if len(w):
        for label,z in zip(['moving','fixed5','fixed6','swapped'],w.mean(0)):
            print(t,label,round(float(z[0]),4),sum(z[ok]>=z[0]),'of',sum(ok))
np.savez_compressed('early.npz',scores=v,sky=sky,grid=grid)
