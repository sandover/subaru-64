import sys,json,hashlib,warnings
from pathlib import Path
import numpy as np
from astropy.wcs import FITSFixedWarning
warnings.simplefilter('ignore',FITSFixedWarning)
sys.path.insert(0,str(Path('..').resolve()))
from flux import Detector,scatter
rows=json.loads(Path('../other/decam.json').read_text())
def run(night,selected,chip):
    pairs=[]
    for row in rows:
        n=row['expnum']
        if n in selected:
            file=Path(f'{n}-{chip}.fits.fz')
            assert file.exists(), file
            if file.exists():pairs.append((row,file))
    if not pairs:return
    pairs.sort(key=lambda p:p[0]['midpoint_utc'])
    sky=np.array([r['forecast_deg'] for r,p in pairs])
    axis=np.arange(-25,26,2.5)
    grid=np.array([(0,0)]+[(x,y) for x in axis for y in axis if np.hypot(x,y)>=5])
    samples=[]
    for k,(r,p) in enumerate(pairs):
        obj=Detector(p)
        def value(pos):
            xy=obj.wcs.all_world2pix(pos+grid/[3600*np.cos(np.deg2rad(pos[1])),3600],0)
            return obj.value(xy)
        a,b,c=[value(pos) for pos in (sky[k],sky.mean(0),sky[-k-1])]
        noise=scatter(a[1:])
        base=np.nanmedian(a[1:])
        scores=np.clip((np.array([a,b,c])-base)/noise,-5,5)
        samples.append(scores)
        print(r['expnum'],r['band'],obj.sha,round(float(scores[0,0]),3),obj.zpt,round(float(noise),3))
    v=np.array(samples)
    ok=np.isfinite(v).all((0,1))
    assert ok[0]
    ok[0]=False
    print(len(v),'frames, span arcsec',np.linalg.norm(sky[0]-sky[-1])*3600)
    for t,w in [('all',v),('odd',v[::2]),('even',v[1::2])]:
        if not len(w): continue
        for label,z in zip(['moving','fixed','reversed'],w.mean(0)):
            print(t,label,round(float(z[0]),4),sum(z[ok]>=z[0]),'of',sum(ok))
    np.savez_compressed(night+'.npz',scores=v,sky=sky,grid=grid)

run("september", [577360,577361], "N7")
