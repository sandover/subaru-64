from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates

def injected(frame,positions):
    _,image,apply,wcs,zp,cal=frame
    sigma=cal['seeing_arcsec']/(2.355*.214)
    xy=apply(wcs.all_world2pix(positions,0))
    axis=np.arange(-55,56)
    def response(dx,dy):
        psf=np.exp(-.5*((axis[None,:]-dx)**2+(axis[:,None]-dy)**2)/sigma**2)
        psf/=psf.sum()
        filtered=gaussian_filter(psf,sigma)-gaussian_filter(psf,4*sigma)
        return map_coordinates(filtered,[[55+dy],[55+dx]],order=1)[0]
    # Tabulate pixel-phase response to a magnitude 25 source.
    phases=np.linspace(0,1,9)
    table=np.array([[response(x,y) for x in phases] for y in phases])
    return map_coordinates(table,(xy[:,::-1]%1).T*8,order=1)/table[0,0]
from pathlib import Path
import sys,json,warnings,hashlib
import numpy as np
pub=Path('..')
sys.path.insert(0,str(pub.resolve()))
import contextlib
with contextlib.chdir(pub):
    import omega as o
warnings.simplefilter('ignore',o.FITSFixedWarning)
meta=json.loads((pub/'other/omega.json').read_text())
prior=json.loads((pub/'other/sequences.json').read_text())
rows=[r for r in meta['datasets'] if r['filter_path'][0] in 'gri']
xy=np.array([prior[r['dp_id']]['forecast_deg'] for r in rows])
band=np.array([r['filter_path'][0] for r in rows])
axis=np.arange(-90,91,2.5)
grid=np.array([(x,y) for x in axis for y in axis if np.hypot(x,y)>=5])
offset=np.vstack([[0,0],grid])
results=[]
for k,r in enumerate(rows):
    key=r['dp_id']
    path=Path('.')/(key+'-ccd92.fits.fz')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==prior[key]['sha256']
    frame=o.calibrate(path,pub/'other/stars.csv',meta)
    opposite=xy[(band=='r')!=(band[k]=='r')].mean(0)
    idx=np.flatnonzero(band==band[k])
    rev=idx[::-1][list(idx).index(k)]
    coords=[o.move(pos,offset) for pos in [xy[k],opposite,xy[idx].mean(0),xy[rev]]]
    results.append([o.observe(frame,c) for c in coords]+[injected(frame,coords[0])])
np.savez_compressed('wide.npz',band=band,offset=offset,results=results,xy=xy)
