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
axis=np.arange(-25,26,2.5)
grid=np.array([(x,y) for x in axis for y in axis if np.hypot(x,y)>=5])
offset=np.vstack([[0,0],grid])
results=[]
for k,r in enumerate(rows):
    key=r['dp_id']
    path=Path('.')/(key+'-ccd92.fits.fz')
    assert hashlib.sha256(path.read_bytes()).hexdigest()==prior[key]['sha256']
    frame=o.calibrate(path,pub/'other/stars.csv',meta)
    opposite=xy[(band=='r')!=(band[k]=='r')].mean(0)
    a,b=[o.observe(frame,o.move(pos,offset)) for pos in [xy[k],opposite]]
    np.testing.assert_allclose(a[0],prior[key]['moving'][0],atol=.001)
    results.append(dict(id=key,band=band[k],own=a.tolist(),other=b.tolist(),seeing=frame[-1]['seeing_arcsec']))
Path('paired.json').write_text(json.dumps(results,allow_nan=False))
