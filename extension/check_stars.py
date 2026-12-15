"""Test local alignment on fainter stars. Some may also enter the final solution."""
import numpy as np,json
from astropy.io import fits
from pathlib import Path
from scipy.ndimage import gaussian_filter
cat=np.loadtxt('stars.csv',delimiter=',',skiprows=1)
x,y=((cat[:,:2]-[352.4967,.6867])*[3599.74,3600]).T
for key,s in json.loads(Path('solution.json').read_text()).items():
    xy=np.c_[x,y,x*x,x*y,y*y,np.ones(len(x))]@np.array(s['matrix'])
    with fits.open(key+'.fits') as h:
        im=h[s['chip']].data.astype(float)
    near=np.linalg.norm(xy-s['positions'][1],axis=1)<800
    delta=[]
    for xx,yy in xy[near&(cat[:,2]>19)&(cat[:,2]<20.5)]:
        if not (65<xx<2070 and 20<yy<4050):continue
        u,v=round(xx),round(yy)
        a=im[v-10:v+11,u-10:u+11].copy()
        a-=np.median(a)
        sc=1.4826*np.median(abs(a))
        sm=gaussian_filter(a,1.7)
        if sm.max()<sc*2:continue
        j,i=np.unravel_index(sm.argmax(),sm.shape)
        delta.append([i+u-10-xx,j+v-10-yy])
    dr=np.linalg.norm(delta,axis=1)*.2375
    print(key,len(dr),'peaks',sum(dr<.5),'within 0.5 arcsec, median',np.median(dr))
