"""Register OmegaCAM #92 to public stars and measure native local sensitivity."""
import sys
from pathlib import Path
import csv
import json
import warnings

from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.spatial import cKDTree

HERE = Path("other")
HDU = 16
SCALE = .214
RING_ANGLE = np.linspace(0,2*np.pi,45,endpoint=False)
NOISE_OFFSETS = np.concatenate([r*np.column_stack((np.cos(RING_ANGLE),np.sin(RING_ANGLE))) for r in (30,46,61,79,103)])


def sigma_mad(y):
    return float(1.4826*np.median(np.abs(y-np.median(y))))


def lookup(image, xy):
    return map_coordinates(image,np.asarray(xy)[...,::-1].T,order=1,mode="constant",cval=np.nan)


def star_catalog(path, band):
    # The reference extract has only r and i errors. Screen g stars by r quality.
    quality_band = "r" if band == "g" else band
    with path.open() as stream:
        rows=list(csv.DictReader(stream))
    return np.asarray([[float(row['raMean']),float(row['decMean']),float(row[f'{band}MeanPSFMag'])]
                       for row in rows if 15.5<float(row[f'{band}MeanPSFMag'])<20.2
                       and 0<float(row[f'{quality_band}MeanPSFMagErr'])<.1])


def chip_record(path):
    with fits.open(path,memmap=False) as raw:
        hdu=raw[1] if len(raw)==2 else raw["ESO_CCD_#92"]
        assert hdu.header["EXTNAME"]=="ESO_CCD_#92"
        head=hdu.header.copy()
        for name in ("MJD-OBS","DATE-OBS","EXPTIME","ARCFILE","ORIGFILE",
                     "HIERARCH ESO TEL AMBI FWHM START","HIERARCH ESO INS FILT1 NAME"):
            if name in raw[0].header:
                head[name]=raw[0].header[name]
        return head,hdu.data.astype(np.float32)


def projection(header, xy):
    return WCS(header,naxis=2).all_world2pix(xy,0)


def register(image, header, catalog, sigma):
    height,width=image.shape
    xy=projection(header,catalog[:,:2])
    inside=np.all((xy>120)&(xy<(width-120,height-120)),axis=1)
    xy,cat=xy[inside],catalog[inside]
    smooth=gaussian_filter(image,max(1.,sigma*.65))-gaussian_filter(image,12)
    peaks=(smooth==maximum_filter(smooth,size=11))&(smooth>np.median(smooth)+8*sigma_mad(smooth[::3,::3]))
    ys,xs=np.nonzero(peaks)
    point=np.column_stack((xs,ys))
    tree=cKDTree(point)
    possible=tree.query_ball_point(xy, r=95)
    delta=np.concatenate([point[idx]-loc for loc,idx in zip(xy,possible) if idx])
    model=delta[np.argmax(cKDTree(delta).query_ball_point(delta,r=2,return_length=True))]
    shift=np.r_[model,0.,0.,0.,0.]
    use=np.zeros(len(xy), dtype=bool)

    def apply(q):
        xx,yy=(q-np.array([width/2,height/2])).T/1000
        return q+np.c_[shift[0]+shift[2]*xx+shift[3]*yy,shift[1]+shift[4]*xx+shift[5]*yy]

    for limit in (4,2.6,1.8):
        sep,j=tree.query(apply(xy))
        use=sep<limit
        if use.sum()<8:
            raise ValueError(f"Only {use.sum()} stars align to {limit} pixels")
        normed=(xy[use]-[width/2,height/2])/1000
        mat=np.c_[np.ones(use.sum()),normed]
        coeff=np.linalg.lstsq(mat,point[j[use]]-xy[use],rcond=None)[0]
        shift=coeff.T.ravel()[[0,3,1,2,4,5]]
    fixed=apply(xy[use])
    position_err=np.linalg.norm(fixed-point[j[use]],axis=1)
    return apply, fixed, cat[use], position_err, shift


def psf_fwhm(data, centers, default):
    widths=[]
    for p in centers:
        x,y=np.round(p).astype(int)
        tile=data[y-10:y+11,x-10:x+11]
        yy,xx=np.mgrid[-10:11,-10:11]
        radius=np.hypot(xx,yy)
        bkg=np.median(tile[radius>8])
        core=tile[radius<=6]-bkg
        if core.max()<40 or tile.max()>=56000:
            continue
        flux=np.maximum(core,0)
        width=np.sqrt(np.sum(flux*radius[radius<=6]**2)/(2*np.sum(flux)))
        if 1.2<width<4.8:
            widths.append(width*2.355*SCALE)
    return float(np.median(widths)) if len(widths)>=8 else default


def calibrate(path, catalog_file, forecast):
    header,data=chip_record(path)
    dataset=header["ARCFILE"].replace(".fits","")
    k=next(i for i,r in enumerate(forecast["datasets"]) if r["dp_id"]==dataset)
    row=forecast["datasets"][k]
    band=row["filter_path"][0]
    catalog=star_catalog(catalog_file,band)
    wcs=WCS(header,naxis=2)
    seeing=float(header.get("HIERARCH ESO TEL AMBI FWHM START",1.15))
    apply, stars, info, separation, shift=register(data,header,catalog,seeing/(2.355*SCALE))
    seeing=psf_fwhm(data,stars[min(3,len(stars)-1):],seeing)
    sigma=seeing/(2.355*SCALE)
    smooth=gaussian_filter(data,sigma)-gaussian_filter(data,4*sigma)
    axis=np.arange(-24,25)
    psf=np.exp(-.5*(axis[:,None]**2+axis[None,:]**2)/sigma**2)
    psf/=psf.sum()
    response=(gaussian_filter(psf,sigma)-gaussian_filter(psf,4*sigma))[24,24]
    smooth/=response
    signals=lookup(smooth,stars)
    useful=(signals>0)&(info[:,2]>16)&(info[:,2]<19.7)
    zeros=info[useful,2]+2.5*np.log10(signals[useful])
    middle=np.median(zeros)
    clean=abs(zeros-middle)<=max(.15,3*sigma_mad(zeros))
    zp=float(np.median(zeros[clean]))
    corr=sigma_mad(zeros[clean])
    calibration=dict(dataset=dataset,band=band,stellar_matches=len(stars),
                     median_registration_arcsec=float(np.median(separation)*SCALE),seeing_arcsec=seeing,
                     calibration_stars=int(clean.sum()),zero_ab=zp,zero_scatter_mag=corr,
                     registration_pixels=shift.tolist())
    return k, smooth, apply, wcs, zp, calibration


def move(origin, offset):
    out=np.empty(np.broadcast_shapes(origin.shape,offset.shape))
    out[...,0]=origin[...,0]+offset[...,0]/(3600*np.cos(np.deg2rad(origin[...,1])))
    out[...,1]=origin[...,1]+offset[...,1]/3600
    return out


def observe(item, coords):
    _, image, apply, wcs, zp, _=item
    matrix=np.asarray(coords)
    xy=apply(wcs.all_world2pix(matrix.reshape(-1,2),0))
    return (lookup(image,xy)/10**(.4*(zp-25))).reshape(matrix.shape[:-1])


from verify import epoch, initial, directions
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
from astropy import units as u


def predictions(records):
    # Cerro Paranal MPC code 309.
    lon = np.deg2rad(289.59569)
    site = EarthLocation.from_geocentric(
        6378.137*.909943*np.cos(lon), 6378.137*.909943*np.sin(lon),
        -6378.137*.414336, unit=u.km)
    times = Time([r["midpoint_utc"] for r in records], scale="utc")
    obs = (get_body_barycentric("earth", times).xyz
           + site.get_gcrs(times).cartesian.xyz).to_value(u.au).T
    x, y, z = directions(initial, (times.tdb-epoch).to_value(u.day), obs).T
    return np.c_[np.rad2deg(np.arctan2(y,x)) % 360, np.rad2deg(np.arcsin(z))]


def extract(source):
    records = json.loads((HERE/"omega.json").read_text())
    selected = [r for r in records["datasets"] if "sha256" in r]
    sky = predictions(selected)
    fixed = np.broadcast_to(np.mean(sky[1:], axis=0), sky.shape)
    result = []
    offsets = np.vstack(([0,0], NOISE_OFFSETS*SCALE))
    for row, point, still in zip(selected, sky, fixed):
        files = list(source.glob(row["dp_id"]+"*fits*"))
        assert len(files) == 1, row["dp_id"]
        frame = calibrate(files[0], HERE/"stars.csv", records)
        assert frame[-1]["dataset"] == row["dp_id"]
        result.append(dict(calibration=frame[-1], forecast_deg=point.tolist(),
                           moving=observe(frame, move(point, offsets)).tolist(),
                           stationary=observe(frame, move(still, offsets)).tolist()))
    (HERE/"samples.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


def compare(data):
    flux = np.array([r["moving"] for r in data])
    base = np.median(flux[:,1:],axis=1)
    error = np.array([sigma_mad(v[1:]) for v in flux])
    weight = error**-2
    def stack(key):
        values = np.array([r[key] for r in data])
        return weight @ (values-base[:,None])/np.sqrt(weight.sum())
    moving, fixed = stack("moving"), stack("stationary")
    print(data[0]["calibration"]["band"], "frames", len(data))
    for key, v in (("moving", moving), ("fixed", fixed), ("difference", moving-fixed)):
        print(key, round(v[0],3), "controls at least as high", sum(v[1:]>=v[0]), "of", len(v)-1)


if __name__ == "__main__":
    warnings.filterwarnings("ignore", category=FITSFixedWarning)
    if len(sys.argv) == 2:
        extract(Path(sys.argv[1]))
    data = json.loads((HERE/"samples.json").read_text())
    records = json.loads((HERE/"omega.json").read_text())
    predicted = predictions([r for r in records["datasets"] if "sha256" in r])
    np.testing.assert_allclose(predicted, [r["forecast_deg"] for r in data], atol=1e-7, rtol=0)
    compare(data[:1])
    compare(data[1:])
    compare(data[1::2])
    compare(data[2::2])
