"""Repeat the 2008 pixel measurement from the 49x49 native masked detector stamps.
No internet or workstation modules. Run with Python, NumPy and SciPy.
"""
import json, sys, csv
from pathlib import Path
import numpy as np
from scipy import ndimage as nd
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parent
D=ROOT/'evidence'
read=lambda file: json.loads((D/file).read_text(encoding='utf-8'))
centers=read('cent10_0.json')
plate=read('gaia_hdu10.json')
archive=read('split116.json')['data']
with np.load(D/'native_HDU10.npz',allow_pickle=False) as z:
    data={k:z[k] for k in z.files}
if len(set(data['prod']))!=196 or data['stamp'].shape!=(196,49,49):
    raise SystemExit('FAIL: native stamp inventory')
axis=np.arange(-13,14)*.2
Y,X=np.meshgrid(axis,axis,indexing='ij')
radius=np.hypot(X,Y)
def stats(img):
    med=np.nanmedian(img)
    return med,np.nanmedian(np.abs(img-med))*1.4826

def frame(i):
    img=data['stamp'][i]
    transform=data['mat'][i]
    dpos=data['xy'][i]-np.rint(data['xy'][i])
    mid,noise=stats(img)
    yy,xx=np.indices(img.shape)
    delta=np.stack([xx-24-dpos[0],yy-24-dpos[1]],2)@np.linalg.inv(transform).T
    r=np.linalg.norm(delta,axis=2)
    use=(r>1.5)&(r<3.6)&(np.abs(img-mid)<3.5*noise)
    if use.sum()<220 or noise<=0 or not np.isfinite(noise): return
    design=np.stack([xx*0+1,xx-24,yy-24],axis=2)
    bg=design@np.linalg.lstsq(design[use],img[use],rcond=None)[0]
    image=(img-bg)/noise
    image[np.abs(image)>5]=np.nan
    if not np.isfinite(image[21:28,21:28]).all(): return
    coords=np.stack([X,Y],axis=-1)@transform.T+dpos+24
    cut=nd.map_coordinates(image,np.moveaxis(coords[:,:,::-1],2,0),order=1,prefilter=False,cval=np.nan)
    if np.isfinite(cut).mean()<.75: return
    p=str(data['prod'][i])
    correction=np.array(plate[p]['header_to_gaia_en_correction_arcsec'])-data['offset'][i]
    return cut,10**(.4*(float(data['zp'][i])-27))/noise,data['mjd'][i],correction,data['rate'][i],p

def night(day):
    ids=np.where(data['day']==day)[0]
    samples=[frame(i) for i in ids[np.argsort(data['mjd'][ids])]]
    images,w,t,dc,v,products=map(np.asarray,zip(*(s for s in samples if s is not None)))
    w=np.clip(w,np.median(w)*.6,np.median(w)*1.45)
    q=centers[day]
    dt=(t-q['mjd'])*24
    def estimate(indices,rate=None):
        use=images[indices][:,radius<1.56]
        x=X[radius<1.56]; y=Y[radius<1.56]
        tm=dt[indices,None]; c=dc[indices]
        valid=np.isfinite(use)
        u=np.where(valid,use-np.nanmean(use,axis=1)[:,None],0.)
        def cost(p):
            e,n=p[:2]
            ve,vn=p[2:] if rate is None else rate
            ps=np.exp(-.5*((x[None]-e-ve*tm+c[:,0,None])**2+(y[None]-n-vn*tm+c[:,1,None])**2)/(.33 if day!=2 else .36)**2)
            ps=ps*valid
            ps-=valid*(ps.sum(1)/valid.sum(1))[:,None]
            norm=ps*w[indices,None]
            return -(norm*u).sum()/np.sqrt(np.sum(norm**2))
        bounds=[(-.48,.48)]*2+([(-.24,.24)]*2 if rate is None else [])
        fit=minimize(cost,np.zeros(len(bounds)),method='L-BFGS-B',bounds=bounds,options={'ftol':1e-9})
        if not fit.success: print('Optimizer message:',fit.message)
        return fit.x
    def score(ix):
        ww=w[ix,None,None]
        im=np.nansum(ww*images[ix],axis=0)/np.sqrt(np.sum(np.isfinite(images[ix])*ww**2,axis=0).clip(.1))
        m,s=stats(im[radius>1.5])
        smoothed=nd.gaussian_filter((im-m)/s,1.85)
        m,s=stats(smoothed[radius>1.5])
        return (smoothed[13,13]-m)/s
    I=np.arange(len(t))
    full=estimate(I)
    scores=[score(ix) for ix in [I,I[::2],I[1::2]]]
    direct=next(u for u in read('direct.json') if u['day']==day and u['idx']==0)
    if not np.allclose(scores,[direct[h]['score'] for h in ('all','odd','even')],atol=.002):
        raise SystemExit('FAIL: direct scores on night '+str(day+1))
    print('Night',day+1,'usable',len(I),'of',len(ids),'scores all / odd / even',np.round(scores,3))
    factor=np.array([3600*np.cos(np.radians([-4.36549,-4.38138,-4.79768][day])),3600])
    ledger=read(f'shutter{day}.json')
    for h,ix in enumerate([I[:len(I)//2],I[len(I)//2:]]):
        if set(products[ix])!={m['prod'] for m in ledger if m['half']==h+1}: raise SystemExit('FAIL: split membership')
        mjd=t[ix].mean()
        delta=estimate(ix,full[2:])
        xy=np.array([q['ra'],q['dec']])+(delta+(mjd-q['mjd'])*24*(v[0]+full[2:]))/factor
        target=archive[2*day+h]
        err=np.linalg.norm((xy-[target['ra'],target['dec']])*factor)
        print(f"  {len(ix):2d} frames  UTC MJD {mjd:.9f}  RA {xy[0]:.9f}  Dec {xy[1]:.9f}  delta {err:.6f} arcsec")
        if not (err<.005 and abs(mjd-target['mjd'])*86400<.00051): raise SystemExit('FAIL: centroid or time tolerance')
        yield (mjd,*xy,len(ix),err)
if __name__=='__main__':
    rows=[r for day in range(3) for r in night(day)]
    if len(sys.argv)>1:
        with open(sys.argv[1],'x',newline='') as fh:
            out=csv.writer(fh)
            out.writerow(['MJD_UTC','RA_deg','Dec_deg','frames','offset_arcsec'])
            out.writerows(rows)
    print('PASS  Six positions from 191 Subaru cutouts using saved calibration and starting tracks.')
