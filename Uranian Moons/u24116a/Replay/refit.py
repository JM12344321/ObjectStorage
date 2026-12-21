"""Portable local orbit refit for u24116a. Python 3, NumPy and SciPy.
Only the first ten measurements enter the optimizer. The two T15 positions
are compared after all fits. Uses tabulated barycentric ephemerides, topocentric
observers and TDB epochs at these fixed times only. No network access.
"""
import argparse, csv, json, math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import least_squares
E=Path(__file__).resolve().parent/'evidence'
C=173.144632674
AS=180*3600/np.pi
load=lambda name:json.loads((E/name).read_text(encoding='utf8'))
with np.load(E/'ephemeris.npz',allow_pickle=False) as z:
    b=z['bodies']
    pos=CubicHermiteSpline(z['days'],b[:,:,:3],b[:,:,3:],axis=0,extrapolate=False)
    gm=z['gm']; recv=z['times']; observers=z['observers']
other=np.array([0,1,2,3,4,5,6,8])
def acceleration(t,x):
    a=pos(t)
    d=a-a[7]
    r=d-x[:3]
    weight=gm/np.linalg.norm(r,axis=1)**3
    indirect=gm[other]/np.linalg.norm(d[other],axis=1)**3
    return weight@r-indirect@d[other]

def predict(epoch,state,count):
    # Cartesian integration relative to Uranus, with Sun and planets in the
    # external field. Iterate photon emission times while holding observer fixed.
    t0=epoch-2400000.5
    t=recv[:count]
    def rhs(t,x):return np.concatenate([x[3:],acceleration(t,x)])
    def path(stop):
        p=solve_ivp(rhs,(t0,stop),state,method='DOP853',dense_output=True,rtol=5e-13,atol=2e-15)
        if not p.success: raise RuntimeError(p.message)
        return p.sol
    fwd=path(t[-1]+1); back=path(t[0]-1)
    te=t-.111
    for _ in range(6):
        r=np.array([(back if k<t0 else fwd)(k)[:3] for k in te])
        lines=pos(te)[:,7]+r-observers[:count]
        te=t-np.linalg.norm(lines,axis=1)/C
    return lines/np.linalg.norm(lines,axis=1)[:,None]

def basis(data):
    a,d=np.radians(np.array([[r['ra'],r['dec']] for r in data])).T
    return np.stack([np.stack([-np.sin(a),np.cos(a),np.zeros(len(a))],1),
        np.stack([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],1)],1)
def tangent(lines,axes):
    return np.einsum('ijk,ik->ij',axes,lines)*AS
def fit(seed,axes,sigma):
    epoch=seed['epoch']
    s=np.array(seed['state'],float)
    scale=np.array([.01]*3+[.0001]*3)
    def score(p):
        return (tangent(predict(epoch,s+scale*p,10),axes[:10])/sigma[:10]).ravel()
    def jac(p):
        h=3e-7*np.eye(6)
        return np.column_stack([(score(p+k)-score(p-k))/6e-7 for k in h])
    opt=least_squares(score,np.zeros(6),method='lm',jac=jac,x_scale='jac',max_nfev=22,
                      ftol=1.e-8,xtol=1.e-8,gtol=1.e-8)
    if not opt.success:raise RuntimeError(opt.message)
    return epoch,s+opt.x*scale

def near_escape(seed,axes,sigma):
    """Positive Uranus energy via exponential scale and two velocity angles.
    This is a numerical test of one basin. Tiny energy at the boundary
    has no physically significant positive margin.
    """
    ep=seed['epoch']
    x=np.array(seed['state'])
    r,v=x[:3],x[3:]
    e0=.5*(v@v)-gm[7]/np.linalg.norm(r)
    z=v/np.linalg.norm(v)
    y=np.cross(z,[0.,0.,1.])
    y/=np.linalg.norm(y)
    h=np.cross(z,y)
    def vector(p):
        position=r+p[:3]*.01
        direction=z+y*p[3]+h*p[4]
        energy=e0*np.exp(np.clip(p[5],-12,8))
        speed=np.sqrt(2*(energy+gm[7]/np.linalg.norm(position)))
        return np.r_[position,direction*(speed/np.linalg.norm(direction))]
    def score(p):
        return (tangent(predict(ep,vector(p),10),axes[:10])/sigma[:10]).ravel()
    def jac(p):
        # Analytic scale differs by orders of magnitude near the energy boundary.
        steps=np.array([1e-7]*5+[.002])
        return np.column_stack([(score(p+k)-score(p-k))/(2*step) for k,step in zip(np.diag(steps),steps)])
    opt=least_squares(score,np.zeros(6),method='lm',jac=jac,x_scale='jac',max_nfev=30,ftol=2e-9,xtol=2e-9)
    if not opt.success: raise RuntimeError(opt.message)
    return ep,vector(opt.x)

def show(name,epoch,s,axes,sigma):
    r=tangent(predict(epoch,s,12),axes)
    errors=np.linalg.norm(r,axis=1)
    chi=np.sum((r[:10]/sigma[:10])**2)
    rms=np.sqrt(np.mean(errors[:10]**2))
    energy=float(s[3:]@s[3:]/2-gm[7]/np.linalg.norm(s[:3]))
    print(f'{name}   RMS {rms:.6f} arcsec   chi2 {chi:.5f}   energy {energy:+.6g} AU^2/day^2',flush=True)
    print(f'  January 4 and 5 separations {errors[10]:.5f} and {errors[11]:.5f} arcsec',flush=True)
    return dict(label=name,epoch_jd_tdb=float(epoch),uranus_icrf_au_au_day=list(s),rms_arcsec=float(rms),
        chi2=float(chi),energy=float(energy),C_minus_O_EN_arcsec=r.tolist(),heldout_as=errors[10:].tolist())
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--positions',type=Path,help='Six-row CSV from remeasure.py')
    ap.add_argument('--all',action='store_true',help='Also refit both alternate bound branches')
    ap.add_argument('--output',type=Path,help='New JSON filename, must not already exist')
    opts=ap.parse_args()
    f=load('split116.json'); data=f['data']
    if opts.positions:
        with opts.positions.open(newline='')as fp: rows=list(csv.DictReader(fp))
        if len(rows)!=6:raise ValueError('Expected 6 remeasured positions')
        for a,b in zip(data[:6],rows):
            if abs(a['mjd']-float(b['MJD_UTC']))>1e-9: raise ValueError('Timestamp mismatch')
            a.update(ra=float(b['RA_deg']),dec=float(b['Dec_deg']))
    if [v['stn'] for v in data]!=['T09']*10+['T15']*2:raise ValueError('Unexpected row order')
    axes=basis(data);sigma=np.asarray(f['sig'])
    seeds=load('link116.json')['top']
    results=[]
    for i,seed in enumerate(seeds if opts.all else seeds[:1]):
        print(f'Fitting branch {i+1} from its preliminary seven-row solution, T09 only ...',flush=True)
        ep,x=fit(seed,axes,sigma)
        v=show('Bound '+str(i+1),ep,x,axes,sigma)
        if abs(v['rms_arcsec']-f['primary'][i]['rms'])>.002 or v['energy']>=0:
            raise ValueError('Did not reproduce the archived bound branch')
        if i==0 and max(abs(np.array(v['heldout_as'])-[.258,.155]))>.01:raise ValueError('T15 discrepancy')
        if i>0 and min(v['heldout_as'])<18: raise ValueError('Unexpected alternate solution')
        results.append(v)
    esc=min(f['unbound'],key=lambda r:r['chi2'])
    v=show('Escape boundary, archived state propagated without refit',esc['epoch'],np.array(esc['state']),axes,sigma)
    if abs(v['rms_arcsec']-esc['rms'])>.002 or v['energy']<=0:raise ValueError('Escape propagation differs')
    results.append(v)
    if opts.all:
        print('Fitting an escape-boundary orbit from a preliminary positive-energy seed ...',flush=True)
        ep,x=near_escape(load('sun116.json')['ranked'][1],axes,sigma)
        v=show('Constrained local fit near escape',ep,x,axes,sigma)
        if not (v['energy']>0 and abs(v['rms_arcsec']-esc['rms'])<.02 and abs(v['chi2']-esc['chi2'])<5):
            raise ValueError('Near-escape local fit differs. Report actual statistics separately.')
        results.append(v)
    if opts.output:
        with opts.output.open('x',encoding='utf-8')as fp:json.dump(results,fp,indent=2,allow_nan=False)
    print('PASS  Reproduced the selected local fit(s) and propagated the archived boundary state.')
if __name__=='__main__':main()
