"""Offline local orbit refits. Run from a fresh extraction with Python 3.10+, NumPy and SciPy."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

HERE = Path(__file__).resolve().parent
AU = 149597870.7
LIGHT = 173.14463267424
ARC = 180 * 3600 / np.pi
GM = np.array([132712440041.9394, 22031.86855, 324858.592, 403503.23550,
               42828.375816, 126712764.10, 37940584.8418, 5794556.40,
               6836527.10]) * 86400**2 / AU**3
I3 = np.eye(3)
ra, dec = np.deg2rad([268.056595, 64.495303])
POLE = np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)])
QJ = (0.0146965735 * 71492**2 * 126686534.9 / 126712764.10 +
      np.dot([5959.916,3202.712,9887.833,7179.283],
             np.square([421800.,671100.,1070400.,1882700.]))/(2*126712764.10)) / AU**2
with np.load(HERE/'de440s_sample.npz',allow_pickle=False) as table:
    arr = table['bodies']
    ss = CubicHermiteSpline(table['days'],arr[:,:,:3],arr[:,:,3:],extrapolate=False)

def rhs_for(center):
    mask = np.arange(9) != center
    def rhs(t,y):
        pos = ss(t)
        d = pos - pos[center]
        r = d - y[:3]
        r2 = np.sum(r*r,axis=1)
        w = GM / r2**1.5
        a = w@r - (GM[mask]/np.sum(d[mask]**2,axis=1)**1.5) @ d[mask]
        g = 3*(r.T*(w/r2))@r - I3*w.sum()
        if center == 5:
            x = y[:3]
            h = r2[center]
            z = x@POLE
            b = 5*z*z/h-1
            tvec = b*x - 2*z*POLE
            scale = 1.5*GM[5]*QJ / h**2.5
            a += scale*tvec
            g += scale*(b*I3 + np.outer(x,10*z*POLE/h - 10*z*z*x/h**2)
                        - 2*np.outer(POLE,POLE) - 5*np.outer(tvec,x)/h)
        ph = y[6:].reshape(6,6)
        return np.concatenate((y[3:6],a,ph[3:].ravel(),(g@ph[:3]).ravel()))
    return rhs

def refit(m):
    use = np.array([bool(r[6]) for r in m['observations']])
    rows = np.array([r[2:] for r in m['observations']],float)
    a,d = np.deg2rad(rows[:,:2]).T
    sigma = rows[:,2:4]
    recv = rows[:,5]
    observer = rows[:,6:9]
    target = np.stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)],axis=1)
    east = np.stack([-np.sin(a),np.cos(a),a*0],axis=1)
    tangent = np.stack([east,np.cross(target,east)],axis=1)
    state = np.array(m['state_au_au_per_day'],float)
    epoch,center = m['epoch_mjd_tdb'],m['body']
    rhs = rhs_for(center)
    def evaluate(x):
        ends = [min(recv.min()-1,epoch-.001),max(recv.max()+.01,epoch+.001)]
        solutions = [solve_ivp(rhs,(epoch,stop),np.r_[x,np.eye(6).ravel()],method='DOP853',
                      dense_output=True,rtol=1.e-11,atol=3.e-14) for stop in ends]
        if not all(s.success for s in solutions):
            raise ArithmeticError('Integration failed')
        te = recv.copy()
        for _ in range(6):
            y = np.empty((len(te),42))
            for side,sol in enumerate(solutions):
                q = ((te>=epoch)==bool(side))
                if q.any():
                    y[q] = sol.sol(te[q]).T
            rays = ss(te)[:,center] + y[:,:3] - observer
            dist = np.linalg.norm(rays,axis=1)
            te = recv - dist/LIGHT
        u = rays/dist[:,None]
        vel = ss(te,1)[:,center] + y[:,3:6]
        jac = y[:,6:].reshape(-1,6,6)[:,:3]
        dt = -np.einsum('ni,nij->nj',u,jac)/(LIGHT+np.sum(u*vel,axis=1))[:,None]
        jac = jac+vel[:,:,None]*dt[:,None,:]
        jac = (jac - u[:,:,None]*np.einsum('ni,nij->nj',u,jac)[:,None,:])/dist[:,None,None]
        return np.einsum('nij,nj->ni',tangent,target-u)*ARC,(tangent@jac)*ARC
    for it in range(10):
        resid,jac = evaluate(state)
        residual = (resid[use]/sigma[use]).ravel()
        design = (jac[use]/sigma[use,:,None]).reshape(-1,6)
        step,_,rank,_ = np.linalg.lstsq(design,residual,rcond=None)
        if rank < 6:
            raise ArithmeticError('Rank deficient fit')
        if np.max(np.abs(design@step)) < 1.e-4:
            break
        state += step
    else:
        raise ArithmeticError('No convergence at selected seed')
    radial = np.linalg.norm(resid,axis=1)
    energy = (state[3:]@state[3:])/2-GM[center]/np.linalg.norm(state[:3])
    period = 2*np.pi*GM[center]/(-2*energy)**1.5 if energy<0 else None
    return dict(key=m['key'],title=m['title'],fitted=int(use.sum()),held=int((~use).sum()),
                radial_rms_arcsec=float(np.mean(radial[use]**2)**.5),
                max_in_fit_arcsec=float(max(radial[use])),iterations=it+1,
                withheld_arcsec=radial[~use].tolist(),period_days=period,
                state_au_au_per_day=state.tolist(),observed_minus_predicted_east_north_arcsec=resid.tolist())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('key',nargs='*',help='Optional model key(s) from the README')
    parser.add_argument('--json',action='store_true',help='Print results as JSON')
    args=parser.parse_args()
    records=[]
    for f in sorted(HERE.rglob('model.json')):
        m=json.loads(f.read_text(encoding='utf-8'))
        if args.key and m['key'] not in args.key:
            continue
        q=refit(m)
        records.append(q)
        if not args.json:
            print(f"{q['key']:>2}  {q['title']:<35} {q['fitted']:2} fit   {q['held']} held   RMS {q['radial_rms_arcsec']:.6f} arcsec   P {q['period_days']:.3f} d",flush=True)
        reference=f.with_name('reference.json')
        if reference.exists():
            expected=json.loads(reference.read_text(encoding='utf-8'))
            if q['fitted']!=expected['fitted'] or abs(q['radial_rms_arcsec']-expected['radial_rms_arcsec'])>0.0005:
                raise ArithmeticError(f"Result outside regression tolerance for {q['key']}")
    if not records or set(args.key)-{r['key'] for r in records}:
        parser.error('Unknown model key')
    if args.json:
        print(json.dumps(records,indent=2,allow_nan=False))

if __name__ == '__main__':
    main()
