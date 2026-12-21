"""Re-extract native Gemini PSF flux at the original predicted track.
Only the targeted, single-frame photometry is recomputed. The shared scene
centroid fits and displaced control fields are separate archived diagnostics.
"""
import os
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'): os.environ[env]='1'
import numpy as np
import json
from pathlib import Path
from scipy.ndimage import map_coordinates,gaussian_filter
from collections import OrderedDict
E=Path(__file__).resolve().parent/'evidence'
with np.load(E/'GMOS_N.npz',allow_pickle=False) as q:
    raw={k:q[k] for k in q.files}
archive=json.loads((E/'jan116.json').read_text(encoding='utf8'))[0]
if list(raw['exposure'])!=archive['shutters'] or len(raw['exposure'])!=38: raise ValueError('Gemini IDs')
if np.max(abs(raw['mjd']-archive['t']))>1.e-9: raise ValueError('Gemini midpoints')
R=25;YY,XX=np.mgrid[-R:R+1,-R:R+1]
BASIC=np.stack([np.ones_like(XX),XX/R,YY/R,(XX/R)**2,XX*YY/R**2,(YY/R)**2],axis=-1)

def trail(psf,xyz,ix,iy):
    z=np.zeros_like(XX,dtype=float)
    for xy,w in zip([xyz[0],(xyz[0]+xyz[1])/2,xyz[1],(xyz[1]+xyz[2])/2,xyz[2]],[.125,.25,.25,.25,.125]):
        z+=w*map_coordinates(psf,[YY+iy-xy[1]+25,XX+ix-xy[0]+25],order=1,mode='constant',cval=0)
    return z

class Frame:
    def __init__(self,i):
        self.a=raw['science'][i].astype(float)
        self.v=raw['var'][i].astype(float)
        self.mask=raw['mask'][i].astype(bool)
        self.F27=raw['fluxscale'][i]
        self.ps=raw['psf'][i]
        self.psblur=[self.ps,gaussian_filter(self.ps,3),gaussian_filter(self.ps,6),*np.gradient(self.ps)]
        self.cache=OrderedDict()
        center=np.rint(raw['xy'][i,1]).astype(int)
        self.xyz=raw['xy'][i]-center+25
        self.static=raw[f'static{i}']-center+25
        self.origin=raw['origin'][i]+center-25
    def background(self,ix,iy):
        key=(ix,iy)
        if key in self.cache:return self.cache[key]
        if ix<R or iy<R or ix+R>=self.a.shape[1] or iy+R>=self.a.shape[0]:return None
        sl=np.s_[iy-R:iy+R+1,ix-R:ix+R+1];a=self.a[sl];v=self.v[sl];g=np.isfinite(a)&np.isfinite(v)&(v>0)&~self.mask[sl]
        if g.sum()<250:return None
        cols=[BASIC[:,:,k] for k in range(6)];near=self.static[np.linalg.norm(self.static-[ix,iy],axis=1)<48]
        for xy in near:
            for ps in self.psblur:cols.append(map_coordinates(ps,[YY+iy-xy[1]+25,XX+ix-xy[0]+25],order=1,mode='constant',cval=0)*self.F27)
        B=np.stack(cols,axis=-1)[g];wt=1/v[g];G=np.linalg.pinv(B.T@(wt[:,None]*B),rcond=1e-10);ba=G@(B.T@(wt*a[g]));res=a[g]-B@ba;scatter=max(1.,1.4826*np.median(abs(res/np.sqrt(v[g])-np.median(res/np.sqrt(v[g])))))
        out=(g,B,wt,G,res,scatter,a,v,sl);self.cache[key]=out
        if len(self.cache)>160:self.cache.popitem(last=False)
        return out
    def measure(self,xyz,details=False):
        ix,iy=np.rint(xyz[1]).astype(int);bg=self.background(ix,iy)
        if bg is None:return {'valid':False,'reason':'edge_or_invalid_pixels'}
        g,B,wt,G,res,scatter,a,v,sl=bg;ps=trail(self.ps,xyz,ix,iy);coverage=ps[g].sum()
        if coverage<.5:return {'valid':False,'reason':'less_than_half_psf_valid','coverage':float(coverage)}
        T=ps[g]*self.F27;bt=B.T@(wt*T);den=float(np.sum(T*T*wt)-bt@G@bt);full=float(np.sum(T*T*wt))
        if den<=max(1e-12,full*1e-5):return {'valid':False,'reason':'scene_source_degeneracy','coverage':float(coverage)}
        flux=float(np.sum(T*wt*res)/den);err=den**-.5*scatter
        z={'valid':True,'flux_mag27':flux,'error_mag27':float(err),'snr':float(flux/err),'coverage':float(coverage),'information_fraction':den/full,'residual_scatter':float(scatter),'nuisance_columns':B.shape[1]}
        if details:
            proj=T-B@(G@bt);h=np.zeros_like(a);h[g]=proj*wt/den;rr=np.full_like(a,np.nan);rr[g]=res-(T-B@(G@bt))*flux
            z.update(h_native=h,psf=ps,residual=rr,data=a,variance=v,good=g,origin_xy=(self.origin+[ix-R,iy-R]).tolist())
        return z
def combine(f,e,indices):
    ind=np.asarray(indices,dtype=int);ok=np.isfinite(f[ind])&np.isfinite(e[ind])&(e[ind]>0);ind=ind[ok]
    if not len(ind):return {'n':0,'flux':None,'error':None,'snr':None}
    w=e[ind]**-2;fl=float(np.sum(w*f[ind])/w.sum());er=float(w.sum()**-.5);positive=np.maximum(w*f[ind],0)
    return {'n':len(ind),'flux':fl,'error':er,'snr':fl/er,'chi2':float(np.sum(w*(f[ind]-fl)**2)),'max_positive_contribution':float(positive.max()/positive.sum()) if positive.sum()>0 else 0.}

def main():
    flux=[]; errors=[]
    for i,e in enumerate(raw['exposure']):
        frame=Frame(i)
        result=frame.measure(frame.xyz)
        if not result['valid']: raise ValueError(str(e)+' '+result['reason'])
        flux.append(result['flux_mag27']);errors.append(result['error_mag27'])
    flux=np.array(flux);errors=np.array(errors)
    for name,current in [('flux',flux),('error',errors)]:
        if not np.allclose(current,raw[name],atol=.0001,rtol=.0001):
            raise ValueError('Per-shutter '+name+' mismatch, maximum '+str(np.max(abs(current-raw[name]))))
    for name in ['N20250104','N20250105','combined']:
        ids=[i for i,s in enumerate(raw['exposure']) if name=='combined' or s.startswith(name)]
        res=combine(flux,errors,ids)
        expected=archive['best']['combined'] if name=='combined' else archive['best']['nights'][name]
        print(name,len(ids),'frames, fixed-path score %.5f'%res['snr'])
        if not abs(res['snr']-expected['snr'])<.002:raise ValueError('Photometry mismatch')
    ctrl=archive['control_snr']
    print('Archived displaced paths scoring at least as high:',sum(v>=res['snr'] for v in ctrl),'of',len(ctrl))
    print('PASS  Gemini targeted flux replay. The two nights are withheld from the primary orbit fit.')
if __name__=='__main__':main()
