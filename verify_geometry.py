"""Optional check of the bundled interpolation and observing geometry against a local DE440s kernel."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import erfa
from astropy.time import Time
from astropy.utils import iers
from jplephem.spk import SPK
iers.conf.auto_download=False
iers.conf.auto_max_age=None
root=Path(__file__).resolve().parent
au=149597870.7
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('kernel',type=Path)
args=parser.parse_args()
packed=np.load(root/'de440s_sample.npz',allow_pickle=False)
if hashlib.sha256(args.kernel.read_bytes()).hexdigest()!=str(packed['kernel_sha256']):
    raise ValueError('Use the original DE440s kernel matching the hash in the README.')
kernel=SPK.open(str(args.kernel))
days=packed['days']
data=np.array([np.vstack(kernel[0,x].compute_and_differentiate(days+2400000.5)).T
               for x in [10,1,2,3,4,5,6,7,8]]).transpose(1,0,2)/au
np.testing.assert_allclose(data,packed['bodies'],rtol=1e-13,atol=1e-14)
print('Planet grid agrees with kernel.')
codes={row[:3]:row for row in (root/'sites.txt').read_text(encoding='utf-8').splitlines()}
def xyz(row):
    lon,r,z=float(row[4:13]),float(row[13:21]),float(row[21:30])
    return np.array([r*np.cos(np.radians(lon)),r*np.sin(np.radians(lon)),z])*6378.137/au
for fil in sorted(root.rglob('model.json')):
    m=json.loads(fil.read_text(encoding='utf-8'))
    sites=m['observations']
    t=Time([row[0] for row in sites],format='mjd',scale='utc')
    spin=erfa.c2t06a(t.tt.jd1,t.tt.jd2,t.ut1.jd1,t.ut1.jd2,np.zeros(len(t)),np.zeros(len(t)))
    ob=(kernel[0,3].compute(t.tdb.jd)+kernel[3,399].compute(t.tdb.jd)).T/au
    ob+=np.einsum('nji,nj->ni',spin,np.array([xyz(codes[r[1]]) for r in sites]))
    stored=np.array([row[8:] for row in sites])
    np.testing.assert_allclose(t.tdb.mjd,[row[7] for row in sites],atol=1e-8,rtol=0)
    print(m['key'],'maximum observer difference in metres',round(float(np.max(np.linalg.norm(stored-ob,axis=1))*au*1000),3))
kernel.close()
