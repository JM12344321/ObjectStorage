"""Compare the same two local branches at each fixed choice of astrometry."""
from pathlib import Path
import json
from refit import refit

def main():
    p=Path(__file__).resolve().parent/'Uranian Moons'/'u24112c'
    cases=[json.loads(f.read_text(encoding='utf-8')) for f in [p/'model.json',p/'December-17'/'model.json']]
    print('Input   Seed    Period days   Radial RMS (arcsec)  Sum squared normalized residuals')
    for source in cases:
        for seed in cases:
            m=dict(seed,observations=source['observations'])
            result=refit(m)
            obs=result['observed_minus_predicted_east_north_arcsec']
            value=sum((e/r[4])**2+(n/r[5])**2 for (e,n),r in zip(obs,m['observations']) if r[6])
            print(f"{source['key']:<7} {seed['key']:<7} {result['period_days']:10.4f} {result['radial_rms_arcsec']:15.6f} {value:18.4f}",flush=True)
    print('Keep each input and its uncertainty convention fixed when comparing seeds.')

if __name__=='__main__':
    main()
