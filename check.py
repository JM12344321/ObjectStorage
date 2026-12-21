"""Offline archive integrity and model checks with the Python standard library."""
import csv, hashlib, json, math
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def require(test,why):
    if not test:
        raise ValueError(why)

def main():
    lines=(ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines()
    for line in lines:
        want,rel=line.split('  ',1)
        p=(ROOT/rel).resolve()
        require(ROOT in p.parents,rel)
        digest=hashlib.sha256()
        with p.open('rb') as stream:
            for block in iter(lambda:stream.read(1048576),b''):
                digest.update(block)
        require(digest.hexdigest()==want,rel)
    print(f'{len(lines)} checksums match.')
    keys=set()
    for p in sorted(ROOT.rglob('model.json')):
        m=json.loads(p.read_text(encoding='utf-8'))
        k=m['key']
        require(k not in keys,k)
        keys.add(k)
        rows=m['observations']
        require(len(set((row[0],row[1]) for row in rows))==len(rows),k+' duplicate epochs')
        for r in rows:
            require(len(r)==11 and 0<=r[2]<360 and abs(r[3])<=90 and r[4]>0 and r[5]>0,k)
            require(r[6] in (0,1) and 0<r[7]-r[0]<.002,k+' epoch')
        ref=json.loads((p.parent/'reference.json').read_text(encoding='utf-8'))
        residuals=ref['observed_minus_predicted_east_north_arcsec']
        require(len(rows)==len(residuals),k+' residuals')
        mask=[math.hypot(*xy) for xy,r in zip(residuals,rows) if r[6]]
        rms=(sum(v*v for v in mask)/len(mask))**.5
        require(abs(rms-ref['radial_rms_arcsec'])<1e-9 and ref['fitted']==len(mask),k+' RMS')
        print(f"{k:>2}   {len(mask):2} rows used   {len(rows)-len(mask)} held   {rms:.6f} arcsec")
    expected=set((ROOT/'model-keys.txt').read_text(encoding='utf-8').split())
    require(expected==keys,'unexpected model set')
    print('Saved residuals and row counts agree. Use refit.py for numerical fits.')
if __name__=='__main__':
    main()
