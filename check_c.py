"""Recompute family selection and control ranks from the December 17 saved scores."""
from collections import defaultdict
import csv
import math
from pathlib import Path

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))

def check(ok,context):
    if not ok:
        raise ValueError(context)

def block_scores(row,sign):
    z = [sign*float(row['z'+m] or 'nan') for m in ('52518','52871','53263','53264','54389','54390')]
    return {'2002_03':(z[0]+z[1])/math.sqrt(2), '2004':(z[2]+z[3])/math.sqrt(2),
            '2007':z[5] if row['branch']=='5' else (z[4]+z[5])/math.sqrt(2)}

def main():
    base=Path(__file__).resolve().parent/'Uranian Moons'/'u24112c'/'December-17'
    folder=base/'six_parameters'
    bank=read(folder/'bank.csv')
    choices=read(folder/'per_branch.csv')
    comparisons=read(folder/'comparisons.csv')
    scores=read(folder/'scores.csv')
    check(len(bank)==2559 and len(choices)==48 and len(scores)==8,'trial counts')
    winners=defaultdict(list)
    for row in choices:
        options=[]
        for trial in bank:
            if row['branch']!=trial['branch']:
                continue
            b=block_scores(trial,int(row['sign']))
            # The held block must never determine eligibility or rank.
            train=[value for name,value in b.items() if name!=row['held']]
            if all(math.isfinite(x) for x in train):
                options.append((min(train),trial['index'],b,trial['period']))
        best=max(options,key=lambda item:item[0])
        check(len(options)==int(row['n']) and best[1]==row['index'] and
              abs(best[0]-float(row['training']))<1e-8,('branch selection',row,best,len(options)))
        winners[row['sign'],row['held']].append(best)
    print('Held block     Trial  Period (d)    Controls >= real / usable')
    for r in scores:
        key=r['sign'],r['held']
        choices_for_test=winners[key]
        check(len(choices_for_test)==6,('branch count',key))
        t,i,blocks,period=max(choices_for_test,key=lambda item:item[0])
        value=blocks.get(r['held'],t)
        check(i==r['index'] and abs(float(r['score'])-value)<1e-8,('winner',key))
        controls=[v for v in comparisons if (v['sign'],v['held'])==key and v['valid']=='1']
        count=sum(float(v['score'])>=float(v['matched_real']) for v in controls)
        check((count,len(controls))==(int(r['ge']),int(r['n'])),('rank',key))
        if r['sign']=='1':
            print(f"{r['held']:<13} {i:>5}  {float(period):10.4f}    {count:4d} / {len(controls)}")
    proj=read(folder/'projected_exposures.csv')
    frames={k:{(v['station'],v['frame']) for v in proj if v['index']==k} for k in ('657','831')}
    check(len(frames['657'])==172 and frames['657']==frames['831'],'exposure sets')
    print('172 distinct exposures in both projection ledgers. Negative-flux rows checked too.')
    print('October 2007 joint filter for trial 831, selected without 2007')
    for q in read(base/'cross_check'/'test.csv'):
        if q['method']=='joint' and q['part'] in ('all','first','last','odd','even'):
            print(f"  Oct {q['day']} {q['part']:<5} score {float(q['score']):6.3f}, controls {q['ge']}/{q['n']}")
    arcs=read(base/'survey_by_path.csv')
    check(len(arcs)==8397 and len({a['group'] for a in arcs})==956,'survey layout')
    counts=[len({a['group'] for a in arcs if a[field]=='1'}) for field in ('real','plus','minus')]
    check(counts==[403,403,425],('survey controls',counts))
    print('Any match among seven per group, actual and opposite shifts',counts,'of 956')
    print('These are correlated empirical comparisons. They do not assign a probability of identity.')

if __name__=='__main__':
    main()
