"""Move each edge by one angular step, or halve the candidate grid density."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from validation import ROOT, spec, cell, datasets, fields, metrics, write, peak
from filters import N, RY, minimize_fourth, choose, partition, project


def run(paths):
    ds=[dict(np.load(p)) for p in paths]
    ss=[spec(d) for d in ds]
    cs=cell(ss)
    base=choose(cs,'moment4')
    tests={'stride2':minimize_fourth(cs,4,stride=2)}
    for j in range(3):
        for sign in (-1,1):
            y=base.copy()
            y[j]=-np.cos(np.arccos(-base[j])+sign*np.pi/(N+1))
            tests[f'edge{j+1}_{sign:+d}']=y
    rows=[]
    for name,cuts in tests.items():
        c=partition(cs,cuts)
        for d,s in zip(ds,ss):
            nu,q=project(s,c,d['shift'])
            yy=fields(d,nu,q)
            for order,Y in zip([2,4],yy):
                rows.append(dict(system=str(d['system']),ccor=str(d['flag']),site=str(d['site']),
                                 test=name,max_delta_eV=peak(cuts-base)*cs.half*RY,order=order,
                                 **metrics(d,Y)))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--output',type=Path,default=ROOT)
    args=p.parse_args()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        rows=sum(pool.map(run,datasets().values()),[])
    write(args.output/'sensitivity.csv',rows)
    print(len(rows),'individual evaluations, peak population error',max(r['pop_error_e'] for r in rows))
    assert len(rows)==560 and max(r['pop_error_e'] for r in rows)<1.e-11
