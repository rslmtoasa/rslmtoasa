"""Frozen density diagnostics for the scalar-relativistic generalized ASA."""
import argparse
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
import numpy as np
from filters import RY, NT, N, Spectrum, choose, partition, project, products, translate
from deriv.powers import material

ROOT=Path(__file__).resolve().parent

def peak(u):
    return float(np.max(np.abs(u)))


def write(p, rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def datasets():
    groups=defaultdict(list)
    for p in sorted((ROOT/'materials').glob('*/*.npz')):
        groups[p.stem.rsplit('_',1)[0]].append(p)
    return groups


def spec(d):
    return Spectrum(*[float(d[k]) for k in ('mid','half','mu')],d['coef'],d['traces'])


def cell(states):
    s=states[0]
    for t in states[1:]:
        assert (t.mid,t.half,t.mu)==(s.mid,s.half,s.mu) and peak(t.coef-s.coef)==0.
    return Spectrum(s.mid,s.half,s.mu,s.coef,np.stack([t.traces for t in states]))


def fields(d, center, q, refine=8):
    """Single contraction per order. A radial series is constructed per active window."""
    radial=[]
    for E, Q in zip(center,q):
        B,_=material(dict(d,enu=E),float(d['Z']),n=4,refine=refine)
        radial.append(np.cumsum(B*Q[...,None],axis=2)[:,:,[2,4]].transpose(2,0,1,3))
    return np.stack(radial,axis=1)


def metrics(d,pieces):
    w=d['dr']
    rho=pieces.sum(0)
    err=rho-d['reference']
    byspin=err.sum(1)
    return dict(L1_e=(abs(byspin)@w).sum(),charge_L1_e=abs(byspin.sum(0))@w,
                spin_L1_muB=abs(byspin[0]-byspin[1])@w,shell_L1_e=(abs(err)@w).sum(),
                pop_error_e=peak(err@w),moment_error_muB=abs((byspin[0]-byspin[1])@w),
                min_shell=rho.min(),min_total_spin=rho.sum(1).min(),
                negative_shell_e=(-np.minimum(rho,0.)@w).sum(),
                negative_piece_e=(-np.minimum(pieces,0.)@w).sum())


def reconstruct(args):
    p,edge,where=args
    d=dict(np.load(p))
    s=spec(d)
    data,rows={},[]
    for policy,cuts in edge.items():
        c=partition(s,cuts)
        slot=d['enu'] if policy=='fixed' or (policy=='gap' and not len(cuts)) else None
        t=perf_counter()
        nu,q=project(s,c,d['shift'],slot)
        dt=perf_counter()-t
        vals=fields(d,nu,q)
        elapsed=perf_counter()-t
        for order,rho in zip([2,4],vals):
            key=policy+str(order)
            data[key]=rho.sum(0)
            rows.append(dict(system=str(d['system']),ccor=str(d['flag']),site=str(d['site']),
                            grid=int(d['n']),source=p.parent.name,policy=policy,windows=len(cuts)+1,
                            order=order,**metrics(d,rho),project_s=dt,joint_radial_s=elapsed-dt))
    where.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(where/p.name,**data)
    return rows


def edges(paths):
    g=cell([spec(dict(np.load(p))) for p in paths])
    return {u:choose(g,u) for u in ['fixed','centroid','gap','equal2','equal4','equal8','moment2','moment4','moment8']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--output',type=Path,default=ROOT)
    a=p.parse_args()
    todo=[]
    for name,paths in sorted(datasets().items(),key=lambda t:(t[1][0].parent.name!='multi',t[0])):
        edge=edges(paths)
        todo.extend((f,edge,a.output/'profiles') for f in paths)
    allrows=[]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for entries in pool.map(reconstruct,todo):
            allrows.extend(entries)
            print(entries[0]['system'],entries[0]['ccor'],entries[0]['site'],*[f"{e['L1_e']:.4g}" for e in entries[1::2]],flush=True)
    write(a.output/'errors.csv',allrows)

if __name__=='__main__':
    main()
