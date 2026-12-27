"""Time only frozen postprocessing. No eigensolver, Hamiltonian or SCF is timed."""
from statistics import median
from time import perf_counter_ns
from validation import ROOT, datasets, spec, cell, fields, write
from filters import partition, choose, project
import numpy as np


def bench():
    systems=datasets()
    warm=dict(np.load(systems['MnTe_no'][0]))
    fields(warm,warm['enu'][None],np.ones((1,2,3,5)))
    out=[]
    # Each invocation executes the full per-cell boundary selection and contraction.
    # The independent Taylor solver builds all orders through four on each site.
    for name in ['bccFe','fccCu','fccPt','CuPt','FeCo','MnTe']:
        ds=[dict(np.load(p)) for p in systems[name+'_cc']]
        ss=[spec(d) for d in ds]
        cs=cell(ss)
        for policy in ('fixed','moment2','moment4','moment8'):
            costs=[]
            for it in range(9):
                a=perf_counter_ns()
                cuts=choose(cs,policy)
                b=perf_counter_ns()
                c=partition(cs,cuts)
                d0=perf_counter_ns()
                values=[project(s,c,d['shift'],d['enu'] if policy=='fixed' else None) for s,d in zip(ss,ds)]
                e=perf_counter_ns()
                if it<3:
                    for d,(nu,q) in zip(ds,values):
                        fields(d,nu,q)
                    f=perf_counter_ns()
                costs.append([(b-a)*1e-6,(d0-b)*1e-6,(e-d0)*1e-6,(e-a)*1e-6,(f-e)*1e-6 if it<3 else None])
            t=[median(a for a in column if a is not None) for column in zip(*costs)]
            out.append(dict(system=name,ccor='cc',sites=len(ss),policy=policy,windows=len(c),
                            select_ms=t[0],filters_ms=t[1],moments_ms=t[2],
                            spectral_total_ms=t[3],radial_ms=t[4],radial_ms_per_site=t[4]/len(ss)))
    write(ROOT/'timing.csv',out)

if __name__=='__main__':
    bench()
