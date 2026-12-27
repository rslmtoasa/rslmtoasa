"""Independent frozen spectral diagnostics. Band data enter on this side only."""
from dataclasses import replace
from itertools import product
from validation import ROOT, datasets, spec, cell, fields, metrics, peak, write
from filters import N, NT, RY, partition, choose, products, project, translate
from concurrent.futures import ProcessPoolExecutor
import argparse
from pathlib import Path
import numpy as np

POLICIES=('fixed','centroid','gap','equal2','equal4','equal8','moment2','moment4','moment8')


def evaluate(f, x):
    """Direct cosine sum at each original eigenvalue (no recurrence traces)."""
    vals=[]
    for a in range(0,len(x),2048):
        angle = np.arccos(x[a:a+2048])
        vals.append(f @ np.cos(np.arange(N)[:,None]*angle))
    return np.concatenate(vals,axis=1)


def band_powers(d, windows, center):
    e = d['eig']-d['shift']
    w = windows[:,:,None,:]*d['weight'][None,:,:,:]
    delta = e[None,:,None,:]-center[...,None]
    moments=[]
    for j in range(5):
        moments.append(w.sum(axis=-1))
        if j<4:
            w *= delta
    return np.stack(moments,axis=-1)


def independent(d):
    s=spec(d)
    x=(d['eig']-s.mid)/s.half
    assert peak(x)<.850001
    f=np.polynomial.chebyshev.chebval(x,s.coef)
    q=np.einsum('sli,si->sl',d['weight'],f)
    return x,f,q


def case(args):
    paths,out=args
    atoms=[dict(np.load(p)) for p in paths]
    ss=[spec(d) for d in atoms]
    cs=cell(ss)
    system,flag=str(atoms[0]['system']),str(atoms[0]['flag'])
    target=sum(float(d['valence']) for d in atoms)
    reverse=replace(cs,traces=cs.traces[::-1,::-1])
    gauge=.125
    lifted=replace(cs,mid=cs.mid+gauge,mu=cs.mu+gauge)
    common=dict(system=system,ccor=flag,grid=int(atoms[0]['n']))
    site_checks=[]; cells=[]; bins=[]; sharp=[]
    profiles=[dict(np.load(out/'profiles'/p.name)) for p in paths]
    policies={k:choose(cs,k) for k in POLICIES}
    filters={k:partition(cs,u) for k,u in policies.items()}
    full=np.concatenate(list(filters.values()))
    # Form the directly evaluated filter values once per material, since all
    # sites share the eigenvalues but have different projected weights.
    x,f,r=independent(atoms[0])
    tab=np.stack([evaluate(full,v) for v in x],axis=1)
    references=[]
    for d in atoms:
        assert np.array_equal(d['eig'],atoms[0]['eig'])
        _,_,r=independent(d)
        assert peak(r-d['reference']@d['dr']) < 1.e-11
        references.append(r)
    pos=0
    for policy,edges in policies.items():
        co=filters[policy]
        rev=choose(reverse,policy)
        lifted_edges=choose(lifted,policy)
        assert np.array_equal(edges,rev) and np.array_equal(edges,lifted_edges)
        co_shift=partition(lifted,lifted_edges)
        length=len(co)
        win=tab[pos:pos+length]
        pos+=length
        tag=dict(**common,policy=policy,windows=length)
        # Hard bins are an offline comparison only. They keep exactly the
        # same Jackson occupations, merely assigning them to a single bin.
        hard=(np.searchsorted(edges,x)[None,:,:]==np.arange(length)[:,None,None])*f
        pop=[];ym=[];leak=0.
        for d,s,base,p,ref in zip(atoms,ss,references,profiles,paths):
            slot=d['enu'] if policy=='fixed' or (policy=='gap' and len(edges)==0) else None
            nu,q=project(s,co,d['shift'],slot)
            local=band_powers(d,win,nu)
            fixed=d['enu']
            single=products(s.traces,s.coef[None,:],s.half,s.mid-d['shift']-fixed)[0]
            centered=translate(q,nu-fixed).sum(axis=0)
            moment_diff=peak(centered-single)
            direct_diff=peak(q-local)
            # Every retained order has to combine to the original shell moments.
            second=project(s,co,d['shift'],slot,order=2)[1]
            second404=products(s.traces[...,:N+2],co,s.half,s.mid-d['shift']-nu,2)
            diff404=max(peak(second-q[...,:3]),peak(second404-second))
            rotated=replace(s,traces=s.traces[::-1])
            rnu,rq=project(rotated,co,d['shift'],slot[::-1] if slot is not None else None)
            shift=replace(s,mid=s.mid+gauge,mu=s.mu+gauge)
            snu,sq=project(shift,co_shift,d['shift']+gauge,slot)
            symmetry=peak(rq-q[:,::-1])
            gauge_err=peak(sq-q)
            B=q[...,np.add.outer(np.arange(3),np.arange(3))]
            eigmin=np.min(np.linalg.eigvalsh(B))
            a=d['dr']
            ro=peak(np.stack([p[policy+str(deg)]@a-base for deg in (2,4)]))
            charge=q[...,0].sum(0)
            pop.append(charge.sum())
            ym.append((charge[0]-charge[1]).sum())
            moved=.5*np.einsum('wsi,sli->',abs(win-hard),d['weight'])
            leak+=moved
            name=str(d['site'])
            centroid=peak(q[...,1]) if slot is None else 0.
            results=dict(**tag,site=name,source=ref.parent.name,
                max_abs_x=peak(x),filter_min=win.min(),filter_max=win.max(),
                coefficient_sum_err=peak(co.sum(0)-s.coef),filter_sum_err=peak(win.sum(0)-f),
                direct_moment_err=direct_diff,recenter_sum_err=moment_diff,
                second404_err=diff404,spin_reverse_err=symmetry,gauge_err=gauge_err,
                center_gauge_Ry=peak(snu-nu),center_reverse_Ry=peak(rnu-nu[:,::-1]),
                min_hankel_eig=eigmin,centroid_first_moment=centroid,shell_pop_err=ro,
                transferred_across_edges_e=moved,min_window_pop=q[...,0].min())
            site_checks.append(results)
            if max(direct_diff,moment_diff,diff404,symmetry,gauge_err,ro,centroid,
                   -win.min(),win.max()-1,-eigmin,results['coefficient_sum_err'],results['filter_sum_err'])>=1.e-11:
                raise ArithmeticError(results)
            for iw,isp,l in product(range(length),range(2),range(3)):
                v=q[iw,isp,l]
                bins.append(dict(**tag,site=name,spin=('up','down')[isp],shell='spd'[l],
                    window=iw+1,center_minus_mu_eV=(nu[iw,isp,l]+d['shift']-s.mu)*RY,
                    population=v[0],q1=v[1],q2=v[2],q3=v[3],q4=v[4]))
            if policy in ('gap','moment4') and length>1:
                raw=band_powers(d,hard,np.zeros_like(nu))
                if raw[...,0].min()<=1.e-12:
                    sharp.append(dict(**tag,site=name,valid=False,order='',hard_L1='',soft_L1='',profile_diff_e=''))
                else:
                    exact_center=raw[...,1]/raw[...,0]
                    vals=fields(d,exact_center,band_powers(d,hard,exact_center))
                    for order,rho in zip((2,4),vals):
                        b=p[policy+str(order)]
                        sharp.append(dict(**tag,site=name,valid=True,order=order,
                            hard_L1=metrics(d,rho)['L1_e'],soft_L1=metrics(d,b[None])['L1_e'],
                            profile_diff_e=(abs((rho.sum(0)-b).sum(1))@a).sum()))
        orig_spin=sum((u[0]-u[1]).sum() for u in references)
        electron_error=abs(sum(pop)-target)
        spin_error=abs(sum(ym)-orig_spin)
        assert max(electron_error,spin_error) < 1.e-11
        partner=0.
        if system=='MnTe':
            for order in [2,4]:
                vv=[p[policy+str(order)] for p in profiles]
                for i in [0,2]:
                    partner=max(partner,(abs(vv[i]-vv[i+1][::-1])@atoms[i]['dr']).sum())
            assert max(partner,abs(ym[0]+ym[1]),abs(sum(ym)),max(abs(np.array(ym[2:]))))<5.e-9
        cells.append(dict(**tag,cuts_eV=' '.join(f'{z:.8f}' for z in (edges-cs.xf)*cs.half*RY),
                           N_e=sum(pop),cell_moment_muB=sum(ym),charge_err_e=electron_error,
                           moment_err_muB=spin_error,partner_L1=partner,
                           edge_redistribution_e=leak,edge_fraction=leak/target))
    return site_checks,cells,bins,sharp


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=1)
    ap.add_argument('--output',type=Path,default=ROOT)
    a=ap.parse_args()
    allrows=[[],[],[],[]]
    todo=[(v,a.output) for v in datasets().values()]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for ans in pool.map(case,todo):
            for r,s in zip(allrows,ans):
                r.extend(s)
    for name,rows in zip(('audit','cells','moments','sharp'),allrows):
        write(a.output/(name+'.csv'),rows)
        print(name,len(rows))
    assert len(todo)==30 and len(allrows[0])==360
    print('PASS 40 sites and frozen states, 9 policies')

if __name__=='__main__':
    main()
