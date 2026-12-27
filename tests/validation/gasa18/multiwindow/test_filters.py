"""Independent manufactured pencils and analytic occupation integrals. Run with Python and NumPy/SciPy."""
from dataclasses import replace
import numpy as np
import filters as f

N, NT = 402, 406
MID, HALF, MU = -.25, .875, .125


def norm(a):
    return float(np.max(np.abs(a)))


def window_integrals(cuts):
    # Integrate cos(m*theta) over each occupied intersection directly, including
    # the 300 K thermal quadrature. No cumulative occupation is subtracted.
    t = np.arange(-80,81)*.5
    w = .125/np.cosh(t/2)**2
    limits = (MU+.0258519998/13.605703976*t-MID)/HALF
    k = np.arange(1,N)
    a = np.pi/(N+1)
    damping = (1-k/(N+1))*np.cos(k*a)+np.sin(k*a)/(np.tan(a)*(N+1))
    edges = np.r_[-1.,cuts,1.]
    values = []
    for lo,hi in zip(edges[:-1],edges[1:]):
        left = np.arccos(np.clip(limits,lo,hi))
        right = np.arccos(lo)
        terms = (np.sin(k*right)-np.sin(np.outer(left,k)))/k
        values.append(np.r_[w@(right-left),2*damping*(w@terms)]/np.pi)
    return np.array(values)


def pencil(split):
    # Two spin blocks, two independent spd sites, and 32 equally weighted cells.
    k = 32
    size = 18
    rng = np.random.default_rng(20261227)
    shape = (2,k,size)
    u = np.linalg.qr(rng.normal(size=shape+(size,)))[0]
    v = np.linalg.qr(rng.normal(size=shape+(size,)))[0]
    def adj(m):
        return np.swapaxes(m,-1,-2)
    def mat(q,x):
        return (q*x[...,None,:])@adj(q)
    ranges = [(-.81,-.61),(-.34,-.12),(.10,.82)] if split else [(-.81,.82)]
    x = np.concatenate([np.linspace(a,b,np.prod(shape)//len(ranges)) for a,b in ranges])
    x = rng.permutation(x).reshape(shape)
    lam = np.linspace(.35,1.65,size)
    S = mat(v,np.sqrt(lam))
    O = S@S
    H = S@mat(u,MID+HALF*x)@S
    assert norm(H@O-O@H)>.01 and np.linalg.eigvalsh(O).min()>.34
    # A = O^-1 H in the original coordinates. Transform each recurrence
    # diagonal back to the symmetric orthogonal representation for tracing.
    A = (np.linalg.solve(O,H)-MID*np.eye(size))/HALF
    old = mat(v,1/np.sqrt(lam))
    new = A@old
    traces = np.empty((2,2,3,NT))
    for j in range(NT):
        diag = np.diagonal(S@old,axis1=-2,axis2=-1).mean(axis=1).reshape(2,2,9)
        traces[...,j] = np.add.reduceat(diag,[0,1,4],axis=2).transpose(1,0,2)
        old,new = new,2*A@new-old
    # Spectral check via the known eigenstates, independently of the recursion.
    W = np.add.reduceat(u.reshape(2,k,2,9,size)**2,[0,1,4],axis=3)
    W = W.transpose(2,0,3,1,4).reshape(2,2,3,-1)/k
    x = x.reshape(2,-1)
    cosines = np.cos(np.arccos(x)[...,None]*np.arange(NT))
    err = norm(traces-W@cosines)
    assert err<1e-11 and norm(traces[...,0]-[1,3,5])<1e-12
    print('trace error',err)
    return f.Spectrum(MID,HALF,MU,window_integrals([])[0],traces),x,W,cosines[...,:N]


def verify(split):
    spec,x,W,T = pencil(split)
    cuts = f.choose(spec)
    if split:
        assert len(cuts)==2 and -.61<cuts[0]<-.34 and -.12<cuts[1]<.10
        assert len(f.choose(spec,cap=2))==1
    else:
        assert len(cuts)==0
    print('automatic scaled cuts',cuts)
    np.testing.assert_array_equal(cuts,f.choose(replace(spec,traces=spec.traces[::-1,::-1])))
    single = f.partition(spec,[])
    np.testing.assert_array_equal(single[0],spec.coef)
    enu = MID+np.linspace(-.4,.17,6).reshape(2,3)
    worst = np.zeros(3)
    # Additional cuts inside a band and inside the thermal transition.
    for edges in (cuts,[],[-.70,-.25,.20,spec.xf-.003],f.choose(spec,'equal4')):
        filt = f.partition(spec,edges)
        expected = window_integrals(edges)
        assert norm(filt-expected)<1e-13 and norm(filt.sum(0)-spec.coef)<1e-13
        window = np.einsum('sbn,wn->wsb',T,expected)
        assert window.min()>-1e-11 and norm(window.sum(0)-T@spec.coef)<1e-11
        for site,shift in enumerate([.03125,-.078125]):
            sp = replace(spec,traces=spec.traces[site])
            weights = W[site][None]*window[:,:,None,:]
            E = MID+HALF*x[:,None,:]-shift
            centroid = (E*weights).sum(-1)/weights.sum(-1)
            for order in [2,4]:
                _,full = f.project(sp,single,shift,enu,order)
                fixed = f.project(sp,filt,shift,enu,order)[1]
                c,q = f.project(sp,filt,shift,order=order)
                direct = np.stack([(weights*(E-centroid[...,None])**j).sum(-1)
                                   for j in range(order+1)],axis=-1)
                assert norm(c-centroid)<1e-11 and norm(q[...,1])<1e-11
                back = f.translate(q,c-enu)
                assert norm(back-fixed)<1e-11
                moved = replace(sp,mid=MID+.75,mu=MU+.75)
                c2,q2 = f.project(moved,f.partition(moved,edges),shift+.75,order=order)
                assert max(norm(c2-c),norm(q2-q))<1e-11
                population = np.einsum('slb,sb->sl',W[site],T@spec.coef)
                worst = np.maximum(worst,[norm(q-direct),norm(back.sum(0)-full[0]),
                                          norm(q[...,0].sum(0)-population)])
    print('direct moment, translated sum, population errors',worst)
    assert norm(worst)<1e-11
    return spec


def invalid(spec):
    def reject(call,*args,**kwargs):
        try:
            call(*args,**kwargs)
        except ValueError:
            return 1
        raise AssertionError(f'{call.__name__} accepted invalid input')
    bad = 0
    for kwargs in [dict(half=np.inf),dict(half=0.),dict(mu=np.nan),dict(mid=MU-HALF),
                   dict(coef=spec.coef[:-1]),dict(traces=spec.traces[...,:-1]),
                   dict(traces=np.zeros_like(spec.traces)),dict(traces=-spec.traces)]:
        bad += reject(replace,spec,**kwargs)
    for cuts in [[-1.],[1.],[.1,.05],[.2,.2],[np.nan]]:
        bad += reject(f.partition,spec,cuts)
    bad += reject(f.partition,replace(spec,coef=spec.coef*.75),[])
    bad += reject(f.choose,spec,'unknown')
    filt = f.partition(spec,f.choose(spec))
    bad += reject(f.products,spec.traces[...,:-1],filt,HALF,0.,4)
    bad += reject(f.products,spec.traces,filt,HALF,0.,3)
    bad += reject(f.project,spec,filt,.0,enu=np.nan)
    bad += reject(f.project,spec,filt,np.inf)
    bad += reject(f.project,spec,filt[:-1],.0)
    empty = np.vstack([np.zeros(N),filt])
    bad += reject(f.project,spec,empty,.0)
    for fraction in [0.,1.e-14]:
        thin = spec.traces.copy()
        thin[0,0,0] *= fraction
        bad += reject(f.project,replace(spec,traces=thin),filt,.0)
    thin = spec.traces.copy()
    thin[0,0,0] *= 1.e-7
    c,q = f.project(replace(spec,traces=thin),filt,.0)
    c0,q0 = f.project(spec,filt,.0)
    assert norm(c-c0)<1e-11 and norm(1e7*q[:,0,0,0]-q0[:,0,0,0])<1e-11
    print('rejected invalid cases',bad)


if __name__=='__main__':
    assert __debug__ and f.N==N and f.NT==NT
    invalid(verify(True))
    verify(False)
    print('PASS generalized 18-orbital pencils, two spins, lld=200')
