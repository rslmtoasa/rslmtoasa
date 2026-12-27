"""Scalar-relativistic radial Taylor series, in Ry and bohr, with normalized density coefficients."""
import ctypes as ct
import os
import subprocess
from pathlib import Path
from functools import lru_cache
from tempfile import TemporaryDirectory
import numpy as np
from scipy.interpolate import make_interp_spline

HERE = Path(__file__).resolve().parent

@lru_cache(None)
def _operator():
    # Load a temporary shared object, then remove the on-disk copy.
    with TemporaryDirectory(dir=HERE) as work:
        out=Path(work)/'local.so'
        subprocess.run([os.environ.get('CC','cc'),'-std=c11','-O3','-fPIC','-shared',
                        str(HERE/'powers.c'),'-o',str(out),'-lm'],check=True)
        op=ct.CDLL(str(out)).expand
    op.restype=ct.c_int
    op.argtypes=[ct.c_int]*3+[ct.c_double]*3+[ct.c_void_p]*7
    return op

def expand(d,spin,l,z,n=6,refine=8,depth=18,order=5):
    """Power coefficients for one spin and shell, including the 0th order."""
    r,a,b,enu,dr=[d[t] for t in ('r','a','b','enu','dr')]
    r=np.asarray(r); a=float(a); b=float(b)
    V=np.asarray(d['V'][spin]); E=float(enu[spin,l])
    c=float(d.get('c',274.074))
    dr=np.ascontiguousarray(dr,dtype=np.float64)
    assert len(r)%2 and r[0]==0. and len(r)==len(V)==len(dr)
    assert np.max(abs(b*np.expm1(a*np.arange(len(r)))-r))<1e-10
    sw=np.full(len(r),2.); sw[1::2]=4.; sw[[0,-1]]=1.
    assert np.max(abs(sw*a*(r+b)/3-dr))<2.e-14
    assert 0<=n<=32 and 0<=l<=2 and spin in (0,1) and refine>0 and z>0
    knots=np.log(r[1:])
    edges=np.r_[knots[0]-depth*np.log(2.),knots]
    width=np.diff(edges)
    count=np.ceil(width/.045).astype(int)*refine
    stops=np.cumsum(count,dtype=np.int32)
    step=np.repeat(width/count,count)
    # Construct half-steps by local interval. Keep the native radial knots exact.
    indices=np.repeat(np.arange(len(width)),2*count)
    half_steps=np.arange(len(indices))-np.repeat(2*(stops-count),2*count)
    radius=np.r_[np.exp(edges[indices]+half_steps*width[indices]/(2*count[indices])),r[-1]]
    radius[2*stops]=r[1:]
    curve=make_interp_spline(np.arange(1,len(r)),V[1:],k=order)
    v=curve(np.log1p(radius/b)/a)
    v[2*stops]=V[1:]
    rho=np.empty((n+1,len(r)),dtype=float)
    norm=np.empty(n+1,dtype=float)
    arrays=[stops,step,radius,v,dr,rho,norm]
    assert stops.dtype==np.int32 and all(t.dtype==np.float64 for t in arrays[1:])
    assert all(t.flags.c_contiguous for t in arrays)
    status=_operator()(n,len(r),l,c,z,E,*(t.ctypes.data for t in arrays))
    if status or not np.isfinite(rho).all() or not np.isfinite(norm).all():
        raise FloatingPointError('radial power series failed at status '+str(status))
    return rho,norm

def material(d,z,n=6,refine=8,**extra):
    co=np.empty((2,3,n+1,len(d['r'])))
    norm=np.empty((2,3,n+1))
    for s in range(2):
        for l in range(3):
            co[s,l],norm[s,l]=expand(d,s,l,z,n,refine,**extra)
    return co,norm
