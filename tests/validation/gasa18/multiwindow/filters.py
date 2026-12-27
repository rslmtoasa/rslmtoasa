"""Frozen generalized ASA energy filters. All energies are in Ry.
This module has no access to eigenvalues, eigenvectors or the radial reference.
"""
from dataclasses import dataclass
from math import comb, fsum
import numpy as np
from scipy.fft import dct

RY = 13.605703976
KT = .0258519998 / RY
N = 402
NT = N+4
LABELS = ('up', 'dn')


@dataclass(frozen=True)
class Spectrum:
    mid: float
    half: float
    mu: float
    coef: np.ndarray
    traces: np.ndarray

    def __post_init__(self):
        if (not np.isfinite([self.mid, self.half, self.mu]).all()
                or self.traces.ndim == 0 or self.traces.shape[-1] != NT
                or self.half <= 0 or self.coef.shape != (N,)
                or np.any(self.traces[..., 0] < 0) or self.traces[..., 0].sum() <= 0
                or not np.isfinite(self.traces).all() or not np.isfinite(self.coef).all()
                or not abs(self.mu-self.mid) < self.half):
            raise ValueError('Invalid lld=200 spectral data')

    @property
    def xf(self):
        return (self.mu-self.mid)/self.half


def jackson():
    k = np.arange(N)
    d = np.pi/(N+1)
    return ((N+1-k)*np.cos(k*d)+np.sin(k*d)/np.tan(d))/(N+1)


def prefix(spec, x):
    """Apply Jackson once to the thermal occupation restricted below x."""
    j = np.arange(-80, 81)
    w = .125/np.cosh(.25*j)**2
    t = np.minimum(x, spec.xf+.5*j*KT/spec.half)
    theta = np.arccos(np.clip(t, -1, 1))
    c = np.empty(N)
    k = np.arange(1, N)
    c[0] = w @ (1-theta/np.pi)
    c[1:] = -2*(w @ np.sin(theta[:, None]*k))/(np.pi*k)
    return c*jackson()


def partition(spec, cuts):
    """cuts are interior edges in normalized energy. Outer windows keep all tails."""
    edges = np.r_[-1., cuts, 1.]
    if not np.all(np.diff(edges) > 0):
        raise ValueError('Expected ordered interior cuts')
    if np.max(abs(prefix(spec, 1.)-spec.coef)) > 1.e-11:
        raise ValueError('Occupation does not match 402-term native Jackson at 300 K')
    cumul = np.stack([np.zeros(N)]+[prefix(spec, x) for x in edges[1:-1]]+[spec.coef])
    return np.diff(cumul, axis=0)


def cell_trace(spec):
    """Sum channels reproducibly under site and global spin permutations."""
    return np.array([fsum(row) for row in spec.traces.reshape(-1,NT).T])


def projected_grid(spec, samples=8192):
    """Unit-mass Jackson trace density, sampled uniformly in angle."""
    total = cell_trace(spec)
    ang = np.pi*(np.arange(samples)+.5)/samples
    x = -np.cos(ang)
    raw = dct(jackson()*total[:N]/total[0], type=3, n=samples)[::-1]
    if raw.min() < -1.e-10 or abs(raw.mean()-1) > 1.e-11:
        raise ValueError('Invalid total Jackson spectral measure')
    return x, 2*raw/(np.pi*np.sin(ang)), np.cumsum(raw)/samples


def choose(spec, policy='gap', *, floor=1.e-3, widths=6, samples=8192, cap=8):
    """Choose shared scaled edges from the cell trace alone.
    A broad valley must have non-negligible occupied weight on each side.
    The default policy makes no cut in a connected band.
    """
    if policy in ('fixed', 'centroid'):
        return np.empty(0)
    x, height, cum = projected_grid(spec, samples)
    nf = float(np.interp(spec.xf, x, cum))
    if policy.startswith('moment'):
        return minimize_fourth(spec, int(policy[6:]))
    if policy.startswith('equal'):
        number = int(policy[5:])
        if number < 2:
            raise ValueError('Need at least two windows')
        low = np.interp(.001*nf, cum, x)
        return np.linspace(low, spec.xf, number+1)[1:-1]
    if policy != 'gap':
        raise ValueError('Unknown policy')
    edge = np.flatnonzero(np.diff(np.r_[False, (height < floor) & (x < spec.xf), False]))
    eligible = []
    for i, j in edge.reshape(-1, 2):
        if (j-i)*(N+1) < widths*samples:
            continue
        k = (i+j-1)//2
        if min(cum[k], nf-cum[k]) >= .01*nf:
            eligible.append((j-i, k))
    selected = []
    for _, k in sorted(eligible, key=lambda v: (-v[0], v[1])):
        if len(selected) < cap-1 and all(abs(cum[k]-cum[t]) >= .01*nf for t in selected):
            selected.append(k)
    return x[sorted(selected)]


def products(traces, filters, half, offset, order=4):
    """Contract T_n traces with (offset + half*x)^j times the window occupation."""
    if order not in (2, 4) or traces.shape[-1] < N+order:
        raise ValueError('Incomplete polynomial trace')
    shape = (len(filters),)+traces.shape[:-1]
    coeff = np.broadcast_to(filters.reshape((len(filters),)+(1,)*(len(shape)-1)+(N,)), shape+(N,))
    shift = np.broadcast_to(offset, shape)[..., None]
    q = np.empty(shape+(order+1,))
    for k in range(order+1):
        q[..., k] = np.einsum('w...t,...t->w...', coeff, traces[..., :N+k])
        if k < order:
            nxt = np.zeros(shape+(N+k+1,))
            nxt[..., :-1] = shift*coeff
            nxt[..., 1:] += .5*half*coeff
            nxt[..., 1] += .5*half*coeff[..., 0]
            nxt[..., :-2] += .5*half*coeff[..., 1:]
            coeff = nxt
    return q


def translate(q, delta):
    """Translate moments using old expansion center minus new center."""
    return np.stack([sum(comb(j, k)*q[..., k]*delta**(j-k) for k in range(j+1))
                     for j in range(q.shape[-1])], axis=-1)


def project(spec, filters, shift, enu=None, order=4):
    """Local expansion energies and unnormalized centered power moments."""
    if not np.isfinite(shift) or (enu is not None and not np.isfinite(enu).all()):
        raise ValueError('Invalid local energy reference')
    if (filters.ndim != 2 or filters.shape[1] != N or not np.isfinite(filters).all()
            or max(abs(filters.sum(0)-spec.coef)) > 1.e-11):
        raise ValueError('Invalid window coefficients')
    base = spec.mid-shift
    raw = products(spec.traces, filters, spec.half, 0., order)
    if np.min(raw[..., 0]) <= 1.e-12:
        raise ValueError('Numerically empty shell window. Merge with its neighbor before centering.')
    if enu is None:
        center = base+raw[..., 1]/raw[..., 0]
    else:
        center = np.broadcast_to(enu, raw.shape[:-1]).copy()
    q = products(spec.traces, filters, spec.half, base-center, order)
    return center, q


def minimize_fourth(spec, count, stride=1):
    """Least total within-window fourth central moment on an angular grid.

    For each contiguous bin, integrate the actual window polynomial on
    the cell trace. Use a single cell centroid for the partition objective.
    Local radial expansions still use the spin and shell centroids.
    """
    if count < 2 or stride < 1:
        raise ValueError('Invalid window count or grid stride')
    t = np.arange(1,N+1,stride)*np.pi/(N+1)
    x = -np.cos(t)
    x = x[(x < spec.xf) & (x > -.90)]
    total = cell_trace(spec)
    # Most candidates lie fully below the 300 K transition.
    cut = np.minimum(x,spec.xf)
    theta = np.arccos(cut)
    k = np.arange(1,N)
    coef = np.column_stack((1-theta/np.pi,-2*np.sin(theta[:,None]*k)/(np.pi*k)))*jackson()
    for i in np.flatnonzero(cut > spec.xf-40*KT/spec.half):
        coef[i] = prefix(spec,cut[i])
    g = np.vstack([np.zeros(N),coef,spec.coef])
    m = products(total,g,1.,0.)
    i,j = np.triu_indices(len(m),k=1)
    a,b,c,d,e = (m[j]-m[i]).T
    good = a >= .001*m[-1,0]
    u = b[good]/a[good]
    cost = np.full((len(m),len(m)),np.inf)
    cost[i[good],j[good]] = e[good]-4*u*d[good]+6*u*u*c[good]-3*u**4*a[good]
    if np.min(cost) < -1.e-11:
        raise ArithmeticError('Invalid fourth central moment')
    scores = np.full(len(m),np.inf)
    scores[0] = 0
    parent = []
    for _ in range(count):
        options = cost+scores[:,None]
        parent.append(np.argmin(options,axis=0))
        scores = np.min(options,axis=0)
    if not np.isfinite(scores[-1]):
        raise ValueError('Too few nonempty bins for requested count')
    idx = len(m)-1
    path = []
    for row in parent[:0:-1]:
        idx = row[idx]
        path.append(x[idx-1])
    return np.array(path[::-1])
