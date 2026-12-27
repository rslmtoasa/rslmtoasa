"""Exhaustive four-window selection and independent band-sum checks on two pencils."""
from dataclasses import replace
from itertools import combinations
import numpy as np
import filters as f
from test_filters import N, NT, norm, pencil, window_integrals


def exhaustive(s, x, weights, basis):
    grid = -np.cos(np.arange(1, N+1, 8)*np.pi/(N+1))
    grid = grid[(-.9 < grid) & (grid < s.xf)]
    # Evaluate analytic interval integrals directly on all bands. Tabulate
    # centered fourth powers without recursion traces or moment translation.
    bins = (basis @ window_integrals(grid).T)*weights.sum((0, 2))[..., None]
    floor = .001*bins.sum()
    last = len(grid)+1
    cost = np.full((last+1, last+1), np.inf)
    for i, j in combinations(range(last+1), 2):
        w = bins[..., i:j].sum(-1)
        if w.sum() >= floor:
            center = (w*x).sum()/w.sum()
            cost[i, j] = (w*(x-center)**4).sum()
    scores = sorted((cost[0,a]+cost[a,b]+cost[b,c]+cost[c,last], (a,b,c))
                    for a,b,c in combinations(range(1,last), 3))
    valid = sum(np.isfinite(value) for value,_ in scores)
    assert 0 < valid < len(scores) and scores[1][0]-scores[0][0] > 1.e-11
    best = grid[np.array(scores[0][1])-1]
    np.testing.assert_array_equal(best, f.minimize_fourth(s, 4, stride=8))
    print('stride 8, feasible/total', valid, len(scores), 'minimum', scores[0][0], 'cuts', best)
    return scores[0][0]


def verify(split):
    s,x,W,T = pencil(split)
    coarse = exhaustive(s, x, W, T)
    edges = f.choose(s, 'moment4')
    assert len(edges)==3 and np.all(np.diff(edges)>0)
    for changed in [replace(s, mid=s.mid+.75, mu=s.mu+.75),
                    replace(s, traces=s.traces[::-1]), replace(s, traces=s.traces[:,::-1]),
                    replace(s, traces=2*s.traces)]:
        np.testing.assert_array_equal(edges, f.choose(changed, 'moment4'))
    fil = f.partition(s, edges)
    independent = window_integrals(edges)
    assert max(norm(fil-independent), norm(fil.sum(0)-s.coef)) < 1.e-13
    bins = (T @ independent.T).transpose(2,0,1)
    w = bins*W.sum((0,2))
    pop = w.sum((1,2))
    assert pop.min() >= .001*pop.sum()
    center = (w*x).sum((1,2))/pop
    value = (w*(x-center[:,None,None])**4).sum()
    assert 0 <= value <= coarse+1.e-11
    worst = 0.
    for i,shift in enumerate([.03125,-.078125]):
        site = replace(s, traces=s.traces[i])
        p = bins[:,:,None,:]*W[i]
        energy = s.mid-shift+s.half*x[:,None,:]
        mu = (p*energy).sum(-1)/p.sum(-1)
        direct = np.stack([(p*(energy-mu[...,None])**k).sum(-1) for k in range(5)], -1)
        for order in [2,4]:
            nu,m = f.project(site,fil,shift,order=order)
            worst = max(worst, norm(nu-mu), norm(m-direct[...,:order+1]))
    assert worst < 1.e-11
    print('stride 1 objective', value, 'cuts', edges, 'max contraction or center error', worst)


if __name__=='__main__':
    assert __debug__ and f.N==N==402 and f.NT==NT==406
    verify(True)
    verify(False)
    print('PASS four-window selector on three-island and connected spectra')
