"""Regenerate the static unit-test oracles with NumPy and SciPy, outside CI.

Run python tests/validation/generalized_madelung_reference.py. No production
code or diagnostic scripts. Lattice vectors are rows here. Bare inverse bohr.
The pair contrast M(0)-M(r) is the potential at +1 for charges (+1,-1),
before multiplication by two for Ry. Check convergence on a second grid.
"""
import numpy as np
from scipy.special import erfc
from math import pi, sqrt


def contrast(b, r, scale):
    """Neutral direct sums. Inversion kills the odd multipoles, leaving
    a 1/R^3 tail. Midpoint Euler-Maclaurin gives successive powers
    h^(3-d+2k), h=1/(N+1/2), for centred boxes of half-width N.
    """
    d = len(b)
    ns = scale*np.array([12, 20, 32, 52, 84, 136])
    sums = []
    for n in ns:
        cells = np.indices((2*n+1,)*d).reshape(d, -1).T - n
        R = cells @ b
        dist = np.linalg.norm(R, axis=1)
        dist[dist == 0] = np.inf
        sums.append(np.sum(1/dist - 1/np.linalg.norm(R+r, axis=1)))
    h = (ns[0]+0.5)/(ns+0.5)
    return np.linalg.solve(np.column_stack([np.ones_like(h)] +
                           [h**(3-d+2*k) for k in range(len(ns)-1)]), sums)[0]


def bulk(b, r, scale):
    """Pure direct lattice sum, spherical screening w=erfc(x)+2x exp(-x²)/sqrt(pi).
    w(r/R)/r=1/r+O(r²), hence no finite self term. Subtract its cell
    average 3*pi*R²/V. Fourier coefficient at G != 0 differs from
    4*pi/(V G²) by pi/V*(2R²-4/G²)*exp(-G² R²/4), negligible here
    (Gmin R >= 2*pi*2.25). No reciprocal vectors or Ewald split.
    """
    s = np.linalg.svd(b, compute_uv=False)
    radius = scale*s.max()
    n = int(np.ceil((6.5*radius+np.linalg.norm(r))/s.min()))
    cells = np.indices((2*n+1,)*3).reshape(3, -1).T - n
    t = np.linalg.norm(cells @ b + r, axis=1)
    t = t[t > 0]
    u = t/radius
    return np.sum(erfc(u)/t + 2/(radius*sqrt(pi))*np.exp(-u*u)) - 3*pi*radius**2/abs(np.linalg.det(b))


def references(scale):
    for a, r in [(np.eye(3)*6, [3., 3., 3.]),
                 (np.array([[6., 1., -1.], [2., 5., 1.], [-1., 0., 4.]]), [1.3, 2.1, 2.7])]:
        for mask in range(8):
            b = a[[bool(mask & 2**i) for i in range(3)]]
            if mask == 0:
                yield -1/np.linalg.norm(r)
            elif mask == 7:
                yield bulk(b, 0, 2+scale/4)-bulk(b, r, 2+scale/4)
            else:
                yield contrast(b, r, scale)
    # Dimensionless cubic dimer and fcc(001) frozen matrices at alat=1.
    yield bulk(np.eye(3), 0, 2+scale/4)
    for n in (2, 4):
        b = np.array([[.5, .5, 0], [-.5, .5, 0], [0, 0, n/2]])
        # Probe 6 planar periods away. Nonzero harmonics decay as exp(-12*pi).
        z = 6/sqrt(2)
        diag = contrast(b[:2], [0, 0, z], scale+1) - 2*pi*z/.5
        for j in range(n):
            r = [.5*(j % 2), 0, j/2]
            yield diag - (contrast(b[:2], r, scale) if j else 0)
            yield bulk(b, r, 2+scale/4)


if __name__ == "__main__":
    base, fine = map(lambda scale: np.array(list(references(scale))), (1, 2))
    for value, delta in zip(fine, fine-base):
        print(f"{value:20.14f} {delta:+.3e}")
    assert np.max(abs(fine-base)) < 5e-11
