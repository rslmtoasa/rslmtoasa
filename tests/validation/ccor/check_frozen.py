"""Catch truncated three-center paths, wrong phases, double VMAD and accepted bad metrics.

Run check_frozen.py DRIVER. See archive.py for the optional material checks.
"""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


def run(exe, header, arrays, paths=(), reject=None):
    with tempfile.TemporaryDirectory() as work:
        with open(Path(work, "input.bin"), "wb") as stream:
            for x in arrays:
                dtype = np.complex128 if np.iscomplexobj(x) else np.float64
                stream.write(np.asarray(x, dtype=dtype).tobytes(order="F"))
        lines = [header, *(str(p.resolve()) for p in paths)]
        r = subprocess.run([exe], cwd=work, input="\n".join(lines)+"\n", text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if reject:
            if not r.returncode or reject not in r.stdout:
                raise AssertionError(f"Expected rejection: {reject}\n{r.stdout}")
            return
        if r.returncode or "namelist read value mismatch" in r.stdout:
            raise RuntimeError(r.stdout)
        return Path(work, "output.bin").read_bytes()


def overlap(exe, w0, d, a0, a1, a2, s, sd, left):
    data = run(exe, f"overlap {len(d)} {len(a2)} {w0}",
               [d, a0, a1, a2, s, sd, left, left.conj().T])
    return np.frombuffer(data, complex).reshape(2, len(d), len(d)).transpose(0, 2, 1)


def scalar(exe, files, w0, alpha, adot, s, sd, delta=0., reject=None):
    n = len(s)
    lmax = round(np.sqrt(n // len(files))) - 1
    arrays = [delta, s, sd]
    for a, ad in zip(alpha, adot, strict=True):
        arrays.extend([a[np.arange(lmax+1)**2], ad])
    data = run(exe, f"scalar {n} {lmax} {w0}", arrays, files, reject)
    if not reject:
        vmt = np.frombuffer(data, float, count=1)[0]
        blocks = np.frombuffer(data, complex, offset=8).reshape(9, n, n).transpose(0, 2, 1)
        return (vmt, *blocks)


def solve(exe, pairs, reject=False):
    h, o = (np.stack(x, axis=2).astype(complex) for x in zip(*pairs))
    n, _, m = h.shape
    data = run(exe, f"solve {n} {m} 1", [h, o],
               reject="not positive definite for generalized eigensolution" if reject else None)
    if not reject:
        e = np.frombuffer(data, float, count=n*m).reshape(m, n)
        c = np.frombuffer(data, complex, offset=8*n*m).reshape(m, n, n).transpose(0, 2, 1)
        return e, c


def check(err, limit, name):
    if not np.isfinite(err) or err > limit:
        raise AssertionError(f"{name}: {err} exceeds {limit}")
    return err


def relative(x, ref, name, limit=1.e-11):
    return check(np.linalg.norm(x-ref)/max(1., np.linalg.norm(ref)), limit, name)


def quick(exe):
    # Hand-summed directed paths. 1-4 and 2-3 have no direct bonds.
    d = np.array([-1., 2., 1., -2.])
    a0 = np.arange(1., 5.)
    worst = 0.
    for z in [0, 1, 1j, -1, -1j]:
        s = np.array([[0, 1, 2, 0], [0, 0, 0, -1], [0, 0, 0, 3*z], [0, 0, 0, 0]], complex)
        s += s.conj().T
        k2, k3 = overlap(exe, 2., d, a0, np.zeros(4), [1, 2, -1, 3], s, 0*s, s)
        expected = np.diag([-2, 16, 31 if z else 4, -28 if z else 8]).astype(complex)
        # D1 D4 = +2, multiplying the path sum -2-6z.
        expected[0, 3] = -4-12*z
        expected[1, 2] = 4-18*np.conj(z)
        expected[3, 0], expected[2, 1] = expected[0, 3].conj(), expected[1, 2].conj()
        worst = max(worst, relative(k3, expected, "K3 paths", 1.e-14),
                    relative(k2, np.diag(d*d*a0), "A0 onsite", 1.e-14))
    print("four-site open/wrapped error", worst)
    solve(exe, [(s, np.diag([1, 1, 1, -1]))], reject=True)

    # Unequal sites, negative width and a complex hopping. Exercise predls
    # and both raw surface references, including a missing endpoint.
    with tempfile.TemporaryDirectory() as tmp:
        files = [Path(tmp, f"site{i}.nml") for i in range(2)]
        for i, path in enumerate(files):
            path.write_text(f"""&par
 lmax=2, ws_r=1, vmad={0.03*i}, vrmax={-0.2-0.1*i},0,
 pl=6*2., c=6*0.1, enu=6*0.1, ppar=6*2.,
 srdel={0.16*(-1)**i},5*0.12, qpar=6*0.
/\n""")
        s = np.zeros((18, 18), complex)
        s[0, 9], s[9, 0] = 0.2j, -0.2j
        args = (exe, files, 1., np.zeros((2, 9)), np.full((2, 9), .01), s, .1*s)
        v, hb, _, _, _, _, _, h, o, _ = scalar(*args)
        check(abs(hb[0, 9]+.00512j), 1.e-14, "signed width")
        check(abs(v+.25), 1.e-14, "surface average")
        *_, hg, og, _ = scalar(*args, delta=.125)
        relative(hg, h+.125*o, "energy shift", 1.e-13)
        relative(og, o, "shifted metric", 1.e-13)
        solve(exe, [(h, o)])
        files[0].write_text(files[0].read_text().replace("vrmax=-0.2,0,", ""))
        scalar(*args, reject="potential%vrmax is zero/unset")


if __name__ == "__main__":
    driver = Path(sys.argv[1]).resolve()
    quick(driver)
