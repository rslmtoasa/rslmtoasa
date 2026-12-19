"""Compare the native scalar driver with the 19 Dec 2026 frozen NbIrTe4 archive.

Run archive.py DRIVER EXTRACTED_ARCHIVE_ROOT using the archive's requirements.
The archive stays outside the tree. No candidate output is used as a reference.
"""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh

from check_frozen import check, overlap, relative, run, scalar, solve


def primitives(data, k):
    # Monolayer blocks are packed by translation, bulk by directed pair.
    if "S_R" in data:
        phase = np.exp(2j*np.pi*(data["S_R"] @ k))
        return [np.einsum("r,rij->ij", phase, data[key]) for key in ("S", "Sdot")]
    keys = data["keys"]
    n = len(data["labels"])
    b = data["S"].shape[1]
    out = np.zeros((2, n, b, n, b), complex)
    for matrix, key in zip(out, ("S", "Sdot")):
        phase = np.exp(2j*np.pi*(keys[:, 2:] @ k))
        np.add.at(matrix.transpose(0, 2, 1, 3), tuple(keys[:, :2].T), phase[:, None, None]*data[key])
    return out.reshape(2, n*b, n*b)


def screening(exe, directory):
    # Each center file is one independent solve. Never fill the other rows
    # from different center files or periodize before contracting the head.
    for domain in sorted(directory.glob("*_solve*")):
        with np.load(domain/"periodic.npz") as data:
            adot, w0 = data["adot"], float(data["w0"])
        errors = []
        for file in sorted(domain.glob("center_*.npz")):
            with np.load(file) as z:
                s = np.hstack(z["S"]).astype(complex)
                ds = (z["Sdot"][0]-z["Sdot_fixed"][0]).astype(complex)
                ad = adot[z["keys"][:, 0]].ravel()
            n = len(ds)
            # Isolate just the alpha terms. Compare to an explicit full-domain
            # sum as well as the two independently solved derivatives.
            k2, k3 = overlap(exe, w0, np.ones(n), np.zeros(n), np.zeros(n),
                             w0**2*ad, s[:, :n], ds, s)
            relative(k3, w0**2*np.einsum("ik,k,jk->ij", s, ad, s.conj()), "alpha product")
            errors.append(check(np.max(abs(k2+k3))/w0**2, 1.e-11, "Sdot cancellation"))
        if len(errors) != len(adot):
            raise AssertionError("Incomplete finite screening domains")
        print(domain.name, "heads", len(errors), "max derivative error", max(errors))


def reference(diag, raw, blocks, name, summary):
    # Frozen oracle from generalized_scalar_diagnostic.py, including both
    # spin packings of the old SOC export. Its H0 is polynomial, in eV.
    matrices, ob, en, p, ry, v, occ, points = diag.load_material(name)
    n = len(ob)
    mono = name == "monolayer"
    idx = np.arange(2*n).reshape(len(raw["labels"]), 2, -1)[:, 0].ravel() if mono else np.arange(n)
    soc = raw["SOC_Ry"] if mono else raw["soc_cubic_eV"]/ry
    refs = []
    for label, k in points:
        h, k2, k3 = map(diag.herm, matrices(np.array(k)))
        h0, o0, a = diag.scalar_pencil(h, ob, en, p)
        phase = np.exp(2j*np.pi*(blocks["R"] @ k))
        pol, add = [(np.einsum("r,rij->ij", phase, blocks[key])/ry-soc)[np.ix_(idx, idx)]
                    for key in ("H0", "Hnew" if mono else "Htotal")]
        eye = np.eye(n)
        full = k2+k3
        pairs = [(pol, eye), (add, eye), (pol+v*full, eye), (h0, o0),
                 (h0+v*k2, o0+k2), (h0+v*full, o0+full)]
        spectra = np.array([eigvalsh(x, y) for x, y in pairs])
        point = summary[name]["points"][label]
        two, three = point["two_center"], point["plus_three_center"]
        archived = [point["HOH"], two["additive_HOH"], three["additive_HOH"],
                    point["generalized_ASA"], two["generalized"], three["generalized"]]
        for vals, record in zip(spectra, archived):
            for i, key in [(0, "min_eV"), (occ-1, "occupied_edge_eV"),
                           (occ, "unoccupied_edge_eV"), (-1, "max_eV")]:
                check(abs(vals[i]*ry-record[key]), 1.e-8, "archive spectrum "+key)
        refs.append((label, k, (v, h, a, h0, o0, k2, k3, *pairs[-1], pol), spectra))
    return refs, ry, occ


def slope(exe, rows, h0, o0, v, k, e, c, ry):
    # Isolated lowest Gamma state. Reject degeneracy instead of selecting
    # an arbitrary vector in a degenerate eigenspace.
    if e[1]-e[0] < 1.e-8:
        raise AssertionError("Lowest eigenvalue is not isolated")
    analytic = (v-e[0])*np.vdot(c[:, 0], k @ c[:, 0]).real*ry
    check(abs(analytic-rows["prediction_eV"]), 1.e-8, "slope prediction")
    errors = []
    for step in rows["steps"]:
        dt = step["dt"]
        energies, _ = solve(exe, [(h0+t*v*k, o0+t*k) for t in (dt, -dt)])
        fd = (energies[0, 0]-energies[1, 0])*ry/(2*dt)
        check(abs(fd-step["central_derivative_eV"]), 1.e-7, "archived slope")
        errors.append(check(abs(fd-analytic), 1.e-6, "central slope"))
    print(rows["kernel"], "slope eV", analytic, "errors", *errors)


def compare(exe, root):
    # Pin the external inputs and diagnostic before loading any archive code.
    manifest = (root/"manifest_sha256.json").read_bytes()
    if hashlib.sha256(manifest).hexdigest() != "bc5eabb0762e6cccded444b27f5ebb8604a88c6f847f85352ed5071fe0ceaf55":
        raise ValueError("Unexpected archive manifest")
    for entry in json.loads(manifest)["files"]:
        if hashlib.sha256((root/entry["path"]).read_bytes()).hexdigest() != entry["sha256"]:
            raise ValueError(entry["path"])
    work = root/"work"
    audit = work/"theory_audit"
    sys.path.insert(0, str(audit))
    import generalized_scalar_diagnostic as diag
    summary = json.loads((audit/"generalized_scalar_results.json").read_text())
    slopes = json.loads((audit/"linearization_slope_verification.json").read_text())["cases"]
    screening(exe, work/"full_screening")
    for name, sub in [("monolayer", "mono"), ("bulk", "bulk")]:
        mono = sub == "mono"
        with np.load(work/("mono_input_audit/current_mono_reconstruction.npz" if mono
                           else "bulk_audit/bulk_raw_components.npz")) as z:
            raw = dict(z)
        blocks = raw
        if not mono:
            with np.load(work/"bulk_audit/bulk_frozen_blocks.npz") as z:
                blocks = dict(z)
        refs, ry, occ = reference(diag, raw, blocks, name, summary)
        files = [work/(sub+"_inputs")/(label+"_out.nml") for label in raw["labels"]]
        args = (exe, files, raw["w0"], raw["alpha"], raw["alpha_dot"])
        for label, k, ref, spectra in refs:
            inputs = (*args, *primitives(raw, k))
            native = scalar(*inputs)
            errors = [relative(x, y, key) for x, y, key in zip(native, ref,
                      "VMT hbar A H0 O0 K2 K3 H O HOH".split(), strict=True)]
            v, _, _, h0, o0, k2, k3, h, o, pol = native
            eye = np.eye(len(o))
            pairs = [(pol, eye), (pol+v*k2, eye), (pol+v*(k2+k3), eye),
                     (h0, o0), (h0+v*k2, o0+k2), (h, o)]
            herm = max(relative(x, x.conj().T, "Hermiticity") for pair in pairs for x in pair)
            es, cs = solve(exe, pairs)
            err = check(np.max(abs(es-spectra))*ry, 1.e-8, "spectrum in eV")
            residual = max(relative(x@c, (y@c)*e, "Hc-OcE") for (x, y), e, c in zip(pairs, es, cs))
            norm = max(relative(c.conj().T@y@c, eye, "metric normalization") for (_, y), c in zip(pairs, cs))
            metrics = [eigvalsh(y) for _, y in pairs[3:]]
            print(name, label, "matrix errors", *errors, "eV", err, "herm,res,norm", herm, residual, norm,
                  "metrics", [(float(r[0]), float(r[-1])) for r in metrics])
            if label == "Gamma":
                print(name, "minima eV", *(es[:, 0]*ry))
                for row in slopes:
                    if row["material"] == name:
                        kernel = k2 if row["kernel"] == "two_center" else k2+k3
                        slope(exe, row, h0, o0, v, kernel, es[3], cs[3], ry)
            if label in ("Gamma", "generic"):
                delta = .125
                *_, hg, og, _ = scalar(*inputs, delta=delta)
                gauge = relative(hg, h+delta*o, "shifted H")
                metric = relative(og, o, "shifted O")
                # Nonunitary, nonsingular shear of two orbital coordinates.
                t = eye.astype(complex)
                t[0, -1] = .3j
                shifted, _ = solve(exe, [(hg, og), (t.conj().T@h@t, t.conj().T@o@t)])
                basis = check(np.max(abs(shifted[1]-es[-1]))*ry, 1.e-8, "basis eV")
                check(np.max(abs(shifted[0]-delta-es[-1]))*ry, 1.e-8, "shift eV")
                mu = [np.frombuffer(run(exe, f"mu {len(o)} {occ} 1", [x]), float)[0]
                      for x in (es[-1], shifted[0])]
                shift = check(abs(mu[1]-mu[0]-delta), 1.e-10, "mu shift Ry")
                print(name, label, "shift H,O,mu_Ry,basis_eV", gauge, metric, shift, basis)
        if mono:
            # Same l-diagonal parameters in the cache's real harmonics.
            path = work/"full_screening"
            with np.load(path/"mono_solve15/periodic.npz") as data:
                *_, h, o, _ = scalar(*args, *primitives(data, np.zeros(3)))
            rows = json.loads((path/"range_and_screening_results.json").read_text())
            target = next(r for r in rows if r["solve_radius_A"] == r["retained_radius_A"] == 15
                          and r["k"] == "Gamma")
            minimum = eigvalsh(o)[0]
            check(abs(minimum-target["metric_min"]), 1.e-11, "indefinite metric")
            solve(exe, [(h, o)], reject=True)
            print("rejected metric minimum", minimum)


if __name__ == "__main__":
    compare(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
