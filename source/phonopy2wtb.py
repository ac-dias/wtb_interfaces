#!/usr/bin/env python3
"""phonopy2wtb: write the phonopy dynamical matrix as a WanTiBEXOS "NP" Hamiltonian.

The real-space dynamical matrix

    D_{(i,a),(j,b)}(R) = Phi_{ab}(i in cell 0, j in cell R) / sqrt(M_i M_j)

is written in the orthogonal (wannier90-like) Hamiltonian format read by
WanTiBEXOS, so that  D(q) = sum_R exp(i q.R) D(R)  and its eigenvalues are
omega^2.  Supercell images that are equidistant from the reference atom
(phonopy's minimum-image multiplicity) are written as separate R vectors with
weight 1/multiplicity, so every degeneracy factor (ffactor) is 1.

Only phonopy outputs are needed: phonopy.yaml / phonopy_disp.yaml plus
FORCE_CONSTANTS or FORCE_SETS.
"""

import argparse
import os
import sys
import warnings
from datetime import datetime
from fractions import Fraction

import numpy as np

__version__ = "0.1.0"

THZ_TO_EV = 4.135667696e-3      # h [eV / THz]
THZ_TO_CM1 = 33.35640951981521  # 1 THz in cm^-1

# omega^2 conversion from THz^2
UNITS = {
    "thz2": 1.0,
    "ev2": THZ_TO_EV ** 2,
    "mev2": (1e3 * THZ_TO_EV) ** 2,
    "cm2": THZ_TO_CM1 ** 2,
}
UNIT_LABEL = {"thz2": "THz^2", "ev2": "eV^2", "mev2": "meV^2", "cm2": "cm^-2"}


# --------------------------------------------------------------------------
# phonopy loading
# --------------------------------------------------------------------------
def _yaml_without_units(yaml_file, err):
    """a temporary copy of yaml_file without its physical_unit block, when every unit there equals the
    calculator's apart from upper/lower case; otherwise the error of phonopy is raised again"""
    import tempfile

    import yaml
    from phonopy.interface.calculator import get_calculator_physical_units

    with open(yaml_file) as f:
        data = yaml.safe_load(f)
    calc = get_calculator_physical_units(data.get("calculator"))
    for key, val in (data.get("physical_unit") or {}).items():
        if key == "atomic_mass":
            continue
        want = getattr(calc, key + "_unit" if key in ("length", "force", "force_constants") else key, None)
        if want is None or str(val).lower() != str(want).lower():
            raise err
    data.pop("physical_unit", None)
    tmp = tempfile.NamedTemporaryFile("w", suffix="_" + os.path.basename(yaml_file), delete=False)
    yaml.safe_dump(data, tmp)
    tmp.close()
    return tmp.name


def load_phonopy(yaml_file, fc_file=None, fs_file=None, symmetrize_fc=False):
    """Load a Phonopy object from phonopy outputs only (no NAC)."""
    warnings.filterwarnings("ignore", category=DeprecationWarning)
    import phonopy

    if fc_file and fs_file:
        raise SystemExit("error: give only one of --fc / --fs")

    base = os.path.dirname(os.path.abspath(yaml_file))
    if not fc_file and not fs_file:
        for name, kind in (("FORCE_CONSTANTS", "fc"), ("FORCE_SETS", "fs")):
            path = os.path.join(base, name)
            if os.path.isfile(path):
                fc_file, fs_file = (path, None) if kind == "fc" else (None, path)
                break
        else:
            raise SystemExit(
                f"error: no FORCE_CONSTANTS or FORCE_SETS next to {yaml_file}; "
                "use --fc or --fs")

    def _load(path):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            return phonopy.load(
                path,
                force_constants_filename=fc_file,
                force_sets_filename=fs_file,
                is_nac=False,
                produce_fc=True,
                symmetrize_fc=symmetrize_fc,
                log_level=0,
            )

    try:
        ph = _load(yaml_file)
    except ValueError as err:
        # phonopy >= 3 compares the physical_unit block of the yaml with the units of the calculator
        # character by character, so a yaml written by an older phonopy ("Angstrom") is refused against
        # "angstrom". When the units differ only in case, load a copy without that block (the units are
        # then the calculator's, the same ones).
        if "physical_unit" not in str(err):
            raise
        tmp = _yaml_without_units(yaml_file, err)
        try:
            ph = _load(tmp)
        finally:
            os.remove(tmp)
    if ph.force_constants is None:
        raise SystemExit("error: phonopy could not produce force constants")
    source = fc_file if fc_file else fs_file
    return ph, source


def smallest_vectors(primitive):
    """Return list-of-images accessor: images(s, p) -> array (m, 3) of svecs.

    Works with both the sparse (n_s, n_p, 27, 3) and the dense phonopy layouts.
    """
    svecs, multi = primitive.get_smallest_vectors()
    if multi.ndim == 3:  # dense: multi[s, p] = (count, start)
        def images(s, p):
            n, start = multi[s, p]
            return svecs[start:start + n]
    else:
        def images(s, p):
            return svecs[s, p, :multi[s, p]]
    return images


# --------------------------------------------------------------------------
# real-space dynamical matrix
# --------------------------------------------------------------------------
def build_dynmat_r(ph, tol=1e-6):
    """Build {R (tuple of int): D(R) (3N x 3N real)} in phonopy native units.

    Row index  3*i + a : atom i of the home cell, cartesian a.
    Column     3*j + b : atom j in cell R, cartesian b.
    Phase convention: lattice vectors only (WanTiBEXOS H(k) = sum_R e^{ikR} H(R)).
    """
    prim = ph.primitive
    fc = ph.force_constants
    n_p = len(prim)
    n_s = len(ph.supercell)
    masses = prim.masses
    pos = prim.scaled_positions
    p2s = prim.p2s_map
    s2p = prim.s2p_map
    p2p = prim.p2p_map
    compact = fc.shape[0] != fc.shape[1]
    images = smallest_vectors(prim)

    dyn = {}
    nb = 3 * n_p
    for i in range(n_p):
        row = i if compact else p2s[i]
        for s in range(n_s):
            j = p2p[s2p[s]]
            block = fc[row, s] / np.sqrt(masses[i] * masses[j])
            vecs = images(s, i)
            w = 1.0 / len(vecs)
            for v in vecs:
                r = v - (pos[j] - pos[i])
                ri = np.rint(r).astype(int)
                if np.abs(r - ri).max() > tol:
                    raise RuntimeError(
                        f"non-integer lattice vector {r} for atoms {i},{j}")
                key = tuple(int(x) for x in ri)
                if key not in dyn:
                    dyn[key] = np.zeros((nb, nb))
                dyn[key][3 * i:3 * i + 3, 3 * j:3 * j + 3] += w * block
    return dyn


def hermiticity_error(dyn):
    """max |D(R) - D(-R)^T| over all R (missing -R counts as zero)."""
    err = 0.0
    for R, m in dyn.items():
        mR = dyn.get(tuple(-x for x in R))
        other = np.zeros_like(m) if mR is None else mR.T
        err = max(err, np.abs(m - other).max())
    return err


def hermitize(dyn):
    """Enforce D(-R) = D(R)^T by averaging."""
    out = {}
    keys = set(dyn) | {tuple(-x for x in R) for R in dyn}
    for R in keys:
        mR = dyn.get(R)
        mmR = dyn.get(tuple(-x for x in R))
        a = np.zeros_like(next(iter(dyn.values()))) if mR is None else mR
        b = np.zeros_like(a) if mmR is None else mmR.T
        out[R] = 0.5 * (a + b)
    return out


def dynmat_q(dyn, q):
    """D(q) from the real-space matrices; q in reduced reciprocal coordinates."""
    nb = next(iter(dyn.values())).shape[0]
    d = np.zeros((nb, nb), dtype=complex)
    for R, m in dyn.items():
        d += np.exp(2j * np.pi * np.dot(q, R)) * m
    return d


def omega2(d):
    """Sorted eigenvalues of a (hermitian) matrix."""
    return np.linalg.eigvalsh(0.5 * (d + d.conj().T))


# --------------------------------------------------------------------------
# writers
# --------------------------------------------------------------------------
def write_wtb_hr(path, dyn, lattice, header, scissor=0.0, efermi=0.0,
                 systype="NP"):
    """Write the WanTiBEXOS orthogonal Hamiltonian file (ffactor = 1)."""
    keys = sorted(dyn)
    nb = dyn[keys[0]].shape[0]
    nvec = len(keys)
    with open(path, "w") as f:
        f.write(f"{systype}\n")
        f.write(f"   {scissor:.4f}                     !scissors operator\n")
        f.write(f"   {efermi:.4f}                     !efermi\n")
        for a in lattice:
            f.write(" ".join(f"{x:16.10f}" for x in a) + "\n")
        f.write(f" {header}\n")
        f.write(f"{nb:12d}\n{nvec:12d}\n")
        ones = np.ones(nvec, dtype=int)
        for k in range(0, nvec, 15):
            f.write("".join(f"{x:5d}" for x in ones[k:k + 15]) + "\n")
        for R in keys:
            m = dyn[R]
            for col in range(nb):          # column outer
                for row in range(nb):      # row inner (wannier90 order)
                    f.write(f"{R[0]:5d}{R[1]:5d}{R[2]:5d}{row + 1:5d}{col + 1:5d}"
                            f"{m[row, col]:22.12E}{0.0:22.12E}\n")


def to_angstrom(ph):
    """Factor converting phonopy native lengths (e.g. bohr for DFTB+/QE) to Angstrom."""
    from phonopy.interface.calculator import get_default_physical_units
    return get_default_physical_units(ph.calculator)["distance_to_A"]


def write_basis(path, primitive, coords="C", to_ang=1.0):
    """Basis of the dynamical matrix, in the order used in the Hamiltonian file.

    Line 1: number of basis elements (3 * N_atoms); line 2: C (cartesian, Angstrom)
    or D (direct/fractional); then one line per element:
    symbol  mass(amu)  x  y  z  component(x|y|z)
    """
    pos = primitive.positions * to_ang if coords == "C" else primitive.scaled_positions
    nat = len(primitive)
    with open(path, "w") as f:
        f.write(f"{3 * nat}\n{coords}\n")
        for i, (sym, m, r) in enumerate(zip(primitive.symbols, primitive.masses, pos)):
            for a, comp in enumerate("xyz"):
                f.write(f"{sym:<4s}{m:14.6f}{r[0]:16.10f}{r[1]:16.10f}{r[2]:16.10f}   {comp}"
                        f"   ! basis {3 * i + a + 1}, atom {i + 1}\n")


def parse_fraction(s):
    return float(Fraction(s))


def parse_band(spec):
    vals = [parse_fraction(x) for x in spec.replace(",", " ").split()]
    if len(vals) % 3 or len(vals) < 6:
        raise SystemExit("error: --band needs at least two q-points (3 numbers each)")
    return np.array(vals).reshape(-1, 3)


def band_qpoints(nodes, npts):
    """Same sampling as WanTiBEXOS kpath: npts points per segment, ends included."""
    segs = []
    for a, b in zip(nodes[:-1], nodes[1:]):
        t = np.linspace(0.0, 1.0, npts)
        segs.append(a + t[:, None] * (b - a))
    return segs


def write_wtb_kpath(path, nodes, npts):
    """WanTiBEXOS KPATH_FILE: each segment written as a pair of points."""
    nseg = len(nodes) - 1
    with open(path, "w") as f:
        f.write(f"{2 * nseg}\n{npts}\n")
        for a, b in zip(nodes[:-1], nodes[1:]):
            f.write(" ".join(f"{x:.10f}" for x in a) + "\n")
            f.write(" ".join(f"{x:.10f}" for x in b) + "\n")


def write_reference(path, ph, segs, conv, unit):
    """omega^2 along the path computed directly by phonopy (reference)."""
    rec = np.linalg.inv(ph.primitive.cell * to_angstrom(ph)).T * 2 * np.pi   # rows: b_i, 1/A
    data = []
    dist = 0.0
    prev = None
    for seg in segs:
        for q in seg:
            k = q @ rec
            if prev is not None:
                dist += np.linalg.norm(k - prev)
            prev = k
            w2 = omega2(ph.get_dynamical_matrix_at_q(q)) * conv
            data.append((dist, w2))
    total = data[-1][0] if data[-1][0] > 0 else 1.0
    data = [(d / total, w2) for d, w2 in data]   # WanTiBEXOS: path length = 1
    nb = len(data[0][1])
    with open(path, "w") as f:
        f.write(f"# phonopy reference omega^2 [{UNIT_LABEL[unit]}]; "
                "k-path normalized to 1 (as WanTiBEXOS bands.dat)\n")
        for ib in range(nb):
            f.write(f"#band {ib + 1}\n")
            for d, w2 in data:
                f.write(f"{d:16.8f}{w2[ib]:20.8f}\n")
            f.write("\n")
    return data


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(
        prog="phonopy2wtb",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=(
            "Write the phonopy dynamical matrix in the WanTiBEXOS orthogonal\n"
            "Hamiltonian format (systype NP). Eigenvalues of the resulting\n"
            "'Hamiltonian' are omega^2. Fermi level and scissor are set to 0,\n"
            "every degeneracy factor (ffactor) is 1. NAC (LO-TO) is not included.\n\n"
            "If neither --fc nor --fs is given, FORCE_CONSTANTS (then FORCE_SETS)\n"
            "is looked for in the directory of the yaml file."),
        epilog=(
            "examples:\n"
            "  phonopy2wtb.py phonopy_disp.yaml --fs FORCE_SETS\n"
            "  phonopy2wtb.py phonopy.yaml --fc FORCE_CONSTANTS -o tb_ph.dat \\\n"
            "      --band '0 0 0  1/3 1/3 0  1/2 0 0  0 0 0' --band-points 100 --check\n"))
    p.add_argument("yaml", help="phonopy.yaml or phonopy_disp.yaml (structure, supercell, masses)")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--fc", metavar="FILE", help="FORCE_CONSTANTS file (phonopy text format or force_constants.hdf5)")
    g.add_argument("--fs", metavar="FILE", help="FORCE_SETS file (force constants are built by phonopy)")
    p.add_argument("-o", "--output", default="tb_phonon.dat",
                   help="output Hamiltonian file (default: %(default)s)")
    p.add_argument("-u", "--units", choices=sorted(UNITS), default="thz2",
                   help="unit of omega^2 (default: %(default)s)")
    p.add_argument("--symmetrize-fc", action="store_true",
                   help="let phonopy symmetrize the force constants")
    p.add_argument("--basis-out", default="basis_phonon.dat",
                   help="file describing the basis order of the matrix: species, mass, "
                        "position, x/y/z component (default: %(default)s)")
    p.add_argument("--basis-coords", choices=["C", "D"], default="C",
                   help="positions in the basis file: C = cartesian (Angstrom), "
                        "D = direct/fractional (default: %(default)s)")
    p.add_argument("--no-hermitize", action="store_true",
                   help="do not enforce D(-R) = D(R)^T")
    p.add_argument("--band", metavar="'q1 q2 ...'",
                   help="q-path nodes in reduced coordinates (fractions allowed); "
                        "writes a WanTiBEXOS KPATH file and the phonopy reference omega^2")
    p.add_argument("--band-points", type=int, default=100,
                   help="points per segment for --band (default: %(default)s)")
    p.add_argument("--kpath-out", default="kpoints_phonon.dat",
                   help="WanTiBEXOS KPATH file written with --band (default: %(default)s)")
    p.add_argument("--ref-out", default="bands_phonopy_ref.dat",
                   help="phonopy reference omega^2 written with --band (default: %(default)s)")
    p.add_argument("--check", action="store_true",
                   help="compare omega^2 from the written matrices with phonopy "
                        "(along --band if given, else at random q-points)")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)

    ph, source = load_phonopy(args.yaml, args.fc, args.fs, args.symmetrize_fc)
    factor = ph.unit_conversion_factor          # sqrt(eig) * factor = THz
    conv = factor ** 2 * UNITS[args.units]      # native -> omega^2 unit

    dyn = build_dynmat_r(ph)
    herr = hermiticity_error(dyn)
    if not args.no_hermitize:
        dyn = hermitize(dyn)
    dyn = {R: m * conv for R, m in dyn.items()}

    nat = len(ph.primitive)
    header = (f"phonopy2wtb {__version__} dynamical matrix omega^2 [{UNIT_LABEL[args.units]}] "
              f"from {os.path.basename(source)} on {datetime.now():%d%b%Y}")
    to_ang = to_angstrom(ph)
    write_wtb_hr(args.output, dyn, ph.primitive.cell * to_ang, header)
    write_basis(args.basis_out, ph.primitive, args.basis_coords, to_ang)

    print(f"phonopy2wtb {__version__}")
    print(f"  structure      : {args.yaml}")
    print(f"  forces         : {source}")
    print(f"  atoms/basis    : {nat} atoms -> {3 * nat} modes")
    print(f"  supercell      : {np.diag(ph.supercell_matrix).tolist()}")
    print(f"  calculator     : {ph.calculator or 'vasp (default)'} (lengths x {to_ang:.6g} -> Angstrom)")
    print(f"  R vectors      : {len(dyn)}")
    print(f"  units          : omega^2 in {UNIT_LABEL[args.units]} (conv. factor {conv:.6g})")
    print(f"  hermiticity    : max|D(R)-D(-R)^T| = {herr * conv:.3e} "
          f"({'enforced' if not args.no_hermitize else 'not enforced'})")
    print(f"  written        : {args.output}")
    print(f"  basis          : {args.basis_out} ({'cartesian' if args.basis_coords == 'C' else 'direct'})")

    segs = None
    if args.band:
        nodes = parse_band(args.band)
        segs = band_qpoints(nodes, args.band_points)
        write_wtb_kpath(args.kpath_out, nodes, args.band_points)
        write_reference(args.ref_out, ph, segs, conv, args.units)
        print(f"  kpath          : {args.kpath_out}")
        print(f"  reference      : {args.ref_out}")

    if args.check:
        if segs is not None:
            qs = np.vstack(segs)
        else:
            qs = np.random.default_rng(0).random((50, 3))
        maxerr = 0.0
        scale = 0.0
        for q in qs:
            ref = omega2(ph.get_dynamical_matrix_at_q(q)) * conv
            ours = omega2(dynmat_q(dyn, q))
            maxerr = max(maxerr, np.abs(ref - ours).max())
            scale = max(scale, np.abs(ref).max())
        ok = maxerr <= 1e-6 * max(scale, 1.0)
        print(f"  check          : {len(qs)} q-points, max|dw2| = {maxerr:.3e} "
              f"{UNIT_LABEL[args.units]} (max w2 = {scale:.4g}) -> {'OK' if ok else 'FAIL'}")
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
