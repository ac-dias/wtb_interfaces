#!/usr/bin/env python3

##### WANTIBEXOS TOOLBOX HAMILTONIAN #########
#                                            #
#  Dr. Carlos Maciel O. Bastos               #
#                                            #
#   University of Brasilia - UnB - Brazil    #
# ############################################

import argparse
import os
import sys
import struct
import numpy as np

HARTREE_EV = 27.211386245988          # the value of DFTB+ (Hartree__eV in common/constants.F90)
BOHR_A = 0.529177210903               # Angstrom (Bohr__AA of DFTB+)

# Version string
__version__ = "1.3.0"

def print_header():
    print(fr"""
====================================================================
      WANTIBEXOS INTERFACES  |  MODULE: dftb2wtb
--------------------------------------------------------------------
   ↪ Version     : {__version__}
   ↪ Purpose     : Convert DFTB+ outputs into real-space H(R)
                   and prepare data for tight-binding models.
--------------------------------------------------------------------
   ->  Ready to localize your orbitals?
   ->  Let’s extract, build blocks, and export like pros.
====================================================================
""")

def print_footer():
    print(r"""
====================================================================
   ✅  dftb2wtb completed all tasks successfully
--------------------------------------------------------------------
   ->   Output file: dftb.ham
   ->   Use this in Wantibexos code.
--------------------------------------------------------------------
       Thanks for using Wantibexos Tools!
       Time for coffee... or beer. ☕🍻
====================================================================
""")

def read_file(file_name):
    print(f"[INFO] Reading lattice file: {file_name}")
    with open(file_name, 'r') as file:
        lines = file.readlines()
    lines = [line.split() for line in lines]
    return lines

def h_block(hr_s1, hr_s2):
    h_real = {}
    for i in hr_s1.keys():
        H_s1 = hr_s1[i][0][1]
        H_s2 = hr_s2[i][0][1]
        h_real.setdefault(i, []).append([hr_s1[i][0][0], np.block([[H_s1, np.zeros_like(H_s1)], [np.zeros_like(H_s2), H_s2]])])
    return h_real

def read_realhs(path):
    """{(a, b, (n1, n2, n3)): block} and [NORB of each atom] of a hamrealN.dat / overreal.dat of DFTB+
    (WriteRealHS): the block <a,0|X|b,R> of each atom a and each neighbour b in cell R, atomic units"""
    L = open(path).read().split("\n")
    nat = int(L[1])
    norb = [int(l.split()[2]) for l in L[3:3 + nat]]
    out, i = {}, 3 + nat
    while i < len(L):
        if L[i].lstrip().startswith("#") and "IATOM1" in L[i]:
            a, _, b, c1, c2, c3 = map(int, L[i + 1].split())
            j = i + 3
            m = [[float(x) for x in L[j + k].split()] for k in range(norb[a - 1])]
            out[(a - 1, b - 1, (c1, c2, c3))] = np.array(m)
            i = j + norb[a - 1]
        else:
            i += 1
    print(f"[OK] Successfully parsed {path} ({len(out)} atom blocks).")
    return out, norb


def full_cells(blocks, norb, lattice, shift, scale=1.0):
    """{R: [[R in Angstrom, full matrix X(R)]]}. DFTB+ writes each atom pair once (half neighbour
    list): the block (b, a) of cell -R is the transpose of (a, b) of cell R (X real symmetric). Its
    cells refer to the atoms folded into the unit cell: block (a, b) of cell R goes to R + n_a - n_b,
    n the cell of each atom of the geometry (zero without geometry)"""
    off = np.cumsum([0] + list(norb))
    n = off[-1]
    cells = {}
    for (a, b, R), M in blocks.items():
        R = np.array(R)
        for x, y, RR, MM in ((a, b, R, M), (b, a, -R, M.T)):
            Rn = tuple(int(v) for v in RR + shift[x] - shift[y])
            C = cells.setdefault(Rn, np.zeros((n, n)))
            C[off[x]:off[x + 1], off[y]:off[y + 1]] = MM * scale
    out = {}
    for key in sorted(cells, key=lambda r: (sum(map(abs, r)), r)):
        rpos = np.array(key) @ lattice
        out[key] = [[rpos, cells[key]]]
    print(f"[OK] {len(out)} lattice vectors, matrices {n} x {n}")
    return out


def cell_shift(geo_file, lattice, nat):
    """the cell of each atom of the geometry (fractional coordinates floored), into which DFTB+ folds
    it; zeros (and a warning) without the geometry"""
    if geo_file is None or not os.path.exists(geo_file):
        print("[WARNING] no geometry: the lattice vectors refer to the atoms folded into the cell by DFTB+")
        return np.zeros((nat, 3), int)
    pos = np.array([p for _, p in read_gen(geo_file)])
    return np.floor(pos @ np.linalg.inv(lattice) + 1e-8).astype(int)


# basis_set-NP / basis_set-SP: the orbitals of DFTB+ in the order of its matrices,
#   bindex aspecie ax ay az l m spin orbital
# from the geometry (.gen: species and positions) and the number of orbitals of each atom in
# the header of hamreal1.dat (NORB). The DFTB+ basis is minimal: one shell per l, in increasing
# l (NORB = 1, 4, 9, 16: s; s p; s p d; s p d f), and inside a shell m = -l..l in the order of
# DFTB+ (orbitalNames in type/orbitals.F90: p: y, z, x; d: xy, yz, z2, xz, x2-y2), which is the
# convention of sisl/SIESTA, the one of every interface.
# SP: the matrices are [[H_up, 0], [0, H_dn]]: all orbitals spin up (1), then down (-1).
# DFTB+ cannot write the real-space Hamiltonian with spin-orbit coupling (WriteRealHS stops with
# an error for SOC and for any non-collinear, 4-component Hamiltonian). The SOC of DFTB+ is an
# on-site term built from the constants xi of each shell (SpinOrbit block of dftb_in.hsd), so it
# is added here to the scalar H(R) written by DFTB+ (--soc dftb_in.hsd): see soc_hamiltonian.

ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def read_gen(path):
    """[(species, Cartesian position (A))] of a DFTB+ .gen file (C, S or F)"""
    lines = [l.split("#")[0].split() for l in open(path)]
    lines = [l for l in lines if l]
    nat, kind = int(lines[0][0]), lines[0][1].upper()
    names = lines[1]
    sp = [names[int(l[1]) - 1] for l in lines[2:2 + nat]]
    pos = np.array([[float(x) for x in l[2:5]] for l in lines[2:2 + nat]])
    if kind == "F":
        lat = np.array([[float(x) for x in l[:3]] for l in lines[3 + nat:6 + nat]])
        pos = pos @ lat
    return list(zip(sp, pos))


def atom_norbs(ham_file):
    """NORB of each atom, from the header of hamreal1.dat"""
    L = [l.split() for l in open(ham_file)]
    nat = int(L[1][0])
    return [int(l[2]) for l in L[3:3 + nat]]


def write_basis_set(geo_file, ham_file, pol):
    """basis_set-<NP|SP>; None (and why) when it cannot be built"""
    if geo_file is None or not os.path.exists(geo_file):
        return None, "no geometry file (--geo geo_end.gen)"
    atoms, norbs = read_gen(geo_file), atom_norbs(ham_file)
    if len(atoms) != len(norbs):
        return None, "{} atoms in {}, {} in {}".format(len(atoms), geo_file, len(norbs), ham_file)
    rows = []
    for (sp, pos), n in zip(atoms, norbs):
        lmax = int(round(np.sqrt(n))) - 1
        if (lmax + 1) ** 2 != n:
            return None, "atom {} has {} orbitals: not a minimal s, p, d, f basis".format(sp, n)
        rows += [(sp, pos, l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    name = "basis_set-" + pol
    spins = (0,) if pol == "NP" else (1, -1)          # SP and SOC: all orbitals up, then down
    with open(name, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for sp, pos, l, m in rows:
                b += 1
                f.write("{}   {}   {:.10f}   {:.10f}   {:.10f}   {}   {}   {}   {}\n".format(
                    b, sp, pos[0], pos[1], pos[2], l, m, spin, ORBITAL_NAME.get((l, m), "l{}m{}".format(l, m))))
    return name, "{} orbitals per spin".format(len(rows))


def l_operators(l):
    """L+ and Lz in the real (tesseral) harmonics of DFTB+, m = -l..l: a copy of getLOperators in
    math/angmomentum.F90 of DFTB+ (the complex Y_lm ladder, then X' = U X U^+ with the same U)"""
    n = 2 * l + 1
    Lz = np.diag(np.arange(-l, l + 1)).astype(complex)
    Lp = np.zeros((n, n), complex)
    for m in range(-l, l):
        Lp[l + m + 1, l + m] = np.sqrt(l * (l + 1) - m * (m + 1))
    U = np.zeros((n, n), complex)
    for m in range(1, l + 1):
        U[l + m, l + m] = np.sqrt(0.5) * ((m + 1) % 2 - m % 2)
        U[l + m, l - m] = np.sqrt(0.5)
        U[l - m, l + m] = -np.sqrt(0.5) * 1j * (m % 2 - (m + 1) % 2)
        U[l - m, l - m] = -np.sqrt(0.5) * 1j
    U[l, l] = 1.0
    return U @ Lp @ U.conj().T, U @ Lz @ U.conj().T


def read_spin_orbit(hsd):
    """({species: xi of each shell, eV}, dual) from the SpinOrbit block of a dftb_in.hsd (or any file
    holding that block): 'Species [unit] = { xi_s xi_p xi_d ... }' (Hartree unless [eV]/[Rydberg]
    is given, as DFTB+ reads it) and 'Dual = Yes|No' (default Yes, as DFTB+)"""
    import re
    txt = "\n".join(l.split("#")[0] for l in open(hsd))
    m = re.search(r"SpinOrbit\s*=?\s*\{", txt)
    if m is None:
        raise SystemExit(f"{hsd}: no SpinOrbit block")
    depth, i = 1, m.end()
    while depth:
        depth += {"{": 1, "}": -1}.get(txt[i], 0)
        i += 1
    block = txt[m.end():i - 1]
    units = {"": 1.0, "h": HARTREE_EV, "hartree": HARTREE_EV, "au": HARTREE_EV, "ev": 1.0, "electronvolt": 1.0,
             "ry": HARTREE_EV / 2, "rydberg": HARTREE_EV / 2}
    xi = {}
    for sp, unit, vals in re.findall(r"([A-Za-z][A-Za-z0-9_]*)\s*(?:\[([^\]]*)\])?\s*=\s*\{([^}]*)\}", block):
        f = units.get(unit.strip().lower(), units[""] if not unit.strip() else None)
        if f is None:
            raise SystemExit(f"{hsd}: unknown energy unit [{unit}] in SpinOrbit")
        xi[sp] = [float(v) * (HARTREE_EV if not unit.strip() else f) for v in vals.split()]
    d = re.search(r"Dual\s*=\s*(\w+)", block)
    dual = True if d is None else d.group(1).lower() in ("yes", "true", "y", ".true.")
    return xi, dual


def soc_hamiltonian(atoms, norbs, xi):
    """V (2n x 2n, eV): the on-site spin-orbit term of DFTB+, xi_l L.S with S = sigma/2 on each
    shell of each atom (addOnsiteSpinOrbitHam in dftb/spinorbit.F90): up-up +xi/2 Lz, down-down
    -xi/2 Lz, down-up xi/2 L+, up-down xi/2 L-; spin blocks up, then down"""
    n = sum(norbs)
    Az = np.zeros((n, n), complex)
    Ap = np.zeros((n, n), complex)
    o = 0
    for (sp, _), no in zip(atoms, norbs):
        lmax = int(round(np.sqrt(no))) - 1
        if sp not in xi:
            raise SystemExit(f"species {sp} is not in the SpinOrbit block")
        if len(xi[sp]) != lmax + 1:
            raise SystemExit(f"SpinOrbit: {sp} has {len(xi[sp])} constants, its basis has {lmax + 1} shells")
        for l in range(lmax + 1):
            Lp, Lz = l_operators(l)
            sl = slice(o, o + 2 * l + 1)
            Az[sl, sl] = 0.5 * xi[sp][l] * Lz
            Ap[sl, sl] = 0.5 * xi[sp][l] * Lp
            o += 2 * l + 1
    return np.block([[Az, Ap.conj().T], [Ap, -Az]])


def add_soc(real_H, real_S, V, dual):
    """{R: 2n x 2n H(R) with SOC} and {R: 2n x 2n S(R)}. Dual = No: V on the on-site blocks (R = 0).
    Dual = Yes (DFTB+'s default): V is an orbital-block potential applied with the dual (Mulliken)
    populations, H(R) += (V S(R) + S(R) V)/2 with S spin diagonal (addShift_block in dftb/shift.F90,
    used for iHamiltonian); on the atom itself S = 1 and it reduces to V"""
    n = V.shape[0] // 2
    H2, S2 = {}, {}
    for key in real_H:
        rpos, H = real_H[key][0]
        S = real_S[key][0][1]
        z = np.zeros((n, n))
        HH = np.block([[H, z], [z, H]]).astype(complex)
        SS = np.block([[S, z], [z, S]])
        if dual:
            HH += 0.5 * (V @ SS + SS @ V)
        elif key == (0, 0, 0):
            HH += V
        H2[key] = [[rpos, HH]]
        S2[key] = [[rpos, SS]]
    if not dual and (0, 0, 0) not in real_H:
        raise SystemExit("no R = 0 block in the Hamiltonian")
    return H2, S2



# ------------------------------------------------------------------ basis functions (wfc file)
# --rmatrix wfc and --formfactor need the basis functions of the Slater-Koster set, which the .skf
# files do not contain. DFTB+ reads them only in its waveplot tool, from a wfc.<set>.hsd file
# (readSpeciesBasis in app/waveplot/initwaveplot.F90):
#   Species = { AtomicNumber = Z
#     Orbital = { AngularMomentum = l; Occupation = ..; Cutoff = rc (bohr)
#                 Exponents = { alpha_1 .. alpha_na }   Coefficients = { a_11 a_21 .. a_np1  a_12 .. } }
#     ... one Orbital per shell, s, p, d in that order (waveplot takes l = position - 1) }
# R(r) = sum_i (sum_j a_ji r^(l + j - 1)) exp(-alpha_i r) (r in bohr; app/waveplot/slater.F90), zero
# beyond the cutoff, times the real harmonics of slater.F90 (m = -l..l: p y z x; d xy yz z2 xz x2-y2;
# plain Cartesian signs), the order of the matrices of DFTB+.

def _ylm(orb, v, r):
    """Real spherical harmonics (the orbital names of basis_set-*) at the points v (|v| = r)."""
    x, y, z = (v[:, i] / r for i in range(3))
    pi = np.pi
    return {"s": 0 * x + np.sqrt(1 / (4 * pi)),
            "px": np.sqrt(3 / (4 * pi)) * x, "py": np.sqrt(3 / (4 * pi)) * y,
            "pz": np.sqrt(3 / (4 * pi)) * z,
            "dx2-y2": np.sqrt(15 / (16 * pi)) * (x * x - y * y),
            "dz2": np.sqrt(5 / (16 * pi)) * (3 * z * z - 1),
            "dxy": np.sqrt(15 / (4 * pi)) * x * y, "dxz": np.sqrt(15 / (4 * pi)) * x * z,
            "dyz": np.sqrt(15 / (4 * pi)) * y * z,
            "fz3": np.sqrt(7 / (16 * pi)) * z * (5 * z * z - 3),
            "fxz2": np.sqrt(21 / (32 * pi)) * x * (5 * z * z - 1),
            "fyz2": np.sqrt(21 / (32 * pi)) * y * (5 * z * z - 1),
            "fxyz": np.sqrt(105 / (4 * pi)) * x * y * z,
            "fz(x2-y2)": np.sqrt(105 / (16 * pi)) * z * (x * x - y * y),
            "fx(x2-3y2)": np.sqrt(35 / (32 * pi)) * x * (x * x - 3 * y * y),
            "fy(3x2-y2)": np.sqrt(35 / (32 * pi)) * y * (3 * x * x - y * y)}[orb]


WFC_HELP = ("the wfc.<set>.hsd file of the Slater-Koster set (the basis functions, in the format of DFTB+'s "
            "waveplot tool). DFTB+ itself has no option that writes it: it comes with the Slater-Koster set (for "
            "mio, in the 'extras' of the set at dftb.org) or from whoever generated the .skf files (the confined "
            "atomic orbitals of the slateratom/skgen run of skprogs, written in the waveplot format)")


def read_wfc(path):
    """{species: [(l, alpha (1/bohr), a (n_alpha, n_pow), cutoff (bohr))]} of a wfc.<set>.hsd file"""
    import re
    txt = "\n".join(l.split("#")[0] for l in open(path))

    def body(s, start):
        depth, i = 1, start
        while depth:
            depth += {"{": 1, "}": -1}.get(s[i], 0)
            i += 1
        return s[start:i - 1], i
    out, pos = {}, 0
    head = re.compile(r"([A-Za-z][A-Za-z0-9_]*)\s*=?\s*\{")
    while True:
        m = head.search(txt, pos)
        if m is None:
            break
        blk, pos = body(txt, m.end())
        if "Orbital" not in blk:
            continue
        orbs, p = [], 0
        while True:
            mo = re.search(r"Orbital\s*=?\s*\{", blk[p:])
            if mo is None:
                break
            ob, end = body(blk, p + mo.end())
            p = end

            def field(name):
                mm = re.search(name + r"\s*=\s*(\{([^}]*)\}|([-+.\deE]+))", ob)
                if mm is None:
                    raise SystemExit(f"{path}: {m.group(1)}: an Orbital without {name}")
                return [float(x) for x in (mm.group(2) or mm.group(3)).split()]
            alpha, coef = np.array(field("Exponents")), np.array(field("Coefficients"))
            if len(coef) % len(alpha):
                raise SystemExit(f"{path}: {m.group(1)}: number of coefficients incompatible with the exponents")
            l = len(orbs)
            lm = int(field("AngularMomentum")[0])
            if lm != l:
                raise SystemExit(f"{path}: {m.group(1)}: orbital {l + 1} has AngularMomentum {lm}; waveplot "
                                 "takes the orbitals as s, p, d, ... in this order")
            # Fortran reshape(coeffs, [npow, nalpha]): the power index runs fastest
            out.setdefault(m.group(1), []).append((l, alpha, coef.reshape(len(alpha), -1),
                                                   field("Cutoff")[0]))
            orbs.append(l)
    if not out:
        raise SystemExit(f"{path}: no species with Orbital blocks (not a waveplot wfc file?)")
    return out


def read_grid_basis(path):
    """{species: [(l, radial function of r (bohr), r_max (bohr))]} from a folder of radial functions on
    the grid of skprogs (the exact orbitals sktwocnt used for the .skf): one subfolder per species with
    files <species>_<n><l>.dat (e.g. Mo/Mo_4d.dat), first line the number of points, then r (bohr),
    integration weight, R(r), dR/dr, d2R/dr2. Cubic spline of R(r) up to where |R(r)| r < 1e-7"""
    import glob
    import re
    from scipy.interpolate import CubicSpline
    out = {}
    for d in sorted(glob.glob(os.path.join(path, "*", ""))):
        sp = os.path.basename(os.path.dirname(d))
        shells = []
        for f in sorted(glob.glob(os.path.join(d, sp + "_*.dat"))):
            m = re.match(re.escape(sp) + r"_(\d+)([spdf])\.dat$", os.path.basename(f))
            if m is None:
                continue
            l = "spdf".index(m.group(2))
            g = np.loadtxt(f, skiprows=1)
            r, R = g[:, 0], g[:, 2]
            last = int(np.nonzero(np.abs(R) * r > 1e-7)[0][-1]) + 1
            keep = slice(0, min(last + 5, len(r)))
            spl = CubicSpline(r[keep], R[keep])
            rmax = float(r[min(last, len(r) - 1)])
            shells.append((l, lambda x, spl=spl, rmax=rmax: np.where(x <= rmax, spl(np.minimum(x, rmax)), 0.0), rmax))
        if shells:
            shells.sort(key=lambda t: t[0])
            if [t[0] for t in shells] != list(range(len(shells))):
                raise SystemExit(f"{d}: one radial function per l = 0, 1, 2, ... is needed, found l = "
                                 f"{[t[0] for t in shells]}")
            out[sp] = shells
    if not out:
        raise SystemExit(f"{path}: no <species>/<species>_<n><l>.dat files (skprogs radial grids)")
    return out


def read_basis(path):
    """the basis functions for --rmatrix wfc / --formfactor: a waveplot wfc.<set>.hsd file or a folder
    of skprogs radial grids; {species: [(l, radial function of r (bohr), extent (bohr))]}"""
    if os.path.isdir(path):
        return read_grid_basis(path), "the radial grids of " + path
    out = {}
    for sp, shells in read_wfc(path).items():
        out[sp] = []
        for l, alpha, a, cutoff in shells:
            def rad(x, l=l, alpha=alpha, a=a):
                pw = x[None, :] ** (l + np.arange(a.shape[1]))[:, None]
                return sum((a[i] @ pw) * np.exp(-alpha[i] * x) for i in range(len(alpha)))
            # the Cutoff of waveplot is a plotting radius: the .skf integrals use the whole function,
            # which is kept up to where |R(r)| r < 1e-7 (2.4e-4 -> 4e-5 in S for graphene, mio)
            x = np.linspace(1e-3, 60.0, 30000)
            f = np.abs(rad(x)) * x
            out[sp].append((l, rad, float(x[np.nonzero(f > 1e-7)[0][-1]])))
    return out, path


class WfcAtom:
    """the basis functions of one atom (Angstrom units) and their extent rc"""

    def __init__(self, shells):
        self.orbs, self.radial = [], []
        for l, rad, rmax in shells:
            for m in range(-l, l + 1):
                self.orbs.append(ORBITAL_NAME[(l, m)])
                self.radial.append(rad)
        self.rc = max(rmax for _, _, rmax in shells) * BOHR_A

    def values(self, v):
        r = np.maximum(np.linalg.norm(v, axis=1), 1e-12)
        rb = r / BOHR_A
        cache, out = {}, []
        for orb, rad in zip(self.orbs, self.radial):
            if id(rad) not in cache:
                cache[id(rad)] = rad(rb) * BOHR_A ** -1.5                   # normalized in A^-3
            out.append(cache[id(rad)] * _ylm(orb, v, r))
        return np.array(out)


def _gauss(lo, hi, h, n, cuts=()):
    """Gauss-Legendre on [lo, hi] in pieces split at the cuts (kinks of the
    integrand), graded near r = 0 (0.05, 0.1, 0.2, ... A, for the compact
    components of d and f shells) and of at most h elsewhere."""
    e = np.concatenate([0.05 * 2.0 ** np.arange(int(np.log2(h / 0.05)) + 1),
                        np.arange(h, hi + h, h), np.asarray(cuts, float)])
    e = np.unique(np.concatenate([[lo, hi], e[(e > lo + 1e-10) & (e < hi - 1e-10)]]))
    x, w = np.polynomial.legendre.leggauss(n)
    half = 0.5 * (e[1:] - e[:-1])[:, None]
    return (half * x + 0.5 * (e[1:] + e[:-1])[:, None]).ravel(), (half * w).ravel()


def _quadrature(A, B, Ra, Rb, h, n, nphi=12):
    """Points and weights over the region where both atoms' orbitals are non-zero:
    spherical about A for A = B, bipolar (r_a, r_b, phi) about the A-B axis
    otherwise (volume element r_a r_b / d)."""
    phi = 2 * np.pi * np.arange(nphi) / nphi
    d = np.linalg.norm(B - A)
    if d < 1e-8:
        r, wr = _gauss(0.0, min(Ra, Rb), h, n)
        ct, wt = np.polynomial.legendre.leggauss(10)
        st = np.sqrt(1 - ct ** 2)
        u = np.stack(np.broadcast_arrays(st[:, None] * np.cos(phi), st[:, None] * np.sin(phi),
                                         ct[:, None] + 0 * phi), -1).reshape(-1, 3)
        w = (wt[:, None] + 0 * phi).ravel() * 2 * np.pi / nphi
        return (A + r[:, None, None] * u[None]).reshape(-1, 3), (wr[:, None] * r[:, None] ** 2 * w).ravel()
    ez = (B - A) / d
    t = np.array([1.0, 0, 0]) if abs(ez[0]) < 0.9 else np.array([0, 1.0, 0])
    ex = t - ez * (t @ ez)
    ex /= np.linalg.norm(ex)
    circle = np.cos(phi)[:, None] * ex + np.sin(phi)[:, None] * np.cross(ez, ex)
    P, W = [], []
    # the r_b range [|r_a - d|, min(r_a + d, Rb)] has kinks at r_a = d and r_a = Rb - d
    ra, wa = _gauss(0.0, Ra, h, n, (d, Rb - d))
    for x, wx in zip(ra, wa):
        lo, hi = abs(x - d), min(x + d, Rb)
        if hi - lo < 1e-10:
            continue
        rb, wb = _gauss(lo, hi, h, n)
        z = (x * x - rb * rb + d * d) / (2 * d)
        rho = np.sqrt(np.clip(x * x - z * z, 0, None))
        P.append((A + z[:, None, None] * ez + rho[:, None, None] * circle).reshape(-1, 3))
        W.append(np.repeat(wx * x * rb * wb / d * 2 * np.pi / nphi, nphi))
    if not P:                               # the spheres barely touch: no common region
        return np.zeros((0, 3)), np.zeros(0)
    return np.concatenate(P), np.concatenate(W)



def position_matrix(atoms, sites, lattice, S0, h=2.0, n=10):
    """{R: X (n, n, 3)} <phi_i,0| r |phi_j,R> (Angstrom, r from the origin of the cell) and the overlap
    of the same quadrature, for the atom pairs whose block of DFTB+'s S(R) is non-zero"""
    first = np.cumsum([0] + [len(a.orbs) for a in sites])
    X, Sq = {}, {}
    for R, ((rpos, S),) in S0.items():
        no = S.shape[0]
        X[R], Sq[R] = np.zeros((no, no, 3)), np.zeros((no, no))
        for a, (_, A) in enumerate(atoms):
            ia = slice(first[a], first[a + 1])
            for b, (_, B0) in enumerate(atoms):
                ib = slice(first[b], first[b + 1])
                if not np.any(S[ia, ib]):
                    continue
                B = B0 + rpos
                if np.linalg.norm(B - A) >= sites[a].rc + sites[b].rc:
                    continue
                pts, w = _quadrature(A, B, sites[a].rc, sites[b].rc, h, n)
                fa = sites[a].values(pts - A) * w
                fb = sites[b].values(pts - B)
                Sq[R][ia, ib] = fa @ fb.T
                for c in range(3):
                    X[R][ia, ib, c] = (fa * pts[:, c]) @ fb.T
    return X, Sq


def position_matrix_mulliken(atoms, norbs, S0):
    """{R: X (n, n, 3)} in the Mulliken (two-centre) approximation, X_ij(R) = (tau_i + tau_j + R)/2 S_ij(R):
    the dipoles of each atom (<s|r|p> on the same atom, ...) are left out; it keeps <i|r|i> = tau_i and
    the translation relation X_ij(R) - X_ji(-R) = R S_ij(R)"""
    tau = np.repeat(np.array([p for _, p in atoms]), norbs, axis=0)
    return {R: 0.5 * (tau[:, None, :] + tau[None, :, :] + rpos[None, None, :]) * S[:, :, None]
            for R, ((rpos, S),) in S0.items()}


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix): integer R, then m n Re(x) Im(x) Re(y) Im(y)
    Re(z) Im(z), m (home-cell orbital) fastest; r is spin diagonal (SP and SOC: two blocks)"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"dftb2wtb.py: <m,0|r|n,R> (Angstrom), {source}\n")
        f.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), XR in X.items():
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = XR[m, n_] if s2 == s else zero
                            f.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s * no + n_ + 1)
                                    + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


def translation_check(X, S0):
    """max |X_ij(R) - X_ji(-R) - R S_ij(R)| over the pairs R, -R (r is not translation invariant)"""
    d = 0.0
    for R, XR in X.items():
        mR = tuple(-v for v in R)
        if mR in X:
            rpos, S = S0[R][0]
            d = max(d, float(np.abs(XR - X[mR].transpose(1, 0, 2) - rpos[None, None, :] * S[:, :, None]).max()))
    return d


# ------------------------------------------------------------------ form factors
# --formfactor: form factors of the basis functions. The Q sets, the file and its writer are copied
# verbatim from wtb_formfactor.py (as in the other interfaces); the integrals are done by the bipolar
# quadrature of the position matrix (see formfactor_file), not on a grid
#
#   F_mn(R; Q) = <m,0| exp(iQ.r) |n,R> = int phi_m(r)^* exp(iQ.r) phi_n(r - R) d^3r,
#
# r measured from the origin of the lattice (the frame of basis_set-*), so that
# the Bloch states have the exact pair densities
# <c k|exp(iQ.r)|c' k'> = sum_mn c_m(k)^* c'_n(k') sum_R exp(ik'.R) F_mn(R; Q),
# Q = k - k' + G (F_mn(R; 0) is the overlap S_mn(R)). Two sets of Q: the direct
# term, every vector of the BSE mesh (--mesh) as its shortest images q - G (as
# bse_q_images of WanTiBEXOS), and the exchange term, the G != 0 with
# hbar^2 G^2/2m <= --ff-ecut.
#
# File dftb_ff.bin, little-endian stream (Fortran access='stream'):
#   character(8) 'WTBFF001'; integer(4) norb, nR, nQ, ndir, nexc, mesh(3);
#   real(8) ecut (eV); real(8) lat(3,3) (lat(:,i) = a_i, A); real(8)
#   tau(3,norb) orbital centres (A); integer(4) R(3,nR) (units of a_i); real(8)
#   Qc(3,nQ) (units of b_i: the ndir direct ones, then the nexc exchange ones);
#   complex(4) F(norb,norb,nR,nQ), F(m,n,iR,iQ) = <m,0|exp(iQ.r)|n,R>

FF_MAGIC = b"WTBFF001"
FF_LIMIT = 1.0e9                  # bytes: above it ask before writing
HB2M2 = 3.80998212                # hbar^2/2m_e, eV A^2
TOL_IMG = 1.0e-3                  # bse_q_images; --ff-img-tol


def recip(lat):
    """rows b_i with a_i.b_j = 2 pi delta_ij"""
    return 2.0 * np.pi * np.linalg.inv(np.asarray(lat, dtype=float)).T


def direct_q(lat, mesh):
    """crystal coordinates of the shortest images q - G of every vector q of
    the mesh, all images of equal length (the choice of bse_q_images)"""
    B = recip(lat)
    mesh = np.asarray(mesh, dtype=int)
    cand = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
    out = []
    for idx in np.ndindex(*mesh):
        d = np.array(idx, float) / mesh
        g = np.rint(d) + cand
        qc = d[None, :] - g
        ql = np.linalg.norm(qc @ B, axis=1)
        out.extend(qc[ql <= ql.min() * (1.0 + TOL_IMG) + 1.0e-6])
    return np.array(out)


def exchange_g(lat, ecut):
    """crystal coordinates (integers) of the G != 0 with hbar^2 G^2/2m <= ecut,
    by length"""
    if ecut <= 0:
        return np.zeros((0, 3))
    B = recip(lat)
    gmax = np.sqrt(ecut / HB2M2)
    n = [int(np.ceil(gmax / np.linalg.norm(b))) + 1 for b in B]
    h = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in n], indexing="ij")).reshape(3, -1).T
    g2 = np.sum((h @ B) ** 2, axis=1)
    keep = (g2 > 1e-12) & (HB2M2 * g2 <= ecut * (1 + 1e-5))   # as in wtb.x: whole stars of G in a rounded lattice
    h, g2 = h[keep], g2[keep]
    return h[np.lexsort((h[:, 2], h[:, 1], h[:, 0], np.round(g2, 9)))].astype(float)


def lattice_vectors(lat, tau, radius, periodic=(True, True, True)):
    """R (units of a_i) for which some pair of orbitals m (cell 0), n (cell R)
    is closer than radius_m + radius_n, by length"""
    lat = np.asarray(lat, float)
    tau = np.asarray(tau, float)
    radius = np.asarray(radius, float)
    reach = 2.0 * radius.max() + (np.linalg.norm(np.ptp(tau, axis=0)) if len(tau) > 1 else 0.0)
    # a box of lattice vectors large enough for that reach
    recl = np.linalg.norm(recip(lat), axis=1) / (2.0 * np.pi)       # 1/(plane spacing)
    nmax = [int(np.ceil(reach * recl[i])) + 1 if periodic[i] else 0 for i in range(3)]
    R = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in nmax], indexing="ij")).reshape(3, -1).T
    # per species-free test: the shortest orbital distance for each R
    d = (R @ lat)[:, None, None, :] + tau[None, None, :, :] - tau[None, :, None, :]
    ok = (np.linalg.norm(d, axis=-1) < radius[None, :, None] + radius[None, None, :]).any(axis=(1, 2))
    R = R[ok]
    return R[np.lexsort((R[:, 2], R[:, 1], R[:, 0], np.abs(R).sum(axis=1)))]


def ff_file_size(norb, nR, nQ):
    header = 8 + 8 * 4 + 8 + 9 * 8 + 3 * 8 * norb + 3 * 4 * nR + 3 * 8 * nQ
    return header + 8 * norb * norb * nR * nQ


def confirm_size(path, norb, nR, nQ, yes, ndir=None, nexc=None, hint=""):
    """print the size the form-factor file will have; above FF_LIMIT ask (or stop)"""
    size = ff_file_size(norb, nR, nQ)
    parts = "" if ndir is None else " ({} direct, {} exchange)".format(ndir, nexc)
    print("form factors: {} will take {:.3f} GB: {} orbitals, {} lattice vectors, {} Q vectors{}".format(
        path, size / 1e9, norb, nR, nQ, parts), flush=True)
    if size <= FF_LIMIT or yes:
        return True
    msg = "{} would take {:.2f} GB, more than 1 GB".format(path, size / 1e9)
    if sys.stdin is not None and sys.stdin.isatty():
        ans = input(msg + ". Write it? [y/N] ")
        if ans.strip().lower() in ("y", "yes"):
            return True
        raise SystemExit("stopped before computing the form factors")
    raise SystemExit(msg + "; run again with --yes to write it anyway (or reduce --mesh or --ff-ecut"
                     + hint + ")")


class FFWriter:
    """the form-factor file: header, then F on a memory map filled pair by pair"""

    def __init__(self, path, lat, tau, R, Qc, ndir, mesh, ecut):
        norb, nR, nQ = len(tau), len(R), len(Qc)
        self.shape = (nQ, nR, norb, norb)            # C order: m fastest = F(m,n,iR,iQ)
        with open(path, "wb") as f:
            f.write(FF_MAGIC)
            np.array([norb, nR, nQ, ndir, nQ - ndir, *mesh], dtype="<i4").tofile(f)
            np.array([ecut], dtype="<f8").tofile(f)
            np.asarray(lat, dtype="<f8").tofile(f)
            np.asarray(tau, dtype="<f8").tofile(f)
            np.asarray(R, dtype="<i4").tofile(f)
            np.asarray(Qc, dtype="<f8").tofile(f)
            self.offset = f.tell()
            f.truncate(self.offset + 8 * int(np.prod(self.shape)))
        self.F = np.memmap(path, dtype="<c8", mode="r+", offset=self.offset, shape=self.shape)

    def close(self):
        self.F.flush()
        del self.F


def read_ff(path):
    """the arrays of a form-factor file; F as a read-only memory map (nQ, nR, n, m)"""
    with open(path, "rb") as f:
        if f.read(8) != FF_MAGIC:
            raise ValueError("{} is not a WanTiBEXOS form-factor file".format(path))
        norb, nR, nQ, ndir, nexc, m1, m2, m3 = np.fromfile(f, dtype="<i4", count=8)
        ecut = float(np.fromfile(f, dtype="<f8", count=1)[0])
        lat = np.fromfile(f, dtype="<f8", count=9).reshape(3, 3)
        tau = np.fromfile(f, dtype="<f8", count=3 * norb).reshape(norb, 3)
        R = np.fromfile(f, dtype="<i4", count=3 * nR).reshape(nR, 3)
        Qc = np.fromfile(f, dtype="<f8", count=3 * nQ).reshape(nQ, 3)
        off = f.tell()
    F = np.memmap(path, dtype="<c8", mode="r", offset=off, shape=(nQ, nR, norb, norb))
    return {"lat": lat, "tau": tau, "R": R, "Qc": Qc, "ndir": int(ndir), "nexc": int(nexc),
            "mesh": (int(m1), int(m2), int(m3)), "ecut": ecut, "F": F}


def formfactor_file(path, atoms, sites, lattice, S0, nspin, mesh, ecut, yes, dim=3, h=1.0, n=10):
    """Writes dftb_ff.bin (see the comment above FF_MAGIC), spin diagonal (SP, SOC: the same functions on
    both spin blocks), by the bipolar quadrature of position_matrix with the weight exp(iQ.r) (as
    gaussian2wtb.py): the basis functions have compact parts near the nucleus (the nodes of Mo 5s, the
    large exponents of the Slater expansions) that a real-space grid does not resolve. Returns
    max |F(R;0) - S(R) of DFTB+|"""
    first = np.cumsum([0] + [len(a.orbs) for a in sites])
    no = int(first[-1])
    tau = np.array([p for ia, (_, p) in enumerate(atoms) for _ in range(first[ia + 1] - first[ia])])
    rad = np.array([sites[ia].rc for ia in range(len(atoms)) for _ in range(first[ia + 1] - first[ia])])
    R = lattice_vectors(lattice, tau, rad, periodic=[d < dim for d in range(3)])
    Qd, Qe = direct_q(lattice, mesh), exchange_g(lattice, ecut)
    Qc = np.vstack([Qd, Qe])
    confirm_size(path, nspin * no, len(R), len(Qc), yes, len(Qd), len(Qe))
    Qcart = Qc @ recip(lattice)                                   # 1/A
    writer = FFWriter(path, lattice, np.vstack([tau] * nspin), R, Qc, len(Qd), mesh, ecut)
    for iR, Rv in enumerate(R):
        for a, (_, A) in enumerate(atoms):
            ia = np.arange(first[a], first[a + 1])
            for b, (_, B0) in enumerate(atoms):
                ib = np.arange(first[b], first[b + 1])
                B = B0 + np.asarray(Rv) @ lattice
                if np.linalg.norm(B - A) >= sites[a].rc + sites[b].rc:
                    continue
                pts, w = _quadrature(A, B, sites[a].rc, sites[b].rc, h, n)
                if not len(w):
                    continue
                fa = sites[a].values(pts - A) * w                 # (na, P)
                fb = sites[b].values(pts - B)                     # (nb, P)
                ph = np.exp(1j * pts @ Qcart.T)                   # (P, nQ)
                F = np.einsum("mp,np,pq->qnm", fa, fb, ph, optimize=True).astype(np.complex64)
                for s_ in range(nspin):
                    writer.F[:, iR, (ib + s_ * no)[:, None], (ia + s_ * no)[None, :]] = F
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        S = S0.get(tuple(int(x) for x in Rv))
        if S is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR])[:no, :no].T - S[0][1]).max()))
    return dS


# ------------------------------------------------------------------ tight-binding file: text or binary (--format)
# The binary layout WTBTB001 of wtb_tbfile.py (BinaryWriter copied verbatim from it, as in siesta2wtb.py; if the
# layout changes there, change it here too): the same H(R), S(R) as the text file, in single precision and only the
# non-zero elements; wtb.x reads it with PARAMS_FORMAT= "binary" (the text file with PARAMS_FORMAT= "text").
TB_MAGIC = b'WTBTB001'
TB_VERSION = 1


def _systype(text):
    return text.strip()[:4].ljust(4).encode('ascii')


class BinaryWriter(object):
    """f = BinaryWriter(fname, systype, scissor, fermi, lattice, rvec, nbasis); f.add(i, j, reH, imH, S) per lattice
    vector in the order of rvec (1-based index arrays and the values of the stored elements); f.close()"""

    def __init__(self, fname, systype, scissor, fermi, lattice, rvec, nbasis):
        rvec = np.asarray(rvec, dtype=np.float64).reshape(-1, 3)
        self.nvec, self.nbasis, self.added, self.stored = len(rvec), int(nbasis), 0, 0
        self.f = open(fname, 'wb')
        self.f.write(TB_MAGIC + struct.pack('<iiiff', TB_VERSION, self.nbasis, self.nvec, scissor, fermi) + _systype(systype))
        self.f.write(np.asarray(lattice, dtype='<f4').reshape(3, 3).tobytes())
        self.f.write(np.ascontiguousarray(rvec.T, dtype='<f4').tobytes())

    def add(self, i, j, reH, imH, S):
        n = len(i)
        self.f.write(struct.pack('<q', n))
        self.f.write(np.asarray(i, dtype='<i4').tobytes())
        self.f.write(np.asarray(j, dtype='<i4').tobytes())
        for a in (reH, imH, S):
            self.f.write(np.asarray(a, dtype='<f4').tobytes())
        self.added += 1
        self.stored += n

    def add_block(self, reH, imH, S):
        """one lattice vector as dense (N, N) arrays [row, column]: the elements where any of the three is non-zero"""
        reH, imH, S = (np.asarray(a, dtype=np.float32) for a in (reH, imH, S))
        col, row = np.nonzero(((reH != 0) | (imH != 0) | (S != 0)).T)         # sorted by column, then row
        self.add(row + 1, col + 1, reH[row, col], imH[row, col], S[row, col])

    def close(self):
        self.f.close()
        if self.added != self.nvec:
            raise RuntimeError('%d lattice vectors written, the header says %d' % (self.added, self.nvec))


def write_tb_binary(path, kind, lat, images, scissor=0.0, fermi=0.0):
    """the binary tight-binding file from images [(Cartesian translation (A), H (N, N) [row, column] eV, S (N, N))];
    returns a short description for the log"""
    images = list(images)
    nb = np.asarray(images[0][1]).shape[0]
    w = BinaryWriter(str(path), kind, float(scissor), float(fermi), lat, [t for t, _, _ in images], nb)
    for _, H, S in images:
        H = np.asarray(H)
        w.add_block(H.real, H.imag if np.iscomplexobj(H) else np.zeros_like(H, dtype=float), np.real(S))
    w.close()
    return "binary, {} of {} elements stored, {:.1f} MB".format(w.stored, len(images) * nb * nb,
                                                                 os.path.getsize(str(path)) / 1e6)


def tb_name(path, fmt):
    """the name of the tight-binding file: the text name, or the same with .bin for the binary layout"""
    if fmt != "binary":
        return path
    p = str(path)
    stem = p[:p.rfind(".")] if "." in os.path.basename(p) else p
    return type(path)(stem + ".bin") if not isinstance(path, str) else stem + ".bin"


FORMAT_HELP = ("layout of the tight-binding file: text (PARAMS_FORMAT= \"text\" in wtb.x) or binary WTBTB001, the same "
               "name with .bin (sparse, single precision; PARAMS_FORMAT= \"binary\"; the layout of siesta2wtb.py and "
               "wtb_tbfile.py) [text]")


def write_wantibexos(h_real, s_real, lattice, tp, scisor, ef, norb, fmt="text"):
    outfile_name = tb_name("dftb.ham", fmt)
    if fmt == "binary":
        how = write_tb_binary(outfile_name, tp, lattice, [(h_real[k][0][0], h_real[k][0][1], s_real[k][0][1])
                                                          for k in h_real], scissor=float(scisor), fermi=float(ef))
        print(f"[OK] Output written successfully to {outfile_name} ({how}).")
        return
    outfile = open(outfile_name, "w")
    outfile.write(f"{tp}\n")
    outfile.write(f"{scisor}\n")
    outfile.write(f"{ef}\n")
    for i in range(3):
        outfile.write(f"{lattice[i][0]:.8f} {lattice[i][1]:.8f} {lattice[i][2]:.8f}\n")
    ikey = next(iter(h_real))
    outfile.write(f"{len(h_real[ikey][0][1])}\n")
    outfile.write(f"{len(h_real)}\n")
    outfile.write(f"#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
    for k in h_real.keys():
        h_matrix = h_real[k][0][1]
        s_matrix = s_real[k][0][1]
        rpoints = h_real[k][0][0]
        nb = h_matrix.shape[0]
        for j in range(nb):                    # row index i fastest: the order wtb.x reads
            for i in range(nb):
                el = h_matrix[i, j]
                outfile.write(f"{rpoints[0]:.8f}  {rpoints[1]:.8f}  {rpoints[2]:.8f} {i+1}  {j+1}  "
                              f"{el.real:.8f}  {el.imag:.8f}  {s_matrix[i, j].real:.8f}\n")
    outfile.close()
    print(f"[OK] Output written successfully to {outfile_name}.")
    return

def write_extras(args, geo, S0, norb_at, lattice, kind):
    """--rmatrix (mulliken or wfc) and --formfactor"""
    if not (args.rmatrix or args.formfactor or args.orbitals):
        return
    nspin = 1 if kind == "NP" else 2
    atoms = read_gen(geo)
    sites = None
    if args.wfc is not None and (args.rmatrix == "wfc" or args.formfactor or args.orbitals):
        wfc, source = read_basis(args.wfc)
        sites = []
        for (sp, _), n in zip(atoms, norb_at):
            nsh = int(round(np.sqrt(n)))
            if sp not in wfc:
                raise SystemExit(f"{args.wfc}: no basis functions for {sp} (it has {', '.join(wfc)})")
            if len(wfc[sp]) < nsh:
                raise SystemExit(f"{args.wfc}: {sp} has {len(wfc[sp])} shells, the run uses {nsh}")
            sites.append(WfcAtom(wfc[sp][:nsh]))
    if args.orbitals:
        write_orbitals("dftb_orb.npz", lattice, kind, "basis_set-" + kind,
                       [(p, s.rc, s.values, len(s.orbs)) for (_, p), s in zip(atoms, sites)])
    if args.rmatrix == "mulliken":
        X = position_matrix_mulliken(atoms, norb_at, S0)
        write_rmatrix("dftb_r.dat", X, nspin, "Mulliken approximation (tau_i + tau_j + R)/2 S_ij(R)")
        print("[INFO] Created dftb_r.dat (BSE_CENTER_FILE; Mulliken approximation, no on-site dipoles); "
              "max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {:.1e} A".format(translation_check(X, S0)))
    elif args.rmatrix == "wfc":
        X, Sq = position_matrix(atoms, sites, lattice, S0)
        dS = max(float(np.abs(Sq[R] - S0[R][0][1]).max()) for R in X)
        write_rmatrix("dftb_r.dat", X, nspin, "quadrature of the basis functions of " + source)
        print("[INFO] Created dftb_r.dat (BSE_CENTER_FILE; quadrature of the basis functions of {}); max |S(quadrature) - "
              "S(DFTB+)| = {:.1e}, max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {:.1e} A".format(
                  source, dS, translation_check(X, S0)))
        if dS > 1e-3:
            print("[WARNING] the overlap of the wfc functions differs from DFTB+'s S(R): is the wfc file the one "
                  "of this Slater-Koster set?")
    if args.formfactor:
        dS = formfactor_file("dftb_ff.bin", atoms, sites, lattice, S0, nspin, tuple(args.mesh), args.ff_ecut, args.yes)
        print("[INFO] Created dftb_ff.bin (BSE_FF_FILE; bipolar quadrature); max |F(R;0) - S(DFTB+)| = {:.1e}".format(dS))


# >>> wtb_orbitals
# ------------------------------------------------------------------ orbitals in real space (--orbitals)
# File <name>-<TYPE>_orb.npz, read by utils/plot_exciton.py --orbitals; layout in wtb_orbitals.py (this block is
# copied verbatim from it).
ORB_HELP = ("also write <name>-<TYPE>_orb.npz, the radial functions of the basis orbitals, to plot excitons in real "
            "space (plot_exciton.py real --orbitals)")
ORB_ONLY_HELP = ("write only the file of --orbitals: the other files in the output folder are not touched")


def ylm_basis(l, m, u):
    """real harmonic with the sign of its name (px ~ +x), m = -l..l, at the unit vectors u (n, 3)"""
    from math import factorial, pi, sqrt
    from scipy.special import lpmv
    a = abs(m)
    y = sqrt((2 * l + 1) / (4 * pi) * factorial(l - a) / factorial(l + a)) * (-1) ** a * lpmv(a, l, np.clip(u[:, 2], -1, 1))
    if m:
        ph = a * np.arctan2(u[:, 1], u[:, 0])
        y = sqrt(2.0) * y * (np.cos(ph) if m > 0 else np.sin(ph))
    return y


def radial_tables(rc, values, lms, tol=1e-5):
    """(r, f (norb, nr)) of the orbitals of one atom from values(v) -> (norb, npoints), v relative to the atom (A): each
    one along the direction where its harmonic is largest, on r = rc x^2 refined until the spline gives the values
    between the points; then compared with values() at random points, which also tests l, m, the order and the signs"""
    from scipy.interpolate import CubicSpline
    rng = np.random.default_rng(1)
    dirs = rng.normal(size=(400, 3))
    dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    best = {}
    for lm in set(lms):
        y = ylm_basis(*lm, dirs)
        i = int(np.argmax(np.abs(y)))
        best[lm] = (dirs[i], y[i])

    def radial(r):
        out = np.empty((len(lms), len(r)))
        for lm, (u, y) in best.items():
            idx = [i for i, x in enumerate(lms) if x == lm]
            out[idx] = np.real(np.asarray(values(r[:, None] * u))[idx]) / y
        return out

    n = 200
    while True:
        r = 1e-5 + (rc * (1 - 1e-12) - 1e-5) * np.linspace(0, 1, n + 1) ** 2
        f = radial(r)
        mid = 0.5 * (r[1:] + r[:-1])
        scale = np.abs(f).max(axis=1)
        if np.any(scale == 0) or not np.isfinite(f).all():
            raise SystemExit("--orbitals: an orbital is zero or not finite along its own harmonic (wrong l, m?)")
        spline = CubicSpline(r, f, axis=1)
        if np.all(np.abs(spline(mid) - radial(mid)).max(axis=1) < tol * scale) or n >= 6400:
            break
        n *= 2
    v = rng.normal(size=(600, 3))
    v *= ((1e-4 + (rc - 1e-4) * rng.random(600) ** 2) / np.linalg.norm(v, axis=1))[:, None]
    d = np.linalg.norm(v, axis=1)
    y = np.array([ylm_basis(l, m, v / d[:, None]) for l, m in lms])
    dev = float((np.abs(spline(d) * y - values(v)).max(axis=1) / scale).max())
    return r, f, dev


def write_orbitals(path, lat, kind, basis_set, *channels):
    """channels: one list of atoms (the same for both spins) or two, up and down; atoms: [(centre, rc, values, number of
    orbitals)] in the order of basis_set, the file just written, which gives l and m; lengths in A. Stops when the file
    does not reproduce values()"""
    try:
        rows = [x.split() for x in open(basis_set) if x.strip() and not x.lstrip().startswith("#")]
        lms = [(int(x[5]), int(x[6])) for x in rows]
    except (OSError, ValueError, TypeError) as e:
        raise SystemExit("--orbitals needs the l, m of every orbital in basis_set: %s" % e)
    nspin = 1 if kind == "NP" else 2
    channels = [list(c) for c in channels] * (nspin if len(channels) == 1 else 1)
    if sum(a[3] for c in channels for a in c) != len(lms):
        raise SystemExit("--orbitals: the basis functions are not those of %s" % basis_set)
    tau, lm, spin, table, rs, fs, known, done, worst = [], [], [], [], [], [], {}, {}, 0.0
    for s, atoms in enumerate(channels):
        for centre, rc, values, n in atoms:
            own = tuple(lms[len(lm):len(lm) + n])
            key = (id(getattr(values, "__self__", values)), own)                 # atoms of one species: once
            if key not in done:
                done[key] = radial_tables(rc, values, own)
            r, f, dev = done[key]
            worst = max(worst, dev)
            for (l, m), fi in zip(own, f):
                tag = (len(r), rc, tuple(np.round(fi[:: max(1, len(r) // 50)] / np.abs(fi).max(), 6)), round(float(np.abs(fi).max()), 6))
                if tag not in known:
                    known[tag] = len(rs)
                    rs.append(r)
                    fs.append(fi)
                tau.append(centre)
                lm.append((l, m))
                spin.append(s)
                table.append(known[tag])
    if worst > 1e-3:
        raise SystemExit("--orbitals: the radial functions do not reproduce the orbitals (deviation %.1e): the l, m of "
                         "the basis do not match them, or they are not of the form R(r) Y_lm" % worst)
    lm = np.array(lm)
    # not compressed: read by lowdin2wtb.F90 too
    np.savez(path, format=1, lat=np.asarray(lat, float), kind=kind, tau=np.array(tau, float), l=lm[:, 0], m=lm[:, 1],
             spin=np.array(spin), table=np.array(table), start=np.cumsum([0] + [len(r) for r in rs]),
             r=np.concatenate(rs), f=np.concatenate(fs))
    print("written: %s (plot_exciton.py --orbitals; %d orbitals, %d radial functions; deviation %.1e)"
          % (path, len(tau), len(rs), worst))
# <<< wtb_orbitals


# --ff-only: the converter writes everything into a temporary folder and only the form factors are kept
_FF_ONLY = []


def ff_only_dir(dest):
    """a temporary folder inside dest for all the outputs; ff_only_finish() moves the *_ff.bin and *_orb.npz to dest and discards
    the rest, so the other files already in dest are not touched"""
    import os
    import tempfile
    dest = os.path.abspath(dest)
    os.makedirs(dest, exist_ok=True)
    tmp = tempfile.TemporaryDirectory(prefix=".ff-only-", dir=dest)
    _FF_ONLY.append((tmp, dest, os.getcwd()))
    print("--ff-only/--orbitals-only: the other files are written to a temporary folder and discarded")
    return tmp.name


def ff_only_finish():
    import os
    for tmp, dest, cwd in _FF_ONLY:
        os.chdir(cwd)
        for f in os.listdir(tmp.name):
            if f.endswith(("_ff.bin", "_orb.npz")):
                os.replace(os.path.join(tmp.name, f), os.path.join(dest, f))
                print("only {} was written".format(os.path.join(dest, f)))
        tmp.cleanup()
    del _FF_ONLY[:]


def main():
    # Set up the command-line argument parser
    parser = argparse.ArgumentParser(
        description="DFTB+ -> WanTiBEXOS tight-binding input (DFT= \"S\"): reads the real-space Hamiltonian and\n"
                    "overlap that DFTB+ writes with WriteRealHS = Yes (hamreal1.dat [, hamreal2.dat], overreal.dat)\n"
                    "and writes dftb.ham (H(R) and S(R), eV) and basis_set-NP/SP/SOC. DFTB+ does not write the\n"
                    "real-space H with spin-orbit coupling: --soc adds its on-site SOC term (the SpinOrbit\n"
                    "block of dftb_in.hsd) to the scalar H(R).",
        epilog="Examples:\n"
               "  python dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat --lat lattice.dat\n"
               "  python dftb2wtb.py --spin sp --ham-s1 hamreal1.dat --ham-s2 hamreal2.dat --overlap overreal.dat \\\n"
               "         --lat lattice.dat --ef -4.5\n"
               "  python dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat --lat lattice.dat \\\n"
               "         --geo geo.gen --soc dftb_in.hsd",
        formatter_class=argparse.RawTextHelpFormatter)

    # Add version flag
    parser.add_argument('--version', action='version', version=f'%(prog)s {__version__}')

    parser.add_argument("--spin", type=str, required=True, choices=["sp", "np"], help="Calculation type: np (spin unpolarized) or sp (spin polarized,\n"
                                                                                       "needs --ham-s2)")
    parser.add_argument("--ham-s1", type=str, required=True, help="Real-space Hamiltonian written by DFTB+ (hamreal1.dat);\n"
                                                                         "for --spin sp, the spin-up channel")
    parser.add_argument("--ham-s2", type=str, required=False, help="Real-space Hamiltonian of the spin-down channel (hamreal2.dat);\n"
                                                                            "required with --spin sp only")
    parser.add_argument("--overlap", type=str, required=True, help="Real-space overlap written by DFTB+ (overreal.dat)")
    parser.add_argument("--lat", type=str, required=True, help="File with the three lattice vectors of the cell (Angstrom),\n"
                                                                     "one per line")
    parser.add_argument("--ef", type=float, required=False, help="Fermi energy in eV written in the header of dftb.ham [0.0]")
    parser.add_argument("--sc", type=float, required=False, help="Scissor operator in eV written in the header of dftb.ham [0.0]")
    parser.add_argument("--geo", type=str, required=False,
                        help="DFTB+ geometry (.gen) used to write basis_set-NP/SP\n"
                             "[geo_end.gen, else geo.gen, next to --ham-s1; without it the basis file is skipped]")

    parser.add_argument("--soc", type=str, required=False, metavar="HSD",
                        help="Add the spin-orbit coupling of DFTB+ and write a SOC file (2n x 2n, spin up\n"
                             "block first): HSD is the dftb_in.hsd of the SOC run, or any file with its\n"
                             "SpinOrbit block (xi of each shell, Hartree unless [eV]; Dual = Yes|No).\n"
                             "Needs --spin np, the H(R) of the scalar run and the geometry (--geo)")
    parser.add_argument("--rmatrix", choices=["mulliken", "wfc"], required=False,
                        help="Also write dftb_r.dat, the position matrix <i,0|r|j,R> of the basis\n"
                             "(BSE_CENTER_FILE). Two methods:\n"
                             "  mulliken: approximation X_ij(R) = (tau_i + tau_j + R)/2 S_ij(R) from the\n"
                             "            positions and DFTB+'s S(R); no extra file, but it leaves out the\n"
                             "            dipoles inside each atom (s-p, p-d on the same atom);\n"
                             "  wfc:      exact, by quadrature of the basis functions; needs --wfc.\n"
                             "Both need the geometry (--geo)")
    parser.add_argument("--wfc", type=str, required=False, metavar="FILE",
                        help="For --rmatrix wfc and --formfactor: the basis functions of the Slater-Koster set,\n"
                             "either (1) a folder with the radial functions sktwocnt used to make the .skf files\n"
                             "(skprogs grid format: <species>/<species>_<n><l>.dat, e.g. Mo/Mo_4d.dat; the exact\n"
                             "orbitals), or (2) " + WFC_HELP.replace("; ", ";\n") + ".\n"
                             "The overlap of these functions is checked against DFTB+'s S(R) (printed)")
    parser.add_argument("--formfactor", action="store_true",
                        help="Also write dftb_ff.bin, the form factors <i,0|exp(iQ.r)|j,R> of the basis\n"
                             "(BSE_FF_FILE), by bipolar quadrature of the basis functions; needs --wfc,\n"
                             "--mesh and the geometry")
    parser.add_argument("--mesh", type=int, nargs=3, metavar=("NGX", "NGY", "NGZ"), default=None,
                        help="--formfactor: the k-point mesh of the BSE (required with --formfactor)")
    parser.add_argument("--ff-ecut", type=float, default=100.0,
                        help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    parser.add_argument("--yes", action="store_true",
                        help="--formfactor: write the file even when it exceeds 1 GB")
    parser.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    parser.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    parser.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    parser.add_argument("--orbitals", action="store_true", help=ORB_HELP)
    parser.add_argument("--orbitals-only", action="store_true", help=ORB_ONLY_HELP)
    args = parser.parse_args()
    if not args.ff_img_tol >= 0.0:
        parser.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = args.ff_img_tol
    if args.orbitals_only:
        if args.ff_only:
            parser.error("choose --ff-only or --orbitals-only")
        args.orbitals, args.formfactor, args.rmatrix, args.format = True, False, None, "binary"
        for key in ("ham_s1", "ham_s2", "overlap", "lat", "geo", "wfc", "soc"):
            if getattr(args, key):
                setattr(args, key, os.path.abspath(getattr(args, key)))
        os.chdir(ff_only_dir("."))
    if args.ff_only:
        args.formfactor, args.rmatrix, args.format = True, None, "binary"
        for key in ("ham_s1", "ham_s2", "overlap", "lat", "geo", "wfc", "soc"):
            if getattr(args, key):
                setattr(args, key, os.path.abspath(getattr(args, key)))
        os.chdir(ff_only_dir("."))
    if (args.rmatrix == "wfc" or args.formfactor or args.orbitals) and args.wfc is None:
        parser.error("{} needs the basis functions of the Slater-Koster set, which the .skf files do not contain: "
                     "--wfc with either the folder of radial functions that sktwocnt used to make the .skf files "
                     "(skprogs grid format, <species>/<species>_<n><l>.dat) or {}. Without them, --rmatrix mulliken "
                     "gives the approximate position matrix (there is no approximate form factor)".format(
                         "--formfactor" if args.formfactor else "--rmatrix wfc", WFC_HELP))
    if args.formfactor and args.mesh is None:
        parser.error("--formfactor needs --mesh NGX NGY NGZ, the k-point mesh of the BSE")

    # verify that input-ham-s2 is required
    if args.spin == "sp" and args.ham_s2 is None:
        parser.error("--ham-s2 is required if --spin is 'sp'.")
        exit()

    if args.soc is not None and args.spin != "np":
        parser.error("--soc takes the scalar spin-unpolarized run: use --spin np")

    if args.spin == "np" and args.ham_s2 is not None:
        parser.error("--spin np do not required --ham-s2. Do you mean --spin sp?")
        exit()

    stp = args.spin
    latticefile = args.lat
    ef = "0.000000"    # Standard Value
    sc = "0.000000"    # You can make this configurable too if needed
    if args.ef is not None:
        ef = str(args.ef)
    if args.sc is not None:
        sc = str(args.sc)

    geo = args.geo
    if geo is None:
        here = os.path.dirname(os.path.abspath(args.ham_s1))
        geo = next((os.path.join(here, g) for g in ("geo_end.gen", "geo.gen")
                    if os.path.exists(os.path.join(here, g))), None)

    print_header()
    print(f"\n[INFO] Spin-polarized mode: {'Yes (sp)' if stp == 'sp' else 'No (np)'}\n")

    lattice = np.array(read_file(latticefile), dtype=float)
    hb1, norb_at = read_realhs(args.ham_s1)
    sb, _ = read_realhs(args.overlap)
    shift = cell_shift(geo, lattice, len(norb_at))
    norb = sum(norb_at)
    print("\n[INFO] Overlap matrix in real space...")
    real_S = full_cells(sb, norb_at, lattice, shift)
    S0 = real_S                                    # scalar S(R), for --rmatrix and --formfactor
    if (args.rmatrix or args.formfactor or args.orbitals) and (geo is None or not os.path.exists(geo)):
        raise SystemExit("--rmatrix/--formfactor need the geometry (--geo geo_end.gen): the positions of the atoms")
    if stp == 'np':
        tp = 'NP'
        print("\n[INFO] Hamiltonian matrix in real space (Hartree -> eV)...")
        real_H = full_cells(hb1, norb_at, lattice, shift, HARTREE_EV)

        if args.soc is not None:
            if geo is None or not os.path.exists(geo):
                raise SystemExit("--soc needs the geometry (--geo geo_end.gen) for the species of the atoms")
            atoms, norbs = read_gen(geo), atom_norbs(args.ham_s1)
            xi, dual = read_spin_orbit(args.soc)
            print("\n[INFO] Spin-orbit coupling from {} (Dual = {}): {}".format(
                args.soc, "Yes" if dual else "No",
                "; ".join("{} xi = {} eV".format(k, " ".join("%.5f" % x for x in v)) for k, v in xi.items())))
            V = soc_hamiltonian(atoms, norbs, xi)
            real_H, real_S = add_soc(real_H, real_S, V, dual)
            tp = 'SOC'

        print("\n[INFO] Writing Wantibexos Format...")
        write_wantibexos(real_H, real_S, lattice, tp, sc, ef, norb, args.format)
        bname, why = write_basis_set(geo, args.ham_s1, tp)
        print("[INFO] {} ({})".format("Created " + bname if bname else "basis_set not written", why))
        write_extras(args, geo, S0, norb_at, lattice, tp)

        print("\n[DONE] All tasks completed.\n")
        print_footer()

    elif stp == 'sp':
        tp = 'SP'
        hb2, _ = read_realhs(args.ham_s2)
        print("\n[INFO] Hamiltonian matrices (spin 1, spin 2) in real space (Hartree -> eV)...")
        real_H_s1 = full_cells(hb1, norb_at, lattice, shift, HARTREE_EV)
        real_H_s2 = full_cells(hb2, norb_at, lattice, shift, HARTREE_EV)
        real_over = real_S
        
        print("\n[INFO] Building Block Hamiltonian Matrices...")
        real_H = h_block(real_H_s1, real_H_s2)
        real_S = h_block(real_over, real_over)
        print("[OK] Block matrices completed without errors.")
        
        print("\n[INFO] Writing Wantibexos Format...")
        write_wantibexos(real_H, real_S, lattice, tp, sc, ef, norb, args.format)
        bname, why = write_basis_set(geo, args.ham_s1, tp)
        print("[INFO] {} ({})".format("Created " + bname if bname else "basis_set not written", why))
        write_extras(args, geo, S0, norb_at, lattice, tp)

        print("\n[DONE] All tasks completed.\n")
        print_footer()

if __name__ == "__main__":
    main()
    ff_only_finish()
