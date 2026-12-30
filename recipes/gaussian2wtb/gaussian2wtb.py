#!/usr/bin/env python3
"""Gaussian 16 (PBC, Gaussian basis) H(R) and S(R) -> WanTiBEXOS tight-binding file and basis file.

    python3 gaussian2wtb.py RUN.fchk RUN.log [-o OUTDIR] [--name gaussian] [--efermi EV] [--vacuum 15]
                            [--overlap log|quadrature] [--rmatrix]
                            [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100] [--yes]]

What the Gaussian run must have (the flags this interface needs):

    %chk=RUN.chk
    #p PBEPBE/6-31G(d) 5D 7F iop(3/33=4) SCF=Tight
    ... atoms ...
    Tv  a1x a1y a1z          (1, 2 or 3 translation vectors: periodic boundary conditions)
    Tv  a2x a2y a2z

  then  formchk RUN.chk RUN.fchk

  - iop(3/33=4): prints in RUN.log the overlap of every cell (*** Overlap *** ... for IMat= N, the
    lower triangle) and before it the table 'PBC matrix indices:' (IMat -> cell n1 n2 n3). Without it
    the overlap S(R) of the cells is not available (the .fchk and Output=MatrixElement do not have it).
  - formchk: RUN.fchk has the final Fock (Kohn-Sham) matrix of every cell with full precision
    ('Alpha Fock matrix', 'Beta Fock matrix' for an unrestricted run: NMtPBC lower triangles), the list
    of cells ('Integer PBC data': 21 integers, then NCel cells of 3 integers; the first NMtPBC are the
    cells of the matrices, in the order of the table of the log), the basis and the geometry.
  - 5D 7F: spherical d and f functions (recommended; with 6D/10F the Cartesian functions are written
    with the names dxx dyy dzz dxy dxz dyz, outside the convention of the other interfaces).
  - iop(5/33=3) (prints the Fock matrix of every cell at every SCF cycle) is not needed: the .fchk has
    the final one. pop=full is not needed either (in PBC it does not print the orbital labels).
  - Unrestricted (UPBEPBE ...): SP. There is no SOC (Gaussian has no spin-orbit in periodic DFT).

Writes

  <name>-<TYPE>.dat   H(R) - E_F S(R) and S(R) in the non-orthogonal WanTiBEXOS layout (as
                      siesta2wtb.py --format text, DFT= S), eV and Angstrom, Fermi level 0
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: <m,0|r|n,R> (Angstrom, absolute), bipolar quadrature of the
                      basis of the .fchk (as cp2k2wtb.py)
  <name>-<TYPE>_ff.bin with --formfactor: <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE), by the same bipolar
                      quadrature (a real-space grid cannot resolve the core functions of all-electron
                      Gaussian bases)

--rmatrix, --formfactor and --overlap quadrature rebuild the basis from the .fchk (exponents,
contraction coefficients, P(S=P) coefficients of SP shells; coefficients on normalized primitives,
each contraction normalized; spherical functions only: 5D 7F) and print the overlap of the
quadrature against the S of the log. --overlap quadrature writes that S (~1e-8) instead of the
6-digit one of the log.

Each cell's matrix is printed and stored as a lower triangle; for a cell R the full matrix is
M(R) = L(R) + L(-R)^T - diag L(R) (the cells come in pairs R, -R). H_ij(R) = <i,0|H|j,R>. The S of the
log has 6 significant digits (Gaussian's D format).

Energy zero E_F: Gaussian does not write a Fermi level of the k mesh, so the script diagonalizes
H(k), S(k) on a k mesh (--fermi-mesh, default 12 along each periodic direction), fills the electrons
of the .fchk and takes the midgap (gap > 1 meV) or the Fermi level; or --efermi.

Orbitals (Gaussian): atom by atom (shell to atom map), the shells in the order of the basis, in each
shell: s; p: x y z; SP: s x y z; 5D: d0 d+1 d-1 d+2 d-2 (dz2 dxz dyz dx2-y2 dxy); 7F: f0 f+1 f-1 f+2 f-2
f+3 f-3. basis_set-* names them in the (l, m) convention of sisl; H is left in Gaussian's order.

Lattice: the translation vectors of the .fchk; for 1D and 2D systems the missing vectors are made
orthogonal to the periodic ones with length max(20 A, extent of the atoms + --vacuum).

Needs numpy.
"""
import argparse
import re
import sys
from pathlib import Path

import struct
import os
import numpy as np

HARTREE = 27.211386245988          # eV
BOHR = 0.529177210903              # Angstrom
SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se "
           "Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho "
           "Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()

ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}
# Gaussian's functions of each shell type (fchk 'Shell types'): (l, m) or (l, name) for Cartesian ones
SHELL_FUNCS = {0: [(0, 0)], 1: [(1, 1), (1, -1), (1, 0)], -1: [(0, 0), (1, 1), (1, -1), (1, 0)],
               -2: [(2, 0), (2, 1), (2, -1), (2, 2), (2, -2)],
               2: [(2, "dxx"), (2, "dyy"), (2, "dzz"), (2, "dxy"), (2, "dxz"), (2, "dyz")],
               -3: [(3, 0), (3, 1), (3, -1), (3, 2), (3, -2), (3, 3), (3, -3)],
               3: [(3, n) for n in ("fxxx", "fyyy", "fzzz", "fxyy", "fxxy", "fxxz", "fxzz", "fyzz", "fyyz", "fxyz")]}


def orbital_name(l, m):
    if isinstance(m, str):
        return m
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


# ------------------------------------------------------------------ .fchk
def read_fchk(path):
    """{name: scalar or array} of a formatted checkpoint file"""
    out, lines = {}, Path(path).read_text().splitlines()
    i = 2
    while i < len(lines):
        l = lines[i]
        m = re.match(r"(.{40})\s*([IRC])\s+(N=)?\s*(\S+)", l)
        if not m:
            i += 1
            continue
        name, typ, arr, val = m.group(1).strip(), m.group(2), m.group(3), m.group(4)
        if arr:
            n = int(val)
            vals, i = [], i + 1
            while len(vals) < n and i < len(lines):
                vals += lines[i].split() if typ != "C" else [lines[i]]
                i += 1
            if typ == "I":
                out[name] = np.array(vals[:n], int)
            elif typ == "R":
                out[name] = np.array([float(v.replace("D", "E")) for v in vals[:n]])
            else:
                out[name] = "".join(vals)
        else:
            out[name] = int(val) if typ == "I" else float(val.replace("D", "E")) if typ == "R" else val
            i += 1
    return out


def basis_labels(f):
    """[(symbol, xyz A, l, m)] per basis function, from the shells of the .fchk"""
    Z = f["Atomic numbers"]
    xyz = f["Current cartesian coordinates"].reshape(-1, 3) * BOHR
    out = []
    for t, a in zip(f["Shell types"], f["Shell to atom map"] - 1):
        if int(t) not in SHELL_FUNCS:
            raise SystemExit(f"shell type {t} (l > 3) is not supported")
        out += [(SYMBOLS[Z[a]], xyz[a], l, m) for l, m in SHELL_FUNCS[int(t)]]
    if len(out) != f["Number of basis functions"]:
        raise SystemExit("basis count mismatch between the shells and 'Number of basis functions'")
    return out


def cells_of(f):
    ip = f["Integer PBC data"]
    nmt, ncel = int(ip[1]), int(ip[3])
    return [tuple(int(x) for x in c) for c in ip[21:21 + 3 * ncel].reshape(-1, 3)[:nmt]]


def lattice(f, vacuum):
    """3 lattice vectors (A, rows): the translation vectors, completed for 1D/2D"""
    tv = f["Translation vectors"].reshape(-1, 3) * BOHR
    npd = int(f["Number of translation vectors"])
    tv = tv[:npd]
    xyz = f["Current cartesian coordinates"].reshape(-1, 3) * BOHR
    cell = [v for v in tv]
    while len(cell) < 3:
        if len(cell) == 1:
            t = np.array([0.0, 0.0, 1.0]) if abs(cell[0][2]) < 0.9 * np.linalg.norm(cell[0]) else np.array([1.0, 0, 0])
            v = np.cross(cell[0], t)
        else:
            v = np.cross(cell[0], cell[1])
        v = v / np.linalg.norm(v)
        ext = np.ptp(xyz @ v) if len(xyz) > 1 else 0.0
        cell.append(v * max(20.0, ext + vacuum))
    return np.array(cell), npd


def full_matrices(tri, cells, n):
    """{R: full (n, n)} from the lower triangles of the cells (pairs R, -R)"""
    il = np.tril_indices(n)
    L = {}
    for c, t in zip(cells, tri):
        M = np.zeros((n, n))
        M[il] = t
        L[c] = M
    out = {}
    for c in cells:
        mc = tuple(-x for x in c)
        if mc not in L:
            raise SystemExit(f"cell {c} has no partner {mc} in the list")
        out[c] = L[c] + L[mc].T - np.diag(np.diag(L[c]))
    return out


# ------------------------------------------------------------------ .log (overlap)
def read_log_overlap(path, n):
    """(cells of 'PBC matrix indices', [lower triangle (n(n+1)/2,)] per IMat) streamed from a log made
    with iop(3/33=4); the last block of each IMat is kept"""
    il = np.tril_indices(n)
    cells, tri = None, {}
    with open(path, errors="replace") as fh:
        line = fh.readline()
        while line:
            if line.startswith(" PBC matrix indices:") and cells is None:
                cols = []
                line = fh.readline()
                while line.strip() and all(t.lstrip("-").isdigit() for t in line.split()):
                    rows = [fh.readline().split()[1:] for _ in range(3)]
                    cols += list(zip(*[[int(x) for x in r] for r in rows]))
                    line = fh.readline()
                cells = [tuple(c) for c in cols]
                continue
            m = re.match(r" \*\*\* Overlap \*\*\*\s+\d+ for IMat=\s*(\d+):", line)
            if m:
                imat = int(m.group(1)) - 1
                M = np.zeros((n, n))
                line = fh.readline()
                while line and line.split() and all(t.isdigit() for t in line.split()):
                    cidx = [int(t) - 1 for t in line.split()]
                    line = fh.readline()
                    while line and line.split() and line.split()[0].isdigit() and \
                            not all(t.isdigit() for t in line.split()):
                        p = line.split()
                        r = int(p[0]) - 1
                        for cj, v in zip(cidx, p[1:]):
                            M[r, cj] = float(v.replace("D", "E"))
                        line = fh.readline()
                tri[imat] = M[il]
                continue
            line = fh.readline()
    if cells is None or not tri:
        raise SystemExit(f"{path}: no 'PBC matrix indices' / '*** Overlap ***' blocks: run Gaussian with "
                         "iop(3/33=4) (see the header of this script)")
    return cells, [tri[i] for i in range(len(tri))]


# ------------------------------------------------------------------ Gaussian basis (--rmatrix, --formfactor, --overlap)
def ylm_real(l, u):
    """real spherical harmonics m = -l..l (CP2K's spherical functions, the convention of sisl;
    plain Cartesian signs) at the unit vectors u (n, 3): (2l+1, n)"""
    x, y, z = u[:, 0], u[:, 1], u[:, 2]
    pi = np.pi
    if l == 0:
        return np.full((1, len(x)), np.sqrt(1 / (4 * pi)))
    if l == 1:
        return np.sqrt(3 / (4 * pi)) * np.array([y, z, x])
    if l == 2:
        return np.array([np.sqrt(15 / (4 * pi)) * x * y, np.sqrt(15 / (4 * pi)) * y * z,
                         np.sqrt(5 / (16 * pi)) * (3 * z * z - 1), np.sqrt(15 / (4 * pi)) * x * z,
                         np.sqrt(15 / (16 * pi)) * (x * x - y * y)])
    if l == 3:
        return np.array([np.sqrt(35 / (32 * pi)) * y * (3 * x * x - y * y), np.sqrt(105 / (4 * pi)) * x * y * z,
                         np.sqrt(21 / (32 * pi)) * y * (5 * z * z - 1), np.sqrt(7 / (16 * pi)) * z * (5 * z * z - 3),
                         np.sqrt(21 / (32 * pi)) * x * (5 * z * z - 1), np.sqrt(105 / (16 * pi)) * z * (x * x - y * y),
                         np.sqrt(35 / (32 * pi)) * x * (x * x - 3 * y * y)])
    raise SystemExit(f"l = {l} shells are not supported by --rmatrix/--formfactor")


class Species:
    """the contracted spherical Gaussians of one atom from the .fchk (Angstrom units): coefficients on
    normalized primitives, each contraction normalized; the functions in Gaussian's order (s; p x y z;
    SP s x y z; 5D d0 d+1 d-1 d+2 d-2; 7F f0 f+1 f-1 ...) with the usual real harmonics (the names of
    basis_set-*); rc where |R(r)| r < tol"""

    def __init__(self, shells, tol=1e-7):
        from math import gamma
        self.funcs = []                     # per shell part: (l, [m in Gaussian's order], exponents, coeffs)
        rc = 0.0
        r = np.linspace(0.01, 40.0, 8000)
        for t, a, c, cp in shells:
            parts = [(0, [0], c), (1, [1, -1, 0], cp)] if t == -1 else [(abs(t), [m for _, m in SHELL_FUNCS[t]], c)]
            for l, ms, cc in parts:
                aa = np.asarray(a, float) / BOHR ** 2
                prim = np.sqrt(2 * (2 * aa) ** (l + 1.5) / gamma(l + 1.5))
                w = np.asarray(cc, float) * prim
                norm = np.sum(np.outer(w, w) * gamma(l + 1.5) / (2 * (aa[:, None] + aa[None, :]) ** (l + 1.5)))
                w = w / np.sqrt(norm)
                self.funcs.append((l, ms, aa, w))
                f = np.abs((w[None, :] * np.exp(-np.outer(r * r, aa))).sum(axis=1) * r ** l) * r
                rc = max(rc, r[np.nonzero(f > tol)[0][-1]] if np.any(f > tol) else 1.0)
        self.rc = rc
        self.norb = sum(len(ms) for _, ms, _, _ in self.funcs)

    def values(self, v):
        d = np.linalg.norm(v, axis=1)
        u = v / np.maximum(d, 1e-12)[:, None]
        out = []
        for l, ms, aa, w in self.funcs:
            R = (w[None, :] * np.exp(-np.outer(d * d, aa))).sum(axis=1) * d ** l
            Y = ylm_real(l, u)                                   # m = -l..l
            out.append(R[None, :] * Y[[m + l for m in ms]])
        return np.concatenate(out)


def species_of_atoms(f):
    """the Species of each atom from the shells of the .fchk (pure d/f only)"""
    types = f["Shell types"]
    if any(t in (2, 3) for t in types) or any(abs(t) > 3 for t in types):
        raise SystemExit("--rmatrix/--formfactor/--overlap quadrature need spherical d and f functions: run "
                         "Gaussian with 5D 7F")
    nprim = f["Number of primitives per shell"]
    exps, coef = f["Primitive exponents"], f["Contraction coefficients"]
    pcoef = f.get("P(S=P) Contraction coefficients", np.zeros_like(coef))
    atom = f["Shell to atom map"] - 1
    shells = {a: [] for a in range(len(f["Atomic numbers"]))}
    k = 0
    for t, n_, a in zip(types, nprim, atom):
        shells[a].append((int(t), exps[k:k + n_], coef[k:k + n_], pcoef[k:k + n_]))
        k += n_
    return [Species(shells[a]) for a in range(len(shells))]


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


def position_matrix(xyz, cell, sites, Rs, h=1.0, n=10):
    """X[R] = <i,0| r |j,R> (A, absolute) and the overlap of the same quadrature (atom pairs closer
    than the sum of their cutoffs)"""
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    X, Sq = {}, {}
    for R in Rs:
        Xr, Sr = np.zeros((no, no, 3)), np.zeros((no, no))
        for a, A in enumerate(xyz):
            ia = slice(first[a], first[a + 1])
            for b, B0 in enumerate(xyz):
                ib = slice(first[b], first[b + 1])
                B = B0 + np.array(R) @ cell
                if np.linalg.norm(B - A) >= sites[a].rc + sites[b].rc:
                    continue
                pts, w = _quadrature(A, B, sites[a].rc, sites[b].rc, h, n)
                fa = sites[a].values(pts - A) * w
                fb = sites[b].values(pts - B)
                Sr[ia, ib] = fa @ fb.T
                for c in range(3):
                    Xr[ia, ib, c] = (fa * pts[:, c]) @ fb.T
        X[R], Sq[R] = Xr, Sr
    return X, Sq


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as fh:
        fh.write(f"gaussian2wtb.py: <m,0|r|n,R> (Angstrom) of the Gaussian basis of {source}\n")
        fh.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s_ in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s_ else zero
                            fh.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s_ * no + n_ + 1)
                                     + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


# ------------------------------------------------------------------ form factors
# The Q sets, lattice vectors and the file writer are copied verbatim from wtb_formfactor.py (if they
# change there, change them here too); the integrals themselves are done by the bipolar quadrature
# (formfactor_file), not on a grid: Gaussian's all-electron bases have core functions. F_mn(R; Q) = <m,0|
# exp(iQ.r) |n,R>, r from the origin of the lattice; Q: the BSE mesh (shortest images, as
# bse_q_images of WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= --ff-ecut; a real-space grid over
# the intersection of the spheres of the two atoms (Gaussians cut where |R(r)| r < 1e-7). File
# <name>-<TYPE>_ff.bin: 'WTBFF001'; norb, nR, nQ, ndir, nexc, mesh(3); ecut; lat(3,3); tau(3,norb);
# R(3,nR); Qc(3,nQ); complex(4) F(norb,norb,nR,nQ).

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


class Grid:
    """real-space grid of M_i points along each lattice vector a_i"""

    def __init__(self, lat, M):
        self.lat = np.asarray(lat, float)
        self.M = np.asarray(M, dtype=int)
        self.dV = abs(np.linalg.det(self.lat)) / float(np.prod(self.M))

    @classmethod
    def with_spacing(cls, lat, spacing, minimum=(1, 1, 1)):
        lat = np.asarray(lat, float)
        M = [max(int(np.ceil(np.linalg.norm(a) / spacing)), m) for a, m in zip(lat, minimum)]
        return cls(lat, M)

    def box(self, centre, radius):
        """the index box (lo, shape) of grid points of the sphere around centre"""
        B = recip(self.lat) / (2.0 * np.pi)                   # frac = r @ B.T
        fc = np.asarray(centre, float) @ B.T
        half = radius * np.linalg.norm(B, axis=1)             # half-width in fractions of a_i
        lo = np.floor((fc - half) * self.M).astype(int)
        hi = np.ceil((fc + half) * self.M).astype(int) + 1
        return lo, hi - lo

    def points(self, lo, shape):
        """Cartesian points of the box, shape (L1, L2, L3, 3)"""
        f = [(lo[i] + np.arange(shape[i])) / self.M[i] for i in range(3)]
        F = np.stack(np.meshgrid(*f, indexing="ij"), axis=-1)
        return F @ self.lat


class Transform:
    """sum_x rho(x) exp(2 pi i Qc.x) dV on the grid, for one set of Q, by one-
    dimensional sums in x3, x2 and x1 (x = n/M, crystal coordinates)"""

    def __init__(self, grid, Qc):
        self.g = grid
        self.Qc = np.asarray(Qc, float)
        self.u3, self.i3 = np.unique(np.round(self.Qc[:, 2], 12), return_inverse=True)
        self.u2, self.i2 = np.unique(np.round(self.Qc[:, 1], 12), return_inverse=True)

    def __call__(self, rho, lo):
        """rho (P, L1, L2, L3) on the box at grid index lo -> (P, nQ)"""
        if len(self.Qc) == 0:
            return np.zeros((rho.shape[0], 0), complex)
        M = self.g.M
        L = rho.shape[1:]
        x = [(lo[i] + np.arange(L[i])) / M[i] for i in range(3)]
        E3 = np.exp(2j * np.pi * np.outer(x[2], self.u3))
        T = np.tensordot(rho, E3, axes=([3], [0]))                       # (P, L1, L2, n3)
        E2 = np.exp(2j * np.pi * np.outer(x[1], self.u2))
        V = np.einsum("pabc,bd->padc", T, E2, optimize=True)             # (P, L1, n2, n3)
        E1 = np.exp(2j * np.pi * np.outer(x[0], self.Qc[:, 0]))          # (L1, nQ)
        return np.einsum("paq,aq->pq", V[:, :, self.i2, self.i3], E1, optimize=True) * self.g.dV


class Group:
    """the orbitals of one atom: centre, radius (the largest cutoff) and their
    values (n, L1, L2, L3) on the grid box at index lo, zero outside it"""

    def __init__(self, index, centre, radius, lo, values):
        self.index = list(index)
        self.centre = np.asarray(centre, float)
        self.radius = float(radius)
        self.lo = np.asarray(lo, dtype=int)
        self.values = values


def compute(writer, grid, groups, R, Qsets, offsets=(0,)):
    """F for every pair of atoms (m in A at cell 0, n in B at cell R) into the
    writer's map, integrated over the intersection of their boxes; Qsets:
    [(Qc block, first column)] covering the file's Q list; offsets: the same F
    is written at orbital indices + each offset (the spin blocks of a
    spin-diagonal basis)"""
    lat = grid.lat
    trans = [(Transform(grid, q), c0) for q, c0 in Qsets]
    Rc = np.asarray(R) @ lat
    npair = 0
    for iR, (Ri, rc) in enumerate(zip(R, Rc)):
        shift = np.asarray(Ri) * grid.M
        for A in groups:
            for Bg in groups:
                if np.linalg.norm(Bg.centre + rc - A.centre) >= A.radius + Bg.radius:
                    continue
                loB = Bg.lo + shift
                lo = np.maximum(A.lo, loB)
                hi = np.minimum(A.lo + np.array(A.values.shape[1:]), loB + np.array(Bg.values.shape[1:]))
                if np.any(hi <= lo):
                    continue
                sa = tuple(slice(lo[i] - A.lo[i], hi[i] - A.lo[i]) for i in range(3))
                sb = tuple(slice(lo[i] - loB[i], hi[i] - loB[i]) for i in range(3))
                wA, wB = A.values[(slice(None),) + sa], Bg.values[(slice(None),) + sb]
                for ia, m in enumerate(A.index):
                    rho = np.conj(wA[ia])[None] * wB                                  # (nB, box)
                    for tr, c0 in trans:
                        f = tr(rho, lo).T.astype(np.complex64)                        # (nq, nB)
                        for off in offsets:
                            writer.F[c0:c0 + f.shape[0], iR, [j + off for j in Bg.index], m + off] = f
                npair += 1
    return npair


def formfactor_file(path, xyz, cell, sites, cells, kind, mesh, ecut, spacing, yes, npd, h=1.0, n=10):
    """Writes <name>-<TYPE>_ff.bin (the same F on both spin blocks for SP) by the bipolar quadrature
    of position_matrix with the weight exp(iQ.r): the all-electron Gaussian bases of Gaussian have core
    functions (exponents of thousands of bohr^-2) that no real-space grid resolves, and the quadrature,
    graded at the nuclei, does (its overlap reproduces the one of the log). Q sets and file as above.
    Returns None and the largest |F(R; 0) - S(R)| over the R of both."""
    nspin = 1 if kind == "NP" else 2
    first = np.cumsum([0] + [s_.norb for s_ in sites])
    no = int(first[-1])
    tau = np.repeat(xyz, [s_.norb for s_ in sites], axis=0)
    rad = np.repeat([s_.rc for s_ in sites], [s_.norb for s_ in sites])
    R = lattice_vectors(cell, tau, rad, periodic=[d < npd for d in range(3)])
    Qd, Qe = direct_q(cell, mesh), exchange_g(cell, ecut)
    Qc = np.vstack([Qd, Qe])
    confirm_size(path, nspin * no, len(R), len(Qc), yes, len(Qd), len(Qe))
    Qcart = Qc @ recip(cell)                                   # 1/A
    writer = FFWriter(path, cell, np.vstack([tau] * nspin), R, Qc, len(Qd), mesh, ecut)
    for iR, Rv in enumerate(R):
        for a, A in enumerate(xyz):
            ia = np.arange(first[a], first[a + 1])
            for b, B0 in enumerate(xyz):
                ib = np.arange(first[b], first[b + 1])
                B = B0 + np.asarray(Rv) @ cell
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
        c = cells.get(tuple(int(x) for x in Rv))
        if c is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T[:no, :no] - c[1][:no, :no]).max()))
    return None, dS


# ------------------------------------------------------------------ energy zero
def fermi_level(cells_hs, nspin, nelec, npd, nk1):
    """midgap or Fermi level (eV) from H(k), S(k) on an nk1^npd mesh, filling nelec electrons"""
    R = np.array(list(cells_hs))
    H = np.array([v[0] for v in cells_hs.values()])
    S = np.array([v[1] for v in cells_hs.values()])
    n = H.shape[1] // nspin
    grids = [np.arange(nk1) / nk1 if d < npd else [0.0] for d in range(3)]
    ks = np.array(np.meshgrid(*grids, indexing="ij")).reshape(3, -1).T
    ev = []
    for k in ks:
        ph = np.exp(2j * np.pi * (R @ k))
        Hk, Sk = np.einsum("r,rij->ij", ph, H), np.einsum("r,rij->ij", ph, S)
        for s in range(nspin):
            b = slice(s * n, (s + 1) * n)
            L = np.linalg.cholesky(Sk[b, b])
            ev.append(np.linalg.eigvalsh(np.linalg.solve(L, np.linalg.solve(L, Hk[b, b]).conj().T)))
    ev = np.sort(np.concatenate(ev))
    nocc = int(round(nelec * len(ks) / (2 if nspin == 1 else 1)))
    vbm, cbm = ev[nocc - 1], ev[nocc]
    if cbm - vbm > 1e-3:
        return 0.5 * (vbm + cbm), f"midgap of a {nk1}^{npd} mesh (VBM {vbm:.4f}, CBM {cbm:.4f} eV)"
    return vbm, f"Fermi level of a {nk1}^{npd} mesh (T = 0)"


# ------------------------------------------------------------------ output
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


def write_tb(path, kind, cell, cells):
    """the layout of siesta2wtb.py --format text: the row index runs fastest,
    as hamiltonian_nort_input_read of wtb.x reads it (it skips the i j columns)"""
    nb = next(iter(cells.values()))[0].shape[0]
    with open(path, "w") as f:
        f.write(f"{kind}\n{0.0:.12e}\n{0.0:.12e}\n")
        for v in cell:
            f.write(f"{v[0]:.12e}  {v[1]:.12e}  {v[2]:.12e}\n")
        f.write(f"{nb}\n{len(cells)}\n#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
        for R, (H, S) in cells.items():
            r = np.array(R) @ cell
            pre = f"{r[0]:.12e}   {r[1]:.12e}   {r[2]:.12e}   "
            for j in range(nb):
                for i in range(nb):
                    f.write(f"{pre}{i + 1}   {j + 1}   {H[i, j]:.12e}   {0.0:.12e}   {S[i, j]:.12e}\n")



def write_tb_file(path, kind, lat, cells, fmt="text"):
    """the tight-binding file in the layout fmt (text: write_tb; binary: write_tb_binary); returns (path, layout)"""
    path = tb_name(path, fmt)
    if fmt == "binary":
        lat = np.asarray(lat, float)
        return path, write_tb_binary(path, kind, lat, [(np.array(R) @ lat, H, S) for R, (H, S) in cells.items()])
    write_tb(path, kind, lat, cells)
    return path, "text"

def write_basis(path, labels, spins):
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for sym, p, l, m in labels:
                b += 1
                mm = m if not isinstance(m, str) else "-"
                f.write(f"{b}   {sym}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {mm}   {spin}   "
                        f"{orbital_name(l, m)}\n")


# ------------------------------------------------------------------ main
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
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fchk", help="the formatted checkpoint (formchk RUN.chk RUN.fchk)")
    ap.add_argument("log", help="the output of the run, made with iop(3/33=4) (overlap of every cell)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="gaussian", help="prefix of the TB file [gaussian]")
    ap.add_argument("--efermi", type=float, default=None, help="energy zero in eV [from a k mesh, see above]")
    ap.add_argument("--fermi-mesh", type=int, default=12, help="k points along each periodic direction for E_F [12]")
    ap.add_argument("--vacuum", type=float, default=15.0, help="1D/2D: vacuum added to the atoms' extent, A [15]")
    ap.add_argument("--overlap", default="log", choices=["log", "quadrature"],
                    help="S(R) from the log (iop(3/33=4), 6 digits) or from a quadrature of the basis of the "
                         ".fchk (~1e-8; checked against the log) [log]")
    ap.add_argument("--rmatrix", action="store_true", help="also write <name>-<TYPE>_r.dat (quadrature of the basis)")
    ap.add_argument("--formfactor", action="store_true", help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis "
                         "(BSE_FF_FILE, by bipolar quadrature; needs --mesh)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"), help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0, help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")
    ap.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    ap.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    ap.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    ap.add_argument("--orbitals", action="store_true", help=ORB_HELP)
    ap.add_argument("--orbitals-only", action="store_true", help=ORB_ONLY_HELP)
    a = ap.parse_args()
    if not a.ff_img_tol >= 0.0:
        ap.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = a.ff_img_tol
    if a.orbitals_only:
        if a.ff_only:
            ap.error("choose --ff-only or --orbitals-only")
        a.orbitals, a.formfactor, a.rmatrix, a.format = True, False, False, "binary"
        a.outdir = ff_only_dir(a.outdir)
    if a.ff_only:
        a.formfactor, a.rmatrix, a.format = True, False, "binary"
        a.outdir = ff_only_dir(a.outdir)
    if a.formfactor and a.mesh is None:
        ap.error("--formfactor needs --mesh NGX NGY NGZ")

    f = read_fchk(a.fchk)
    if "Integer PBC data" not in f:
        raise SystemExit(f"{a.fchk}: not a periodic (Tv) calculation")
    n = int(f["Number of basis functions"])
    cells = cells_of(f)
    nmt = len(cells)
    ntri = n * (n + 1) // 2
    spins = ["Alpha Fock matrix"] + (["Beta Fock matrix"] if "Beta Fock matrix" in f else [])
    nspin = len(spins)
    kind = "NP" if nspin == 1 else "SP"
    F = [full_matrices(f[s].reshape(nmt, ntri), cells, n) for s in spins]
    lcells, stri = read_log_overlap(a.log, n)
    if lcells[:nmt] != cells:
        raise SystemExit("the cells of the log ('PBC matrix indices') differ from the ones of the .fchk: "
                         "are the log and the .fchk of the same run?")
    S = full_matrices(stri[:nmt], cells, n)
    lat, npd = lattice(f, a.vacuum)
    xyz = f["Current cartesian coordinates"].reshape(-1, 3) * BOHR
    if a.rmatrix or a.formfactor or a.orbitals or a.overlap == "quadrature":
        sites = species_of_atoms(f)
    X = None
    if a.rmatrix or a.overlap == "quadrature":
        X, Sq = position_matrix(xyz, lat, sites, cells)
        dlog = max(np.abs(Sq[R] - S[R]).max() for R in cells)
        print(f"basis of the .fchk: max |S(quadrature) - S(log)| = {dlog:.1e} (the log has 6 digits)")
        if dlog > 1e-4:
            print("WARNING: the quadrature does not reproduce the overlap of the log", file=sys.stderr)
        if a.overlap == "quadrature":
            S = {R: Sq[R] for R in cells}
    cells_hs = {}
    for R in sorted(cells, key=lambda R: (sum(map(abs, R)), R)):
        if nspin == 1:
            H, SS = F[0][R], S[R]
        else:
            z = np.zeros((n, n))
            H = np.block([[F[0][R], z], [z, F[1][R]]])
            SS = np.block([[S[R], z], [z, S[R]]])
        cells_hs[R] = (H * HARTREE, SS)
    if a.efermi is not None:
        ef, why = a.efermi, "--efermi"
    else:
        nel = f["Number of electrons"] if nspin == 1 else None
        if nspin == 1:
            ef, why = fermi_level(cells_hs, 1, nel, npd, a.fermi_mesh)
        else:
            ef, why = fermi_level(cells_hs, 2, f["Number of electrons"], npd, a.fermi_mesh)
    cells_hs = {R: (H - ef * SS, SS) for R, (H, SS) in cells_hs.items()}
    labels = basis_labels(f)
    print(f"{a.fchk}: {kind}, {len(f['Atomic numbers'])} atoms, {n} orbitals{' x 2 spins' if kind == 'SP' else ''}, "
          f"{npd}D, {nmt} cells; E_F = {ef:.6f} eV ({why}); file holds H - E_F S")
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    tb = out / f"{a.name}-{kind}.dat"
    tb, _layout = write_tb_file(tb, kind, lat, cells_hs, a.format)
    write_basis(out / f"basis_set-{kind}", labels, (0,) if kind == "NP" else (1, -1))
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout}), {out / f'basis_set-{kind}'}")
    if a.orbitals:
        write_orbitals(out / f"{a.name}-{kind}_orb.npz", lat, kind, out / f"basis_set-{kind}",
                       [(p, s.rc, s.values, s.norb) for p, s in zip(xyz, sites)])
    if a.rmatrix:
        rfile = out / f"{a.name}-{kind}_r.dat"
        write_rmatrix(rfile, {R: X[R] for R in cells_hs}, nspin, Path(a.fchk).name)
        print(f"written: {rfile} (BSE_CENTER_FILE)")
    if a.formfactor:
        ffile = out / f"{a.name}-{kind}_ff.bin"
        _, dS = formfactor_file(ffile, xyz, lat, sites, cells_hs, kind, tuple(a.mesh), a.ff_ecut, None,
                                a.yes, npd)
        print(f"written: {ffile} (BSE_FF_FILE; bipolar quadrature); max |F(R;0) - S(R)| = {dS:.1e}")
    if any(isinstance(m, str) for *_, m in labels):
        print("note: Cartesian d/f functions (6D/10F): run with 5D 7F for the (l, m) names", file=sys.stderr)


if __name__ == "__main__":
    main()
    ff_only_finish()
