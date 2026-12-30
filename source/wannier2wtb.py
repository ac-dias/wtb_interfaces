#!/usr/bin/env python3
"""
wannier2wtb.py: a Wannier90 model as WanTiBEXOS input (DFT= "W").

    python3 wannier2wtb.py seedname [--efermi E] [--rmat-2d]
                           [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100]
                            [--ff-radius 5.0] [--ff-unk [--ff-save] | --ff-load] [--yes]]
    python3 wannier2wtb.py seed_up --down seed_dn [--efermi E] [-o PREFIX]     (spin polarized)
                           [--formfactor --mesh NGX NGY NGZ ...]

Reads seedname.wout (the lattice vectors, the final centres and spreads) and
seedname_hr.dat, and writes seedname-<TYPE>.dat: the header of the WanTiBEXOS
tight-binding file (TYPE, scissor 0, the Fermi level --efermi, a1-a3 in A)
followed by the hr.dat, and basis_set-<TYPE>: the projection of each function
(centre, species, l m in the convention of every interface, orbital name),
from seedname.nnkp and the atoms of seedname.wout; species X for the centres
on no atom ('random'). TYPE is SOC for a spinor model (spinors = true:
spinor_projections in seedname.nnkp, or spinors in seedname.win; the spin of
each function in Wannier90's order, up and down alternating per projection)
and NP otherwise (--type to force it). The Wannier90 position matrix
seedname_r.dat (write_rmn = .true.) is BSE_CENTER_FILE as it is; for a layer
with one k point along z use --rmat-2d, which writes seedname_r2d.dat with the
z dipoles corrected (see rmat_2d below). The hr.dat
must not need use_ws_distance (WanTiBEXOS does not apply seedname_wsvec.dat).

Spin-polarized (SP) models: Wannier90 treats the two spin channels in two
separate runs (pw2wannier90 with spin_component = 'up' and 'down'), one
seedname each. With --down seed_dn the seedname is the spin-up run, and
PREFIX-SP.dat (PREFIX: -o, else the common part of the two seednames) has the
WanTiBEXOS header with type SP followed by the hr.dat of the up channel and
then the hr.dat of the down channel, the layout wtb.x reads for DFT= "W" SP
(hamiltonian_input_read: each channel with its own num_wann and R vectors,
joined in spin blocks). basis_set-SP lists the up functions (spin 1), then the
down ones (spin -1); with both _r.dat files, PREFIX-SP_r.dat is the
block-diagonal position matrix in the same order (BSE_CENTER_FILE). The two
runs must share the lattice. --formfactor writes PREFIX-SP_ff.bin for the
nu + nd functions in that order: the form factors of each channel's own plots
on the up-up and down-down blocks, zero between the spins. Wannier90 plots
from UNKnnnnn.1 unless the .win says spin = down: the .win of the down run must
have spin = down (checked), and both runs need the plot settings below on the
same density grid.

--formfactor also writes seedname_ff.bin, the form factors
<m,0|exp(iQ.r)|n,R> of the Wannier functions (see compute below), for
the direct term of the BSE on the k mesh --mesh and the exchange term up to
--ff-ecut eV. They are integrated over the Wannier functions Wannier90 plots
on a real-space grid: seedname_00001.xsf, ... from wannier_plot = .true.,
wannier_plot_format = xcrysden, wannier_plot_mode = crystal and a
wannier_plot_supercell that holds every function, on the UNK files of
pw2wannier90 with write_unk = .true. and reduce_unk = .false. (the grid of
the density, on which the sums are exact). Wannier90 divides each function
by its phase where it is largest and writes the real part, so the functions
are normalised on the grid and their phases are recovered from
seedname_r.dat: the position matrix of the plotted functions against
Wannier90's own, pair by pair along the largest elements. Real Wannier
functions only (no spin-orbit; the Im/Re ratio Wannier90 prints is small).
With --ff-unk the functions are built, complex, from the UNK files and the
rotations of seedname.chk: no plots, no phases to recover, and spinor models
too (UNKnnnnn.NC). The files must be those of the run that wrote the .chk.
The UNK files of VASP (LWRITE_UNK = .TRUE.) hold the pseudo wave functions,
without the PAW augmentation: max |F(R;0) - delta| shows what is missing.
--ff-save keeps the functions in seedname_wf.bin (complex, single precision),
much smaller than the UNK files; --ff-load computes other form factors from it.
The radius of function m is --ff-radius times the square root of its spread;
the radii set the lattice vectors of the file, whose size is printed (and
above 1 GB confirmed) before the plots are read; --yes skips the question.
"""
import argparse
import hashlib
import multiprocessing
import os
import re
import sys

import numpy as np


###############################################################################
# --formfactor: form factors of the Wannier functions (from wtb_formfactor.py,
# the part for functions known on a plotted window, with tails)
#
#   F_mn(R; Q) = <m,0| exp(iQ.r) |n,R> = int w_m(r)^* exp(iQ.r) w_n(r - R) d^3r,
#
# r measured from the origin of the lattice (the frame of the centres), so that
# the Bloch states of the model have the exact pair densities
# <c k|exp(iQ.r)|c' k'> = sum_mn c_m(k)^* c'_n(k') sum_R exp(ik'.R) F_mn(R; Q),
# Q = k - k' + G (F_mn(R; 0) is the overlap, delta_mn delta_R0). Two sets of Q:
#   * direct term: every mesh vector q = (i/N1, j/N2, l/N3) of the BSE mesh
#     (--mesh) as its shortest images q - G, as bse_q_images of WanTiBEXOS
#     chooses them (ties within 1e-4);
#   * exchange term (local fields): the G != 0 with hbar^2 G^2/2m <= --ff-ecut.
# The integrals are sums over the real-space grid of the plots, where exp(iQ.r)
# separates in crystal coordinates (three successive one-dimensional sums per
# pair), over the box around both spheres, so that the tail of each function
# is kept where the other is large. R is kept when some pair of functions is
# closer than the sum of their radii; the file size is known from that before
# anything is computed.
#
# File seedname_ff.bin, little-endian stream (Fortran access='stream'):
#   character(8) 'WTBFF001'; integer(4) norb, nR, nQ, ndir, nexc, mesh(3);
#   real(8) ecut (eV); real(8) lat(3,3) (lat(:,i) = a_i, A); real(8)
#   tau(3,norb) centres (A); integer(4) R(3,nR) (units of a_i); real(8)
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
    """R (units of a_i) for which some pair of functions m (cell 0), n (cell R)
    is closer than radius_m + radius_n, by length"""
    lat = np.asarray(lat, float)
    tau = np.asarray(tau, float)
    radius = np.asarray(radius, float)
    reach = 2.0 * radius.max() + (np.linalg.norm(np.ptp(tau, axis=0)) if len(tau) > 1 else 0.0)
    # a box of lattice vectors large enough for that reach
    recl = np.linalg.norm(recip(lat), axis=1) / (2.0 * np.pi)       # 1/(plane spacing)
    nmax = [int(np.ceil(reach * recl[i])) + 1 if periodic[i] else 0 for i in range(3)]
    R = np.array(np.meshgrid(*[np.arange(-m, m + 1) for m in nmax], indexing="ij")).reshape(3, -1).T
    # per species-free test: the shortest distance for each R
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

    def box(self, centre, radius, maxwidth=None):
        """the index box (lo, shape) of grid points of the sphere around centre;
        maxwidth: at most that many points along a_i (one period of a
        function that is periodic along a_i), centred on the centre"""
        B = recip(self.lat) / (2.0 * np.pi)                   # frac = r @ B.T
        fc = np.asarray(centre, float) @ B.T
        half = radius * np.linalg.norm(B, axis=1)             # half-width in fractions of a_i
        lo = np.floor((fc - half) * self.M).astype(int)
        hi = np.ceil((fc + half) * self.M).astype(int) + 1
        if maxwidth is not None:
            for i in range(3):
                if maxwidth[i] and hi[i] - lo[i] > maxwidth[i]:
                    lo[i] = int(np.round(fc[i] * self.M[i])) - int(maxwidth[i]) // 2
                    hi[i] = lo[i] + int(maxwidth[i])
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
    """Wannier functions with one centre and one radius: values (n, L1, L2, L3)
    at grid index lo, known only there (a plot), except along the axes flagged
    in periodic, where the window is one period of the functions. They have
    tails beyond the radius: a pair is integrated over the box around both
    spheres (see compute)."""

    def __init__(self, index, centre, radius, lo, values, periodic):
        self.index = list(index)
        self.centre = np.asarray(centre, float)
        self.radius = float(radius)
        self.lo = np.asarray(lo, dtype=int)
        self.values = values
        self.periodic = [bool(p) for p in periodic]
        self.period = np.array([values.shape[1 + i] if periodic[i] else 0 for i in range(3)])

    def on(self, lo, shape):
        """the values on the box (lo, shape): periodic, or zero outside the window"""
        L = self.values.shape[1:]
        ix, ok = [], []
        for i in range(3):
            j = lo[i] - self.lo[i] + np.arange(shape[i])
            if self.periodic[i]:
                j %= L[i]
            ok.append((j >= 0) & (j < L[i]))
            ix.append(np.clip(j, 0, L[i] - 1))
        out = self.values[:, ix[0][:, None, None], ix[1][None, :, None], ix[2][None, None, :]]
        return out * (ok[0][:, None, None] & ok[1][None, :, None] & ok[2][None, None, :])


def _pair_region(grid, A, B, cb):
    """the box around both spheres (A at its centre, B at cb), at most one
    period D along each axis (centred between them)"""
    loA, shA = grid.box(A.centre, A.radius)
    loB, shB = grid.box(cb, B.radius)
    lo = np.minimum(loA, loB)
    hi = np.maximum(loA + shA, loB + shB)
    for i in range(3):
        D = [p[i] for p in (A.period, B.period) if p[i] > 0]
        D = min(D) if D else 0
        if D and hi[i] - lo[i] > D:
            mid = (lo[i] + hi[i]) // 2
            lo[i], hi[i] = mid - D // 2, mid - D // 2 + D
    return lo, hi - lo


def compute(writer, grid, groups, R, Qsets):
    """F for every pair of groups (m in A at cell 0, n in B at cell R) into the
    writer's map, over the box around both spheres; Qsets: [(Qc block, first
    column)] covering the file's Q list"""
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
                lo, shape = _pair_region(grid, A, Bg, Bg.centre + rc)
                wA, wB = A.on(lo, shape), Bg.on(lo - shift, shape)
                for ia, m in enumerate(A.index):
                    rho = np.conj(wA[ia])[None] * wB                                  # (nB, box)
                    for tr, c0 in trans:
                        f = tr(rho, lo).T.astype(np.complex64)                        # (nq, nB)
                        writer.F[c0:c0 + f.shape[0], iR, Bg.index, m] = f
                npair += 1
    return npair

###############################################################################

def read_wout(path):
    """lattice (rows a_i, A), final centres (A) and spreads (A^2), k grid"""
    txt = open(path).read()
    lat = np.zeros((3, 3))
    for i, x, y, z in re.findall(r"a_([123])\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)", txt)[:3]:
        lat[int(i) - 1] = float(x), float(y), float(z)
    final = txt[txt.rindex("Final State"):] if "Final State" in txt else txt
    rows = re.findall(r"WF centre and spread\s+(\d+)\s+\(\s*([-\d.]+),\s*([-\d.]+),\s*([-\d.]+)\s*\)\s+([\d.]+)",
                      final)
    nw = max(int(r[0]) for r in rows)
    centres, spreads = np.zeros((nw, 3)), np.zeros(nw)
    for r in rows[:nw]:
        centres[int(r[0]) - 1] = float(r[1]), float(r[2]), float(r[3])
        spreads[int(r[0]) - 1] = float(r[4])
    g = re.search(r"Grid size\s*=\s*(\d+)\s*x\s*(\d+)\s*x\s*(\d+)", txt)
    nk = tuple(int(v) for v in g.groups()) if g else None
    return lat, centres, spreads, nk


def read_hr(path):
    """num_wann and the lattice vectors of a Wannier90 hr.dat"""
    L = open(path).read().split("\n")
    nw, nR = int(L[1]), int(L[2])
    i = 3 + (nR + 14) // 15
    R = np.array([[int(v) for v in l.split()[:3]] for l in L[i:i + nR * nw * nw:nw * nw]])
    return nw, R


def read_rdat(path):
    """{(R1, R2, R3, m, n): <m,0|r|n,R> (3,) complex} of a Wannier90 _r.dat"""
    L = open(path).read().split("\n")
    nw, nR = int(L[1]), int(L[2])
    out = {}
    for l in L[3:3 + nR * nw * nw]:
        s = l.split()
        v = [float(x) for x in s[5:11]]
        out[tuple(int(x) for x in s[:5])] = np.array([v[0] + 1j * v[1], v[2] + 1j * v[3], v[4] + 1j * v[5]])
    return out


def read_xsf(path):
    """grid dimensions, origin (A), spanning vectors (A) and values (x fastest)"""
    L = open(path).read().split("\n")
    i = next(j for j, l in enumerate(L) if "BEGIN_DATAGRID_3D" in l)
    n = [int(v) for v in L[i + 1].split()]
    origin = np.array([float(v) for v in L[i + 2].split()])
    span = np.array([[float(v) for v in L[i + 3 + k].split()] for k in range(3)])
    vals = []
    for l in L[i + 6:]:
        if "END_DATAGRID" in l:
            break
        vals.extend(l.split())
    data = np.array(vals[:n[0] * n[1] * n[2]], dtype=float)
    return n, origin, span, data.reshape(n[2], n[1], n[0]).transpose(2, 1, 0)


###############################################################################
# basis_set-NP: the projections of seedname.nnkp (wannier90 -pp), one line per
# Wannier function, in the order of the model:
#   bindex aspecie ax ay az l m spin orbital
# with the centre of the projection (A), the species of the atom on it (from the
# Site table of seedname.wout; "X" when no atom is there: the s orbitals of
# 'random' and any other off-site centre) and (l, m) in the convention of
# sisl/SIESTA (m = -l..l; p: py, pz, px; d: dxy, dyz, dz2, dxz, dx2-y2), the
# convention of every interface. Wannier90 numbers the real harmonics by
# mr = 1..2l+1 (p: pz, px, py; d: dz2, dxz, dyz, dx2-y2, dxy; f: fz3, fxz2, fyz2,
# fz(x2-y2), fxyz, fx(x2-3y2), fy(3x2-y2)); its hybrids (l < 0: sp, sp2, sp3,
# sp3d, sp3d2) have no (l, m) and keep Wannier90's l and mr and its name. The
# names refer to the z-axis/x-axis of each projection (the default axes unless
# the .win rotates them) and hold for num_iter = 0: the localization (num_iter > 0)
# may mix the orbitals of a shell, and the names are then only those of the projections.

W90_TO_LM = {(0, 1): (0, 0),
             (1, 1): (1, 0), (1, 2): (1, 1), (1, 3): (1, -1),
             (2, 1): (2, 0), (2, 2): (2, 1), (2, 3): (2, -1), (2, 4): (2, 2), (2, 5): (2, -2),
             (3, 1): (3, 0), (3, 2): (3, 1), (3, 3): (3, -1), (3, 4): (3, 2), (3, 5): (3, -2),
             (3, 6): (3, 3), (3, 7): (3, -3)}
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}
W90_HYBRID = {-1: "sp", -2: "sp2", -3: "sp3", -4: "sp3d", -5: "sp3d2"}


def read_nnkp_projections(path):
    """[(centre (fractional), l, mr, spin)] of the projections block of a .nnkp
    (spin 0, or +1/-1 for spinor_projections); [] for auto_projections"""
    L = open(path).read().split("\n")
    start = next((i for i, l in enumerate(L) if l.strip().lower() in ("begin projections",
                                                                     "begin spinor_projections")), None)
    if start is None:
        return []
    spinor = "spinor" in L[start].lower()
    n = int(L[start + 1].split()[0])
    out, i = [], start + 2
    for _ in range(n):
        v = L[i].split()
        spin = int(float(L[i + 2].split()[0])) if spinor else 0
        out.append((np.array([float(x) for x in v[:3]]), int(v[3]), int(v[4]), spin))
        i += 3 if spinor else 2
    return out


def read_wout_atoms(path):
    """[(species, fractional position)] of the Site table of a .wout"""
    rows = re.findall(r"\|\s+([A-Za-z][A-Za-z0-9]{0,3})\s+\d+\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+\|"
                      r"\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+\|", open(path).read())
    return [(r[0], np.array([float(x) for x in r[1:4]])) for r in rows]


def write_basis_set(path, lat, projections, atoms, tol=1e-2):
    """basis_set-NP from the .nnkp projections and the atoms of the .wout; the
    number of projections on no atom (species X)"""
    nx = 0
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        for b, (fc, l, mr, spin) in enumerate(projections):
            sp = "X"
            for name, fa in atoms:              # minimum image, Cartesian distance (A)
                d = fc - fa
                if np.linalg.norm((d - np.rint(d)) @ lat) < tol:
                    sp = name
                    break
            nx += sp == "X"
            if (l, mr) in W90_TO_LM:
                l2, m2 = W90_TO_LM[(l, mr)]
                orb = ORBITAL_NAME[(l2, m2)]
            else:
                l2, m2 = l, mr
                orb = "{}-{}".format(W90_HYBRID[l], mr) if l in W90_HYBRID else "l{}mr{}".format(l, mr)
            x, y, z = fc @ lat
            f.write("{}   {}   {:.10f}   {:.10f}   {:.10f}   {}   {}   {}   {}\n".format(
                b + 1, sp, x, y, z, l2, m2, spin, orb))
    return nx


def model_type(seed):
    """SOC for a spinor model (spinors = true: 'begin spinor_projections' in seed.nnkp, or 'spinors = true'
    in seed.win), NP otherwise, and where it was read from"""
    if os.path.exists(seed + ".nnkp"):
        if re.search(r"^\s*begin\s+spinor_projections", open(seed + ".nnkp").read(), re.I | re.M):
            return "SOC", seed + ".nnkp (spinor_projections)"
    if os.path.exists(seed + ".win"):
        txt = "\n".join(l.split("!")[0].split("#")[0] for l in open(seed + ".win"))
        m = re.search(r"^\s*spinors\s*[=:]?\s*(\S+)", txt, re.I | re.M)
        if m:
            on = m.group(1).strip().lower().strip(".") in ("true", "t")
            return ("SOC" if on else "NP"), seed + ".win (spinors)"
    return "NP", "no spinors in {0}.nnkp/{0}.win".format(seed)


def write_params(path, lat, efermi, hr, kind="NP"):
    """the WanTiBEXOS header and the hr.dat; for SP, hr = [hr_up, hr_down], written one after the other"""
    hrs = hr if isinstance(hr, (list, tuple)) else [hr]
    with open(path, "w") as f:
        f.write("{}\n{:.6f}\n{:.6f}\n".format(kind, 0.0, efermi))
        f.write("".join("{:16.10f} {:16.10f} {:16.10f}\n".format(*v) for v in lat))
        for h in hrs:
            txt = open(h).read()
            f.write(txt if txt.endswith("\n") else txt + "\n")


def common_prefix(a, b):
    """the common start of two seednames without the trailing separators (fe_up, fe_dn -> fe)"""
    n = 0
    while n < min(len(a), len(b)) and a[n] == b[n]:
        n += 1
    return a[:n].rstrip("_.-") or a


def write_rdat_sp(path, up, dn, nu, nd):
    """block-diagonal seedname_r.dat of an SP model: the up functions, then the down ones, on the union of the R
    vectors of the two files (zero where a channel has no R)"""
    Rs = sorted({k[:3] for k in up} | {k[:3] for k in dn})
    n = nu + nd
    zero = np.zeros(3, complex)
    with open(path, "w") as f:
        f.write("wannier2wtb.py: <m,0|r|n,R> (Angstrom) of the SP model: up functions, then down\n")
        f.write("{}\n{}\n".format(n, len(Rs)))
        for R in Rs:
            for jn in range(n):
                for im in range(n):
                    if im < nu and jn < nu:
                        x = up.get(R + (im + 1, jn + 1), zero)
                    elif im >= nu and jn >= nu:
                        x = dn.get(R + (im - nu + 1, jn - nu + 1), zero)
                    else:
                        x = zero
                    f.write("%5d%5d%5d%5d%5d" % (R + (im + 1, jn + 1))
                            + "".join("%12.6f%12.6f" % (v.real, v.imag) for v in x) + "\n")
    return len(Rs)


def write_basis_set_sp(path, lat, chans):
    """basis_set-SP: [(projections, atoms, spin)] of the up and the down run, one after the other"""
    tmp = []
    for proj, atoms, spin in chans:
        t = path + ".tmp"
        nx = write_basis_set(t, lat, [(fc, l, mr, spin) for fc, l, mr, _ in proj], atoms)
        tmp.append((open(t).read().split("\n")[1:], nx))
        os.remove(t)
    b = 0
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        for lines, _ in tmp:
            for l in lines:
                if l.strip():
                    b += 1
                    f.write("{}   {}\n".format(b, l.split(None, 1)[1]))
    return sum(nx for _, nx in tmp)


def main_sp(a):
    """--down: the spin-polarized model from the up and the down runs"""
    up, dn = a.seedname, a.down
    prefix = a.output or common_prefix(os.path.basename(up), os.path.basename(dn))
    lat_u, cen_u, spr_u, nk_u = read_wout(up + ".wout")
    lat_d, cen_d, spr_d, nk_d = read_wout(dn + ".wout")
    if np.abs(lat_u - lat_d).max() > 1e-5:
        raise SystemExit("{}.wout and {}.wout have different lattices".format(up, dn))
    nu, Rhr_u = read_hr(up + "_hr.dat")
    nd, Rhr_d = read_hr(dn + "_hr.dat")
    for seed, nw, cen in ((up, nu, cen_u), (dn, nd, cen_d)):
        if nw != len(cen):
            raise SystemExit("{}.wout has {} functions, {}_hr.dat {}".format(seed, len(cen), seed, nw))
        if os.path.exists(seed + "_wsvec.dat"):
            rows = [l.split() for l in open(seed + "_wsvec.dat").read().split("\n")[1:] if l.strip()]
            if any((len(r) == 1 and r[0] != "1") or (len(r) == 3 and r != ["0", "0", "0"]) for r in rows):
                print("warning: {}_wsvec.dat has images other than R itself (use_ws_distance); "
                      "WanTiBEXOS does not apply them".format(seed))
        if model_type(seed)[0] == "SOC":
            raise SystemExit("{} is a spinor model: --down is for the two runs of a spin-polarized calculation".format(seed))
    if a.formfactor:
        # one file for the 2n = nu + nd functions, up then down (the order of PREFIX-SP.dat): F on the up-up and
        # the down-down blocks, zero between the spins; R covers the pairs of both channels
        check_spin_keyword(up, "up")
        check_spin_keyword(dn, "down")
        rad_u, rad_d = a.ff_radius * np.sqrt(spr_u), a.ff_radius * np.sqrt(spr_d)
        per = [bool(np.any(Rhr_u[:, i]) or np.any(Rhr_d[:, i])) for i in range(3)]
        Rs = {tuple(r) for c, rr in ((cen_u, rad_u), (cen_d, rad_d)) for r in lattice_vectors(lat_u, c, rr, per)}
        R = np.array(sorted(Rs), dtype=int).reshape(-1, 3)
        R = R[np.lexsort((R[:, 2], R[:, 1], R[:, 0], np.abs(R).sum(axis=1)))]
        weights = None
        if a.ff_unk or a.ff_load:
            weights = ws_weights(lat_u, np.vstack([cen_u, cen_d]), R, nk_u)
            keep = weights.any(axis=(1, 2))
            R, weights = R[keep], weights[keep]
        Qd, Qe = direct_q(lat_u, a.mesh), exchange_g(lat_u, a.ff_ecut)
        ffname = "{}-SP_ff.bin".format(prefix)
        confirm_size(ffname, nu + nd, len(R), len(Qd) + len(Qe), a.yes, len(Qd), len(Qe))
    if nu != nd:
        print("warning: the up run ({}) has {} Wannier functions and the down run ({}) {}. wtb.x reads such a model, "
              "but the two spin channels then describe different orbitals (no one-to-one up/down pairs, e.g. for "
              "the magnetic moment per orbital, spin flips or the comparison of the channels); consider redoing the "
              "wannierization with the same projections and num_wann in both runs".format(up, nu, dn, nd))
    if not a.ff_only:
        out = "{}-SP.dat".format(prefix)
        write_params(out, lat_u, a.efermi, [up + "_hr.dat", dn + "_hr.dat"], "SP")
        print("wrote {} (type SP: {} up functions from {}_hr.dat, then {} down from {}_hr.dat; DFT= \"W\", "
              "PARAMS_FILE)".format(out, nu, up, nd, dn))
        chans = []
        for seed, nw, spin in ((up, nu, 1), (dn, nd, -1)):
            proj = read_nnkp_projections(seed + ".nnkp") if os.path.exists(seed + ".nnkp") else []
            if len(proj) != nw:
                print("basis_set-SP not written: {}.nnkp missing, without projections or with {} projections for {} "
                      "functions".format(seed, len(proj), nw))
                chans = None
                break
            chans.append((proj, read_wout_atoms(seed + ".wout"), spin))
        if chans:
            nx = write_basis_set_sp("basis_set-SP", lat_u, chans)
            print("wrote basis_set-SP ({} up + {} down functions, {} on no atom: species X)".format(nu, nd, nx))
        if os.path.exists(up + "_r.dat") and os.path.exists(dn + "_r.dat"):
            nR = write_rdat_sp("{}-SP_r.dat".format(prefix), read_rdat(up + "_r.dat"), read_rdat(dn + "_r.dat"), nu, nd)
            print("wrote {}-SP_r.dat (block-diagonal position matrix, {} R vectors; BSE_CENTER_FILE)".format(prefix, nR))
        else:
            print("no {0}_r.dat and {1}_r.dat (write_rmn = .true.): {2}-SP_r.dat not written".format(up, dn, prefix))
    if not a.formfactor:
        return 0

    chu = channel_functions(up, lat_u, cen_u, rad_u, nk_u, unk=a.ff_unk, save=a.ff_save, load=a.ff_load)
    chd = channel_functions(dn, lat_u, cen_d, rad_d, nk_d, offset=nu, unk=a.ff_unk, save=a.ff_save, load=a.ff_load)
    grid = chu["grid"]
    if np.any(chd["grid"].M != grid.M):
        raise SystemExit("the plots of {} ({}x{}x{} per cell) and {} ({}x{}x{}) are on different grids".format(
            up, *grid.M, dn, *chd["grid"].M))
    wr = FFWriter(ffname, lat_u, np.vstack([cen_u, cen_d]), R, np.vstack([Qd, Qe]), len(Qd), a.mesh, a.ff_ecut)
    for ch in (chu, chd):                  # each channel with itself only: the blocks between spins stay zero
        compute_spins(wr, grid, ch["spins"], R, [(Qd, 0), (Qe, len(Qd))], weights, a.ff_nproc)
    wr.close()
    dS = ff_overlap_check(ffname, Qd, R, [(0, nu), (nu, nu + nd)])
    print("form factors: {} written (BSE_FF_FILE; {} up + {} down functions, the order of {}-SP.dat; grid "
          "{}x{}x{} per cell)".format(ffname, nu, nd, prefix, *grid.M))
    report_channel(up, chu)
    report_channel(dn, chd)
    print("  max |F(R;0) - delta| {:.1e} (up-up and down-down blocks; zero between the spins)".format(dS))
    return 0


def plotted_groups(seed, lat, centres, radius, nk):
    """the plotted Wannier functions as window groups on their common grid"""
    groups, grid, norms = [], None, []
    for m in range(len(centres)):
        n, origin, span, data = read_xsf("{}_{:05d}.xsf".format(seed, m + 1))
        # the spanning vectors run from the first grid point to the last: n - 1 steps
        M = np.rint(np.linalg.norm(lat, axis=1) * (np.array(n) - 1)
                    / np.linalg.norm(span, axis=1)).astype(int)
        S = np.zeros(3, dtype=int)
        for i in range(3):
            if n[i] % M[i] == 0:                 # Wannier90: S cells of M points
                S[i] = n[i] // M[i]
            elif (n[i] - 1) % M[i] == 0:         # the first point repeated at the end
                S[i] = (n[i] - 1) // M[i]
                data = np.take(data, range(n[i] - 1), axis=i)
            else:
                raise SystemExit("{}: the grid is not commensurate with the lattice".format(seed))
        if grid is None:
            grid = Grid(lat, M)
        elif np.any(grid.M != M):
            raise SystemExit("the plots of {} do not share one grid".format(seed))
        f0 = origin @ np.linalg.inv(lat) * M
        lo = np.rint(f0).astype(int)
        if np.abs(f0 - lo).max() > 1e-3:
            raise SystemExit("{}: the origin of the plot is not a grid point".format(seed))
        # the window is one period along a_i when it spans the k grid there
        per = [S[i] == (nk[i] if nk else 0) for i in range(3)]
        norm = float(np.sum(data ** 2)) * grid.dV
        norms.append(norm)
        groups.append(Group([m], centres[m], radius[m], lo=lo,
                                values=(data / np.sqrt(norm))[None].astype(np.float32), periodic=per))
    return groups, grid, np.array(norms)


###############################################################################
# --ff-unk: the Wannier functions from the Bloch states (UNK files) and the
# rotations of seedname.chk, instead of the .xsf plots,
#
#   w_ns(r) = 1/N sum_k sum_m V_mn(k) exp(ik.r) u_mks(r),   V = U_opt U,
#
# complex and with their phases, one or two spin components s: spinor models
# too (the plots keep one real function). They fill the supercell of the k mesh.

def read_records(path):
    """the records of a Fortran sequential unformatted file"""
    with open(path, "rb") as f:
        while True:
            h = f.read(4)
            if not h:
                return
            n = int(np.frombuffer(h, "<i4")[0])
            d = f.read(n)
            if len(d) != n or f.read(4) != h:
                raise SystemExit("{}: not a complete Fortran unformatted file".format(path))
            yield d


def read_chk(path):
    """num_bands, the excluded bands (from 0), k mesh, k points (crystal) and, for each k, the bands of the outer window
    (among the num_bands that are not excluded) and V (window bands, nw)"""
    rec = read_records(path)
    ints = lambda: np.frombuffer(next(rec), "<i4")
    next(rec)                                              # header
    nb = int(ints()[0])
    next(rec)                                              # how many are excluded
    excluded = ints() - 1
    for _ in range(2):                                     # the two lattices
        next(rec)
    nk = int(ints()[0])
    mesh = ints().astype(int)
    kpt = np.frombuffer(next(rec), "<f8").reshape(nk, 3)
    next(rec)                                              # nntot
    nw = int(ints()[0])
    next(rec)                                              # checkpoint
    win, opt = np.ones((nk, nb), bool), None
    if ints()[0]:                                          # disentanglement
        next(rec)                                          # omega_invariant
        win = ints().reshape(nk, nb) != 0
        next(rec)                                          # ndimwin
        opt = np.frombuffer(next(rec), "<c16").reshape(nk, nw, nb).transpose(0, 2, 1)
    U = np.frombuffer(next(rec), "<c16").reshape(nk, nw, nw).transpose(0, 2, 1)
    bands = [np.flatnonzero(w) for w in win]
    V = [U[k] if opt is None else opt[k, :len(bands[k])] @ U[k] for k in range(nk)]
    return nb, excluded, mesh, kpt, bands, V


def rmat_2d(seed, lat, centres):
    """seedname_r2d.dat: seedname_r.dat of a layer (one k point along a3, normal to the layer) with z recomputed from
    seedname.mmn and seedname.chk. With b = 2 pi/c, Wannier90 writes z = <m0| sin(b z) |nR>/b, which has the sign of
    cos(b z0) for a layer at z0: here the origin of each pair is the midpoint of its centres, and the centres
    (R = 0, m = n) are those of the .wout in one contiguous layer. x and y are copied."""
    nb, _, mesh, kpt, bands, V = read_chk(seed + ".chk")
    nk, nw = len(kpt), len(centres)
    if mesh[2] != 1 or max(abs(lat[2, :2]).max(), abs(lat[:2, 2]).max()) > 1e-4:
        raise SystemExit("--rmat-2d is for a layer in the xy plane: a3 along z and one k point along it")
    b = 2 * np.pi / abs(lat[2, 2])
    M, seen = np.zeros((2, nk, nw, nw), complex), 0                   # <m,k| exp(-+ i b z) |n,k>
    with open(seed + ".mmn", "rb") as f:
        f.readline()
        head = [int(x) for x in f.readline().split()]
        if head[:2] != [nb, nk]:
            raise SystemExit("{0}.mmn and {0}.chk are not of the same run (bands or k points)".format(seed))
        for _ in range(nk * head[2]):
            k, k2, g1, g2, g3 = (int(x) for x in f.readline().split())
            start = f.tell()
            size = len(f.readline()) * nb * nb                       # lines of fixed length
            f.seek(start)
            if k == k2 and g1 == g2 == 0 and abs(g3) == 1:
                m = np.array(f.read(size).split(), float).reshape(nb, nb, 2) @ [1, 1j]
                i = bands[k - 1]
                M[(1 - g3) // 2, k - 1] = V[k - 1].conj().T @ m.T[np.ix_(i, i)] @ V[k - 1]
                seen += 1
            else:
                f.seek(size, 1)
    if seen != 2 * nk:
        raise SystemExit("{}.mmn: no overlaps with the neighbours G = (0, 0, +-1) of every k point".format(seed))
    z = centres[:, 2]
    z0 = np.angle(np.exp(1j * b * z).sum()) / b
    z = z0 + (z - z0 + np.pi / b) % (2 * np.pi / b) - np.pi / b
    z += 2 * np.pi / b * np.round((centres[:, 2].mean() - z.mean()) * b / (2 * np.pi))
    phase = np.exp(1j * b * (z[:, None] + z) / 2)

    def position(M, R):
        """z of hamiltonian_write_rmn of Wannier90: the logarithm on the diagonal, the overlaps off it"""
        A = np.einsum("k,skmn->smn", np.exp(-2j * np.pi * kpt @ R) / nk, M)
        r = 0.5j / b * (A[0] - A[1])
        arg = np.angle(np.einsum("skmm->skm", M))
        np.fill_diagonal(r, -0.5 / b * (np.exp(-2j * np.pi * kpt @ R) / nk @ (arg[0] - arg[1])))
        return r

    L = open(seed + "_r.dat").read().split("\n")
    n = int(L[2]) * nw * nw
    last, err, old, new = None, 0.0, [], []
    for i in range(3, 3 + n):
        head, zre, zim = L[i].rstrip().rsplit(None, 2)
        v = [int(x) for x in head.split()[:5]]
        if v[:3] != last:
            last = v[:3]
            w90, fixed = position(M, last), position(np.stack([M[0] * phase, M[1] / phase]), last)
            if not any(last):
                fixed += np.diag(z)
        m, l = v[3] - 1, v[4] - 1
        r = fixed[m, l]
        err = max(err, abs(w90[m, l] - complex(float(zre), float(zim))))
        if m != l:
            old.append(float(zre) + 1j * float(zim))
            new.append(r)
        L[i] = "{}{:12.6f}{:12.6f}".format(head, r.real, r.imag)
    if err > 1e-4:
        raise SystemExit("--rmat-2d: {0}.mmn and {0}.chk do not reproduce the z of {0}_r.dat ({1:.1e} A): not of the same "
                         "run?".format(seed, err))
    with open(seed + "_r2d.dat", "w") as f:
        f.write("\n".join(L))
    old, new = np.array(old), np.array(new)
    big = abs(new) > 0.02
    print("wrote {0}_r2d.dat (BSE_CENTER_FILE): z of {0}_r.dat reproduced to {1:.0e} A and corrected; layer at z = {2:.2f} A, "
          "{3} of the {4} z dipoles above 0.02 A had the wrong sign, largest change {5:.3f} A".format(
              seed, err, z.mean(), int(((old * new.conj()).real[big] < 0).sum()), int(big.sum()),
              abs(old - new).max(initial=0)))


def unk_functions(seed, lat, centres, tag):
    """the Wannier functions (function, spin component, x, y, z) on the supercell of the k mesh, normalised, their norms
    before that and the grid points per cell, from the UNKnnnnn.tag (1, 2, or NC for spinors: up and down records of
    each band) next to seedname.chk"""
    nb, excluded, mesh, kpt, bands, V = read_chk(seed + ".chk")
    nw, nk, ns = len(centres), len(kpt), 2 if tag == "NC" else 1
    if V[0].shape[1] != nw:
        raise SystemExit("{0}.chk has {1} functions, {0}.wout {2}".format(seed, V[0].shape[1], nw))
    jk = np.rint(kpt * mesh).astype(int)
    if np.abs(kpt * mesh - jk).max() > 1e-4 or len({tuple(j) for j in jk % mesh}) != nk or nk != np.prod(mesh):
        raise SystemExit("--ff-unk needs a full Gamma-centred k mesh in {}.chk".format(seed))
    W = None
    for k in range(nk):
        path = os.path.join(os.path.dirname(seed), "UNK{:05d}.{}".format(k + 1, tag))
        if not os.path.exists(path):
            raise SystemExit("--ff-unk: no {} (VASP: LWRITE_UNK = .TRUE.; pw2wannier90: write_unk = .true.)".format(path))
        rec = read_records(path)
        head = next(rec)
        if len(head) != 20:
            raise SystemExit("{} is not an unformatted UNK file".format(path))
        *M, ik, nbu = (int(v) for v in np.frombuffer(head, "<i4"))
        if ik != k + 1 or nbu not in (nb, nb + len(excluded)):
            raise SystemExit("{}: k point {} and {} bands, {}.chk has {} and {} (+ {} excluded)".format(
                path, ik, nbu, seed, k + 1, nb, len(excluded)))
        # exclude_bands: the file has only the other bands (pw2wannier90) or all of them
        kept = np.arange(nb) if nbu == nb else np.setdiff1d(np.arange(nbu), excluded)
        if W is None:
            M0, ng = M, int(np.prod(M))
            W = np.empty((nw, ns, *mesh, ng), np.complex64)
            frac = [np.arange(m) / m for m in M]
        elif M != M0:
            raise SystemExit("{}: another real-space grid (reduce_unk or k-dependent?)".format(path))
        col = {b: i for i, b in enumerate(kept[bands[k]])}
        acc = np.zeros((nw, ns, ng), complex)
        for b in range(max(col) + 1):
            for s in range(ns):
                d = next(rec)
                if b in col:
                    u = np.frombuffer(d, "<c16" if len(d) == 16 * ng else "<c8")
                    acc[:, s] += V[k][col[b]][:, None] * u
        x, y, z = (np.exp(2j * np.pi * kpt[k, i] * frac[i]) for i in range(3))
        W[(slice(None), slice(None), *(jk[k] % mesh))] = acc * (z[:, None, None] * y[:, None] * x).ravel()
    dV = abs(np.linalg.det(lat)) / ng
    out, norms = np.empty((nw, ns, *(mesh * M0)), np.complex64), np.zeros(nw)
    for n in range(nw):
        # sum over k = Fourier transform to the cells T of the supercell; x runs fastest in the file
        w = np.fft.ifftn(W[n], axes=(1, 2, 3)).reshape(ns, *mesh, M0[2], M0[1], M0[0])
        w = w.transpose(0, 1, 6, 2, 5, 3, 4).reshape(out.shape[1:])
        norms[n] = float(np.sum(np.abs(w) ** 2, dtype=float)) * dV
        out[n] = w / np.sqrt(norms[n])
    return out, norms, np.array(M0)


WF_MAGIC = b"WTBWF001"


def hr_digest(seed):
    """the wannierization a file of functions belongs to: sha256 of seedname_hr.dat without its first line (the date)"""
    with open(seed + "_hr.dat", "rb") as f:
        f.readline()
        return hashlib.sha256(f.read()).digest()


def save_functions(seed, lat, centres, w, norms, M):
    """seedname_wf.bin: the functions of unk_functions, to compute other form factors without the UNK files.
    Little-endian stream (Fortran access='stream'): character(8) 'WTBWF001'; integer(4) nw, ns (spin components),
    mesh(3) (cells of the supercell), M(3) (grid points per cell); character(32) hr_digest; real(8) lat(3,3)
    (lat(:,i) = a_i, A), tau(3,nw) (A), norms(nw); complex(4) w(M3*mesh3, M2*mesh2, M1*mesh1, ns, nw), the point
    (i3,i2,i1) at sum_i (i_i - 1)/M_i a_i"""
    with open(seed + "_wf.bin", "wb") as f:
        f.write(WF_MAGIC)
        np.array([*w.shape[:2], *(np.array(w.shape[2:]) // M), *M], "<i4").tofile(f)
        f.write(hr_digest(seed))
        for x in (lat, centres, norms):
            np.asarray(x, "<f8").tofile(f)
        w.astype("<c8", copy=False).tofile(f)
        size = f.tell()
    print("wrote {}_wf.bin ({:.2f} GB: the Wannier functions, for --ff-load)".format(seed, size / 1e9))


def load_functions(seed, nw):
    """(w, norms, M) of save_functions, if the file belongs to this seedname_hr.dat"""
    path = seed + "_wf.bin"
    if not os.path.exists(path):
        raise SystemExit("--ff-load: no {} (write it with --ff-unk --ff-save)".format(path))
    with open(path, "rb") as f:
        if f.read(8) != WF_MAGIC:
            raise SystemExit("{} is not a file of Wannier functions".format(path))
        n, ns, *v = (int(x) for x in np.fromfile(f, "<i4", 8))
        mesh, M = np.array(v[:3]), np.array(v[3:])
        if f.read(32) != hr_digest(seed):
            raise SystemExit("{} is of another wannierization than {}_hr.dat".format(path, seed))
        if n != nw:
            raise SystemExit("{} has {} functions, {}.wout {}".format(path, n, seed, nw))
        norms = np.fromfile(f, "<f8", 9 + 4 * n)[9 + 3 * n:]
        w = np.fromfile(f, "<c8")
    shape = (n, ns, *(mesh * M))
    if w.size != np.prod(shape):
        raise SystemExit("{} is incomplete".format(path))
    return w.reshape(shape), norms, M


def ws_weights(lat, centres, R, mesh):
    """(nR, n, m): 1/(number of equally near images) when function n of cell R is the image nearest to m in the
    supercell of the k mesh, else 0. The functions of --ff-unk have the period of that supercell: without this a pair
    wider than half of it would be counted again at R + supercell"""
    c = np.asarray(centres)
    shift = np.array(list(np.ndindex(5, 5, 5))) - 2
    d0 = (np.asarray(R) @ lat)[:, None, None] + c[None, :, None] - c[None, None]
    images = np.array([np.linalg.norm(d0 + (t * mesh) @ lat, axis=-1) for t in shift])
    near = images <= images.min(axis=0) + 1e-3
    return near[62] / near.sum(axis=0)                     # shift[62] = (0, 0, 0)


class AddTo:
    """in place of FFWriter in compute: adds to F (compute sets), for the second spin component"""

    def __init__(self, F):
        self.F, self.target = self, F

    def __setitem__(self, key, value):
        self.target[key] += value


def compute_spins(writer, grid, spins, R, Qsets, weights=None, nproc=1):
    """compute summed over the spin components of the functions, times weights (ws_weights); the R are shared among
    nproc processes, each on its own part of the memory map of the file"""
    def part(iR):
        for i in iR:
            for groups in spins:
                compute(AddTo(writer.F[:, i:i + 1]), grid, groups, R[i:i + 1], Qsets)

    if nproc == 1 and len(spins) == 1:
        compute(writer, grid, spins[0], R, Qsets)
    elif nproc == 1:
        part(range(len(R)))
    else:
        fork = multiprocessing.get_context("fork")
        jobs = [fork.Process(target=part, args=(range(i, len(R), nproc),)) for i in range(nproc)]
        for j in jobs:
            j.start()
        for j in jobs:
            j.join()
        if any(j.exitcode for j in jobs):
            raise SystemExit("--ff-nproc: a process stopped (memory?); the form-factor file is incomplete")
    if weights is not None:
        ix = [g.index[0] for g in spins[0]]
        for iq in range(len(writer.F)):
            writer.F[iq][:, ix] *= weights[:, ix].astype(np.float32)


def dipole_check(grid, spins, centres, rdat):
    """max |<m,0|r - tau_m|n,R> - Wannier90's| over the 3 nw largest elements of seedname_r.dat with m != n or R != 0"""
    nw = len(centres)
    keys = sorted((k for k in rdat if k[3] != k[4] or any(k[:3])), key=lambda k: -np.linalg.norm(rdat[k]))[:3 * nw]
    dr = 0.0
    for k in keys:
        m, n, R = k[3] - 1, k[4] - 1, np.array(k[:3])
        r = 0.0
        for groups in spins:
            A, B = groups[m], groups[n]
            lo, shape = _pair_region(grid, A, B, B.centre + R @ grid.lat)
            rho = np.conj(A.on(lo, shape)[0]) * B.on(lo - R * grid.M, shape)[0]
            r = r + np.einsum("abc,abcx->x", rho, grid.points(lo, shape) - centres[m]) * grid.dV
        dr = max(dr, float(np.abs(r - rdat[k]).max()))
    return len(keys), dr


def spin_tag(seed):
    """the extension of the UNK files of a run: NC (spinors), 2 (spin = down in the .win) or 1"""
    if model_type(seed)[0] == "SOC":
        return "NC"
    if os.path.exists(seed + ".win"):
        txt = "\n".join(l.split("!")[0].split("#")[0] for l in open(seed + ".win"))
        m = re.search(r"^\s*spin\s*[=:]?\s*(\S+)", txt, re.I | re.M)
        if m and "down" in m.group(1).lower():
            return "2"
    return "1"


def pair_dipole(grid, A, B, R):
    """<m,0| r |n,R> of two plotted functions (window groups)"""
    rc = np.asarray(R) @ grid.lat
    lo, shape = _pair_region(grid, A, B, B.centre + rc)
    wa, wb = A.on(lo, shape)[0], B.on(lo - np.asarray(R) * grid.M, shape)[0]
    r = grid.points(lo, shape)
    return np.einsum("abc,abcx->x", np.conj(wa) * wb, r) * grid.dV


def fix_phases(grid, groups, rdat):
    """p_n with w_n = p_n w~_n (w~ the plot), from r_mn(R) = conj(p_m) p_n r~_mn(R),
    along the largest off-diagonal elements of seedname_r.dat"""
    nw = len(groups)
    cand = sorted(((float(np.linalg.norm(v)), k) for k, v in rdat.items()
                   if (k[3] != k[4] or any(k[:3])) and abs(k[3] - k[4]) + sum(map(abs, k[:3])) > 0),
                  reverse=True)
    p = {0: 1.0 + 0j}
    checks = []
    while len(p) < nw:
        for size, k in cand:
            m, n = k[3] - 1, k[4] - 1
            if (m in p) == (n in p) or size < 1e-6:
                continue
            R = np.array(k[:3])
            rt = pair_dipole(grid, groups[m], groups[n], R)
            r = rdat[k]
            c = np.vdot(rt, r) / np.vdot(rt, rt)        # r = c rt, c = conj(p_m) p_n
            if m in p:
                p[n] = p[m] * c / abs(c)
            else:
                p[m] = p[n] * np.conj(c) / abs(c)
            checks.append((k, abs(c)))
            break
        else:
            raise SystemExit("the phases of functions {} are not fixed by seedname_r.dat".format(
                sorted(set(range(nw)) - set(p))))
    ph = np.array([p[m] for m in range(nw)])
    for m, g in enumerate(groups):
        g.values = (g.values * ph[m]).astype(np.complex64)
    return ph, checks


def main():
    ap = argparse.ArgumentParser(description="Wannier90 model -> WanTiBEXOS input (DFT= \"W\")")
    ap.add_argument("seedname", help="Wannier90 seedname: reads seedname.wout and seedname_hr.dat "
                                     "(and seedname_r.dat, the plotted functions for --formfactor)")
    ap.add_argument("--type", choices=["auto", "NP", "SOC"], default="auto",
                    help="type written in the first line of the file: SOC for a spinor model (spinors = true), NP "
                         "otherwise; auto reads it from seedname.nnkp (spinor_projections) or seedname.win "
                         "(spinors) [auto]")
    ap.add_argument("--down", metavar="SEEDNAME_DN", default=None,
                    help="spin-polarized model: the seedname of the spin-down run (seedname is then the spin-up run); "
                         "writes PREFIX-SP.dat with the two hr.dat, basis_set-SP and, with both _r.dat, PREFIX-SP_r.dat")
    ap.add_argument("-o", "--output", metavar="PREFIX", default=None,
                    help="--down: prefix of the SP files [the common part of the two seednames]")
    ap.add_argument("--efermi", type=float, default=0.0, help="Fermi level in eV written in the header of the file [0.0]")
    ap.add_argument("--rmat-2d", action="store_true",
                    help="layer with one k point along a3 (z): also write seedname_r2d.dat, seedname_r.dat with the z "
                         "dipoles corrected (sign and centres) from seedname.mmn and seedname.chk; not with --down")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write seedname_ff.bin (PREFIX-SP_ff.bin with --down), the form factors of the Wannier "
                         "functions, from their plots (seedname_00001.xsf, ...) and seedname_r.dat")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0, help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-radius", type=float, default=5.0, help="--formfactor: each Wannier function is cut at this many sqrt(spread) from its centre [5.0]")
    ap.add_argument("--ff-unk", action="store_true",
                    help="--formfactor: build the Wannier functions from the UNK files and seedname.chk instead of the "
                         "plots; needed for spinor models")
    ap.add_argument("--ff-save", action="store_true",
                    help="--ff-unk: also write the functions to seedname_wf.bin, for --ff-load")
    ap.add_argument("--ff-load", action="store_true",
                    help="--formfactor: take the functions from seedname_wf.bin instead of the UNK files (any --mesh, "
                         "--ff-ecut and --ff-radius)")
    ap.add_argument("--ff-nproc", type=int, default=1, metavar="N",
                    help="--formfactor: share the lattice vectors among N processes (with OMP_NUM_THREADS=1) [1]")
    ap.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")
    ap.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    ap.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    a = ap.parse_args()
    if not a.ff_img_tol >= 0.0:
        ap.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = a.ff_img_tol
    if a.ff_nproc < 1:
        ap.error("--ff-nproc must be >= 1")
    if a.ff_save and not a.ff_unk or a.ff_unk and a.ff_load:
        ap.error("--ff-save goes with --ff-unk, --ff-load without it")
    if a.ff_only:
        a.formfactor = True
    if a.formfactor and a.mesh is None:
        ap.error("--formfactor needs --mesh NGX NGY NGZ, the k-point mesh of the BSE")
    if a.down is not None:
        if a.type == "SOC":
            ap.error("--down builds an SP model; --type SOC does not apply")
        if a.rmat_2d:
            ap.error("--rmat-2d does not go with --down")
        return main_sp(a)
    seed = a.seedname
    lat, centres, spreads, nk = read_wout(seed + ".wout")
    nw, Rhr = read_hr(seed + "_hr.dat")
    if nw != len(centres):
        raise SystemExit("{}.wout has {} functions, {}_hr.dat {}".format(seed, len(centres), seed, nw))
    rfile = seed + "_r.dat"
    if a.rmat_2d:
        rmat_2d(seed, lat, centres)
        rfile = seed + "_r2d.dat"
    if a.formfactor:
        if model_type(seed)[0] == "SOC" and not (a.ff_unk or a.ff_load):
            raise SystemExit("{} is a spinor model: its form factors need --ff-unk (UNKnnnnn.NC and {}.chk)".format(seed, seed))
        radius = a.ff_radius * np.sqrt(spreads)
        R = lattice_vectors(lat, centres, radius, periodic=[bool(np.any(Rhr[:, i])) for i in range(3)])
        weights = None
        if a.ff_unk or a.ff_load:
            weights = ws_weights(lat, centres, R, nk)
            keep = weights.any(axis=(1, 2))
            R, weights = R[keep], weights[keep]
        Qd, Qe = direct_q(lat, a.mesh), exchange_g(lat, a.ff_ecut)
        ffname = seed + "_ff.bin"
        confirm_size(ffname, nw, len(R), len(Qd) + len(Qe), a.yes, len(Qd), len(Qe))
    if os.path.exists(seed + "_wsvec.dat"):
        # after each "R1 R2 R3 m n" line: the number of images, then their shifts
        rows = [l.split() for l in open(seed + "_wsvec.dat").read().split("\n")[1:] if l.strip()]
        if any((len(r) == 1 and r[0] != "1") or (len(r) == 3 and r != ["0", "0", "0"]) for r in rows):
            print("warning: {}_wsvec.dat has images other than R itself (use_ws_distance); "
                  "WanTiBEXOS does not apply them".format(seed))
    if not a.ff_only:
        if a.type == "auto":
            kind, why = model_type(seed)
        else:
            kind, why = a.type, "--type"
        write_params("{}-{}.dat".format(seed, kind), lat, a.efermi, seed + "_hr.dat", kind)
        print("wrote {0}-{1}.dat (type {1}, from {2}; DFT= \"W\", PARAMS_FILE); BSE_CENTER_FILE: {3}".format(
            seed, kind, why, rfile))
        bs = "basis_set-" + kind
        if not os.path.exists(seed + ".nnkp"):
            print("{} not written: no {}.nnkp (wannier90 -pp)".format(bs, seed))
        else:
            proj = read_nnkp_projections(seed + ".nnkp")
            if not proj:
                print("{} not written: {}.nnkp has no projections (auto_projections)".format(bs, seed))
            elif len(proj) != nw:
                print("{} not written: {}.nnkp has {} projections, the model {} functions".format(
                    bs, seed, len(proj), nw))
            else:
                nx = write_basis_set(bs, lat, proj, read_wout_atoms(seed + ".wout"))
                print("wrote {} ({} functions, {} on no atom: species X{})".format(
                    bs, nw, nx, "; spinors in Wannier90's order, up and down alternating per projection"
                    if kind == "SOC" else ""))
    if not a.formfactor:
        return 0

    ch = channel_functions(seed, lat, centres, radius, nk, unk=a.ff_unk, save=a.ff_save, load=a.ff_load, rfile=rfile)
    wr = FFWriter(ffname, lat, centres, R, np.vstack([Qd, Qe]), len(Qd), a.mesh, a.ff_ecut)
    grid = ch["grid"]
    compute_spins(wr, grid, ch["spins"], R, [(Qd, 0), (Qe, len(Qd))], weights, a.ff_nproc)
    wr.close()
    dS = ff_overlap_check(ffname, Qd, R, [(0, nw)])
    print("form factors: {} written (BSE_FF_FILE; grid {}x{}x{} per cell)".format(ffname, *grid.M))
    report_channel(seed, ch)
    print("  max |F(R;0) - delta| {:.1e}".format(dS))
    return 0


def channel_functions(seed, lat, centres, radius, nk, offset=0, unk=False, save=False, load=False, rfile=None):
    """the plotted functions of one Wannier90 run as window groups (indices
    from offset), normalised and with their phases fixed by seedname_r.dat; "spins": [groups of each spin component]"""
    rfile = rfile or seed + "_r.dat"
    if unk or load:
        w, norms, M = load_functions(seed, len(centres)) if load else unk_functions(seed, lat, centres, spin_tag(seed))
        if save:
            save_functions(seed, lat, centres, w, norms, M)
        grid = Grid(lat, M)
        spins = [[Group([n], centres[n], radius[n], np.zeros(3, int), w[n, i][None], [True] * 3) for n in range(len(w))]
                 for i in range(w.shape[1])]
        kept = np.sum([kept_norms(grid, groups) for groups in spins], axis=0)
        check = dipole_check(grid, spins, centres, read_rdat(rfile)) if os.path.exists(rfile) else None
        for g in (g for groups in spins for g in groups):
            g.index = [i + offset for i in g.index]
        return {"spins": spins, "grid": grid, "norms": norms, "kept": kept, "unk": check,
                "from": seed + "_wf.bin" if load else "the UNK files and {}.chk".format(seed)}
    if not os.path.exists(rfile):
        raise SystemExit("--formfactor needs {}_r.dat (write_rmn = .true.) for the phases".format(seed))
    groups, grid, norms = plotted_groups(seed, lat, centres, radius, nk)
    rdat = read_rdat(rfile)
    ph, checks = fix_phases(grid, groups, rdat)
    kept = kept_norms(grid, groups)
    dr = max(float(np.abs(pair_dipole(grid, groups[k[3] - 1], groups[k[4] - 1], np.array(k[:3]))
                          - rdat[k]).max()) for k, _ in checks) if checks else 0.0
    for g in groups:
        g.index = [i + offset for i in g.index]
    return {"spins": [groups], "grid": grid, "norms": norms, "ph": ph, "checks": checks, "kept": kept, "dr": dr}


def kept_norms(grid, groups):
    """the norm of each function within its radius"""
    kept = []
    for g in groups:
        lo, shape = grid.box(g.centre, g.radius, maxwidth=g.period)
        pts = grid.points(lo, shape) - g.centre
        w = g.on(lo, shape)[0]
        kept.append(float(np.sum(np.abs(w) ** 2 * (np.sum(pts * pts, axis=-1) <= g.radius ** 2))) * grid.dV)
    return kept


def report_channel(seed, ch):
    """what channel_functions found, printed"""
    if "unk" in ch:
        print("  {}: functions from {}, {} spin component(s); norms before normalising {:.4f}-{:.4f}; "
              "norm within the radii {:.5f}-{:.5f}".format(seed, ch["from"], len(ch["spins"]), ch["norms"].min(),
                                                           ch["norms"].max(), min(ch["kept"]), max(ch["kept"])))
        if ch["unk"]:
            print("  {}: max |r_mn(R) - Wannier90's| on its {} largest elements: {:.1e} A".format(seed, *ch["unk"]))
        return
    print("  {}: plots normalised by {:.4g}-{:.4g}; norm within the radii {:.5f}-{:.5f}".format(
        seed, 1 / np.sqrt(ch["norms"].max()), 1 / np.sqrt(ch["norms"].min()), min(ch["kept"]), max(ch["kept"])))
    print("  {}: phases of the plots: {}; max |r_mn(R) - Wannier90's| on the {} pairs that fixed them: "
          "{:.1e} A".format(seed, " ".join("{:+.0f}".format(np.angle(p, deg=True)) for p in ch["ph"]),
                            len(ch["checks"]), ch["dr"]))


def ff_overlap_check(path, Qd, R, blocks):
    """max |F(R; 0) - delta_mn delta_R0| over the diagonal blocks [(start, stop)]
    and max |F(R; 0)| between blocks (different spins: zero by construction)"""
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Ri in enumerate(R):
        S = np.asarray(ff["F"][iq0, iR], dtype=complex)
        for i0, i1 in blocks:
            blk = S[i0:i1, i0:i1]
            dS = max(dS, float(np.abs(blk - (np.eye(i1 - i0) if not np.any(Ri) else 0.0)).max()))
        for a0, a1 in blocks:
            for b0, b1 in blocks:
                if a0 != b0:
                    dS = max(dS, float(np.abs(S[a0:a1, b0:b1]).max()))
    return dS


def check_spin_keyword(seed, want):
    """--formfactor in SP: Wannier90 plots from UNKnnnnn.1 (spin = up, its
    default) or UNKnnnnn.2 (spin = down); the .win of each run must ask for its
    own channel, else the plots of the down run are made of the up states"""
    win = seed + ".win"
    if not os.path.exists(win):
        print("warning: no {} to check that it plots the {} channel (spin = {})".format(win, want, want))
        return
    txt = "\n".join(l.split("!")[0].split("#")[0] for l in open(win))
    m = re.search(r"^\s*spin\s*[=:]?\s*(\S+)", txt, re.I | re.M)
    v = m.group(1).strip().lower() if m else "up"       # Wannier90: 'up' or 'down' anywhere in the value
    got = "down" if "down" in v else "up" if "up" in v else v
    if got != want:
        raise SystemExit("{} plots the {} channel (spin = {}{}); the {} run needs spin = {} for --formfactor "
                         "(Wannier90 reads UNKnnnnn.{} for the plots)".format(
                             win, got, got, "" if m else ", the default", want, want, 1 if want == "up" else 2))

if __name__ == "__main__":
    sys.exit(main())
