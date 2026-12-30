#!/usr/bin/env python3
import sisl
import numpy as np
#import matplotlib.pyplot as plt
import os
import struct
import argparse
import sys

############################################################################
def calctype(data):
    
    if data == 'unpolarized':
     outdata = 'NP'
        
    elif data == 'polarized':
     outdata = 'SP'
        
    elif data == 'non-colinear':
     outdata = 'SOC'
        
    elif data == 'spin-orbit':
     outdata = 'SOC'
            
    return outdata   


# orbital names of the real spherical harmonics (l, m): the convention of sisl/SIESTA,
# m = -l..l (p: py, pz, px; d: dxy, dyz, dz2, dxz, dx2-y2), the one of every interface
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    """s, px, ..., the last column of basis_set-*"""
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))

def psi(orbital, pts):
    """the basis function with the sign of its name in basis_set-*: the real harmonics of SIESTA and sisl are
    (-1)^m times those (-px, -py, -dxz, -dyz, ...)"""
    return (-1)**orbital.m*orbital.psi(pts)


def basis_signs(tshs):
    """H and S of tshs in the same functions as psi()"""
    sgn = np.array([(-1.0)**o.m for atom in tshs.geometry.atoms for o in atom.orbitals])
    csr = tshs._csr
    csr.finalize()
    rows = np.repeat(np.arange(tshs.no), csr.ncol)
    csr._D *= (sgn[rows]*sgn[csr.col % tshs.no])[:, None]


def ncases(var):
    # 13 significant digits: S(k) of an LCAO basis is close to singular, and
    # rounding H and S to 6 decimals grows with energy in the eigenvalues
    return "%.12e"%var

###############################################################################
# --rmatrix: position matrix of the SIESTA basis
#
# X_ij(R) = <phi_i,0| r |phi_j,R> (Angstrom, absolute coordinates, the frame
# of basis_set-*), with phi_i,0 orbital i of the home cell and phi_j,R
# orbital j of the cell R, written as tb-*_r.dat in the layout of Wannier90's
# seedname_r.dat (which WanTiBEXOS' rmn_read parses). It is the matrix of
# the non-orthogonal SIESTA basis, not of orthonormal Wannier functions, so
# WanTiBEXOS reads it as BSE_CENTER_FILE with DFT=S for the part of the
# optical dipole that H(R), S(R) and the orbital centres miss, the dipoles
# <phi_i|r - (r_i + r_j)/2|phi_j> between basis orbitals (the kernel takes
# the orbital centres of basis_set-*).
# It needs the basis functions, here the ones sisl reads from the
# *.ion.nc/*.ion.xml files next to the fdf.
#
# Each atom pair is integrated over the region where both of its orbitals
# can be non-zero: two centres A, B in bipolar coordinates (r_a, r_b, phi)
# about the A-B axis, volume element r_a r_b/d dr_a dr_b dphi; one centre in
# spherical coordinates. The phi (and theta) integrands are trigonometric
# polynomials of low degree, integrated exactly by the uniform (Gauss) rules;
# r_a and r_b use Gauss-Legendre on pieces split at every orbital cutoff (and
# wherever the r_b range crosses one), so each piece is smooth. The same
# quadrature gives the overlap, which is checked against SIESTA's S.

def _gauss_pieces(lo, hi, cuts, n):
    """Gauss-Legendre nodes and weights on [lo, hi], split at the cuts inside"""
    edges = np.unique([lo, hi] + [c for c in cuts if lo < c < hi])
    x, w = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a > 1e-10:
            xs.append(0.5*(b-a)*x + 0.5*(b+a))
            ws.append(0.5*(b-a)*w)
    if not xs:
        return np.empty(0), np.empty(0)
    return np.concatenate(xs), np.concatenate(ws)


def _pair_quadrature(A, B, cut_a, cut_b, n=24, nphi=12):
    """Points and weights for integrals over the region where an orbital
    on A (cutoff radii cut_a) and one on B (cut_b) are both non-zero;
    None when they do not overlap. One centre: 2n radial nodes per piece
    (cheap, and the slowest to converge)."""
    Ra, Rb = max(cut_a), max(cut_b)
    phi = 2*np.pi*np.arange(nphi)/nphi
    d = np.linalg.norm(B - A)
    if d < 1e-8:
        r, wr = _gauss_pieces(0.0, min(Ra, Rb), list(cut_a) + list(cut_b), 2*n)
        ct, wt = np.polynomial.legendre.leggauss(8)
        st = np.sqrt(1.0 - ct**2)
        pts = A + r[:, None, None, None]*np.stack(np.broadcast_arrays(
            st[:, None]*np.cos(phi), st[:, None]*np.sin(phi),
            ct[:, None]*np.ones(nphi)), -1)[None]
        w = (wr*r*r)[:, None, None]*wt[None, :, None]*(2*np.pi/nphi)
        w = np.broadcast_to(w, pts.shape[:3])
        return pts.reshape(-1, 3), w.reshape(-1)
    if d >= Ra + Rb:
        return None
    ez = (B - A)/d
    t = np.array([1.0, 0.0, 0.0]) if abs(ez[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    ex = t - ez*(t @ ez)
    ex /= np.linalg.norm(ex)
    ey = np.cross(ez, ex)
    circle = np.cos(phi)[:, None]*ex + np.sin(phi)[:, None]*ey
    cuts = list(cut_a) + [d] + [c + d for c in cut_b] + [c - d for c in cut_b] \
        + [d - c for c in cut_b]
    ra, wa = _gauss_pieces(0.0, Ra, cuts, n)
    P, W = [], []
    for x, wx in zip(ra, wa):
        lo, hi = abs(x - d), min(x + d, Rb)
        if hi - lo < 1e-10:
            continue
        rb, wb = _gauss_pieces(lo, hi, cut_b, n)
        z = (x*x - rb*rb + d*d)/(2*d)
        rho = np.sqrt(np.clip(x*x - z*z, 0.0, None))
        P.append((A + z[:, None, None]*ez + rho[:, None, None]*circle).reshape(-1, 3))
        W.append(np.repeat(wx*x*rb*wb/d*(2*np.pi/nphi), nphi))
    return np.concatenate(P), np.concatenate(W)


def position_matrix(geom, n=24):
    """X[isc, i, j, :] = <phi_i,0| r |phi_j,R_isc> and the overlap Sq from
    the same quadrature, for every supercell isc of geom (sisl order)."""
    no, ncell = geom.no, geom.n_s
    X = np.zeros((ncell, no, no, 3))
    Sq = np.zeros((ncell, no, no))
    try:
        for atom in geom.atoms.atom:
            for o in atom.orbitals:
                o.psi(np.zeros((1, 3)))
    except Exception:
        sys.exit('--rmatrix needs the basis functions: run with the '
                 '*.ion.nc or *.ion.xml files SIESTA wrote next to the fdf')
    for isc in range(ncell):
        R = geom.lattice.sc_off[isc] @ geom.cell
        for a, atoma in enumerate(geom.atoms):
            A = geom.xyz[a]
            oa = geom.a2o(a, all=True)
            for b, atomb in enumerate(geom.atoms):
                B = geom.xyz[b] + R
                q = _pair_quadrature(A, B, [o.R for o in atoma.orbitals],
                                     [o.R for o in atomb.orbitals], n)
                if q is None:
                    continue
                pts, w = q
                fa = np.array([psi(o, pts - A) for o in atoma.orbitals])*w
                fb = np.array([psi(o, pts - B) for o in atomb.orbitals])
                ob = geom.a2o(b, all=True)
                Sq[isc, oa[:, None], ob] = fa @ fb.T
                for c in range(3):
                    X[isc, oa[:, None], ob, c] = (fa*pts[:, c]) @ fb.T
    return X, Sq


def write_rmatrix(fname, geom, X, nspin, source):
    """tb-*_r.dat in the Wannier90 seedname_r.dat layout: integer R, then
    m n Re(x) Im(x) Re(y) Im(y) Re(z) Im(z) with m (the home-cell orbital)
    running fastest; nspin = 2 repeats X in both spin blocks (r is
    spin-diagonal), in the orbital order of tb-*.dat."""
    no, ncell = geom.no, geom.n_s
    with open(fname, 'w') as f:
        print(f'siesta2wtb.py: <m,0|r|n,R> (Angstrom) of the SIESTA basis of {source}', file=f)
        print(nspin*no, file=f)
        print(ncell, file=f)
        for isc in range(ncell):
            r1, r2, r3 = geom.lattice.sc_off[isc]
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = X[isc, m, n_] if s2 == s else np.zeros(3)
                            print('%5d%5d%5d%5d%5d' % (r1, r2, r3, s2*no+m+1, s*no+n_+1)
                                  + ''.join('%16.10f%16.10f' % (v, 0.0) for v in x), file=f)

###############################################################################
# Binary tight-binding file (from wtb_tbfile.py, which also reads both layouts
# and converts between them: python3 wtb_tbfile.py info|convert ...)
#
# Little endian, Fortran stream access:
#   char(8) 'WTBTB001'; int32 version (1), N, nvec; float32 scissor, Fermi
#   level; char(4) 'NP', 'SP' or 'SOC'; float32(3,3) lattice (A); float32(nvec,3)
#   translation of each image (A, all x, then all y, then all z); then per
#   lattice vector: int64 nnz, int32(nnz) row i, int32(nnz) column j (1-based),
#   float32(nnz) Re H, Im H (eV), S. Elements not stored are zero.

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

###############################################################################
# --formfactor: form factors of the SIESTA basis (from wtb_formfactor.py,
# the part for orbitals that vanish beyond their radius)
#
#   F_mn(R; Q) = <m,0| exp(iQ.r) |n,R> = int phi_m(r)^* exp(iQ.r) phi_n(r - R) d^3r,
#
# r measured from the origin of the lattice (the frame of the orbital centres),
# so that the Bloch states of the model have the exact pair densities
# <c k|exp(iQ.r)|c' k'> = sum_mn c_m(k)^* c'_n(k') sum_R exp(ik'.R) F_mn(R; Q),
# Q = k - k' + G (F_mn(R; 0) is the overlap S_mn(R)). Two sets of Q:
#   * direct term: every mesh vector q = (i/N1, j/N2, l/N3) of the BSE mesh
#     (--mesh) as its shortest images q - G, as bse_q_images of WanTiBEXOS
#     chooses them (ties within 1e-4);
#   * exchange term (local fields): the G != 0 with hbar^2 G^2/2m <= --ff-ecut.
# The integrals are sums over a real-space grid aligned with the lattice
# vectors, where exp(iQ.r) separates in crystal coordinates (three successive
# one-dimensional sums per pair of atoms), over the overlap of the spheres of
# the two atoms. R is kept when some pair of orbitals is closer than the sum of
# their radii; the file size is known from that before anything is computed.
#
# File tb-*_ff.bin, little-endian stream (Fortran access='stream'):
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

###############################################################################

def write_tb_binary(tshs, sptype2, scs, fermi):
    """tb-NP.bin, tb-sp.bin, tb-nc.bin or tb-soc.bin: the H(R) and S(R) that the text writers below print element by
    element, from the sparse matrices of sisl a lattice vector at a time (BinaryWriter above describes the layout). The
    blocks are those of the text writers: the up-up, up-down, down-up and down-down blocks of the spin components of sisl."""
    suffix, ncomp = {'unpolarized': ('NP', 1), 'polarized': ('sp', 2), 'non-colinear': ('nc', 4),
                     'spin-orbit': ('soc', 8)}[sptype2]
    no = tshs.no
    nimg = tshs.nsc[0]*tshs.nsc[1]*tshs.nsc[2]
    nbasis = no if sptype2 == 'unpolarized' else 2*no
    # the Cartesian translation of each image (Angstrom), as in the first three columns of the text file
    rvec = np.array([tshs.geometry.o2sc(i*no) for i in range(nimg)], dtype=np.float64)
    comp = [tshs.tocsr(c) for c in range(ncomp)]
    over = tshs.tocsr(tshs.S_idx)
    fname = "tb-%s.bin" % suffix
    w = BinaryWriter(fname, calctype(sptype2), scs, fermi, tshs.cell, rvec, nbasis)
    z = np.zeros((no, no))
    for i in range(nimg):
        sl = slice(i*no, (i + 1)*no)
        c = [m[:, sl].toarray() for m in comp]
        s = over[:, sl].toarray()
        if sptype2 == 'unpolarized':
            re, im, sm = c[0], z, s
        elif sptype2 == 'polarized':
            re, im, sm = np.block([[c[0], z], [z, c[1]]]), np.zeros((nbasis, nbasis)), np.block([[s, z], [z, s]])
        elif sptype2 == 'non-colinear':
            # up-down Re = D2, Im = D3; down-up Re = D2, Im = -D3 (sisl: H_ud = D2 + i D3, H_du = D2 - i D3)
            re = np.block([[c[0], c[2]], [c[2], c[1]]])
            im = np.block([[z, c[3]], [-c[3], z]])
            sm = np.block([[s, z], [z, s]])
        else:
            re = np.block([[c[0], c[2]], [c[6], c[1]]])
            im = np.block([[c[4], c[3]], [c[7], c[5]]])
            sm = np.block([[s, z], [z, s]])
        w.add_block(re, im, sm)
    w.close()
    print("%s written (PARAMS_FILE; binary, %d of %d elements stored, %.1f MB)" % (
        fname, w.stored, nimg*nbasis**2, os.path.getsize(fname)/1e6))

###############################################################################

#inputfdf=  './teste-honpas/mos2.fdf'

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


_ap = argparse.ArgumentParser(
    description="SIESTA (via sisl) -> WanTiBEXOS tight-binding input (DFT= \"S\"): H(R) and S(R) of the run "
                "(tb-NP/SP/SOC), basis_set-*, system-info-*.txt; optionally the position matrix and form factors.",
    formatter_class=argparse.RawDescriptionHelpFormatter,
    epilog="The HSX file and the *.ion.xml/*.ion.nc files of the run must be next to the fdf.\n"
           "Example: python siesta2wtb.py RUN.fdf --format text --rmatrix --formfactor --mesh 12 12 1")
_ap.add_argument("fdf", help="SIESTA input file (.fdf) of the converged run")
# the layout of the tight-binding file tb-*.bin (binary, the default: sparse, single precision, what wtb.x reads
# with PARAMS_FORMAT= "binary", see BinaryWriter above) or tb-*.dat (text, PARAMS_FORMAT= "text"; the same
# numbers, ~12 times larger, ~420 times slower to read, and written by a Python loop over every element)
_ap.add_argument("--format", choices=("binary", "text"), default="binary",
                 help="layout of the tight-binding file: binary tb-<TYPE>.bin (sparse, single precision; wtb.x "
                      "PARAMS_FORMAT= \"binary\") or text tb-<TYPE>.dat (PARAMS_FORMAT= \"text\") [binary]")
_ap.add_argument("--rmatrix", action="store_true",
                 help="also write tb-<TYPE>_r.dat, the position matrix <i,0|r|j,R> of the basis "
                      "(BSE_CENTER_FILE), by real-space quadrature of the orbitals")
# The size of the form factor file is printed before anything is written; above 1 GB the script asks first,
# unless --yes.
_ap.add_argument("--formfactor", action="store_true",
                 help="also write tb-<TYPE>_ff.bin, the form factors <i,0|exp(iQ.r)|j,R> of the basis (BSE_FF_FILE) "
                      "for the direct term of the BSE on the --mesh k mesh and the exchange term up to --ff-ecut")
_ap.add_argument("--mesh", type=int, nargs=3, metavar=("NGX", "NGY", "NGZ"), default=None,
                 help="--formfactor: the k-point mesh of the BSE (required with --formfactor)")
_ap.add_argument("--ff-ecut", type=float, default=100.0,
                 help="--formfactor: exchange-term G vectors up to this energy, eV [100]")
# 0.15 A: for h-BN (DZP, 36x36) the lowest exciton within 0.01 meV of 0.1 A in a fifth of the time; 0.3 A moves
# it by 10 meV
_ap.add_argument("--ff-spacing", type=float, default=0.15,
                 help="--formfactor: real-space grid spacing, Angstrom [0.15]")
_ap.add_argument("--yes", action="store_true",
                 help="--formfactor: do not ask before writing a form factor file larger than 1 GB")
_ap.add_argument("--ff-only", action="store_true",
    help="write only the form factor file (implies --formfactor, needs --mesh): the other "
         "files in the output folder are not touched")
_ap.add_argument("--ff-img-tol", type=float, default=1.0e-3,
    help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
_ap.add_argument("--orbitals", action="store_true", help=ORB_HELP)
_ap.add_argument("--orbitals-only", action="store_true", help=ORB_ONLY_HELP)
_args = _ap.parse_args()
if not _args.ff_img_tol >= 0.0:
    _ap.error("--ff-img-tol must be >= 0")
globals()["TOL_IMG"] = _args.ff_img_tol
if _args.orbitals_only:
    if _args.ff_only:
        _ap.error("choose --ff-only or --orbitals-only")
    _args.orbitals, _args.formfactor, _args.rmatrix, _args.format = True, False, False, "binary"
    _args.fdf = os.path.abspath(_args.fdf)
    os.chdir(ff_only_dir("."))
if _args.ff_only:
    _args.formfactor, _args.rmatrix, _args.format = True, False, "binary"
    _args.fdf = os.path.abspath(_args.fdf)
    os.chdir(ff_only_dir("."))
inputfdf = _args.fdf
tbformat = _args.format
rmatrix = _args.rmatrix
formfactor = _args.formfactor
ffyes = _args.yes
ffmesh = _args.mesh
ffecut = _args.ff_ecut
ffspacing = _args.ff_spacing
if formfactor and ffmesh is None:
    sys.exit('--formfactor needs --mesh NGX NGY NGZ, the k-point mesh of the BSE')
#fermi= sys.argv[2]
fermi= 0.00

#os.system("cp ./teste-honpas/mos2.out ./teste-honpas/run.out")
geom = sisl.get_sile(inputfdf).read_geometry()
tshs = sisl.get_sile(inputfdf).read_hamiltonian(geometry=geom) #pegar hamiltoniano do siesta
# sisl >= 0.14 reads the geometry of the HSX file, whose orbitals have no radial functions (R = -1):
# the atoms of the fdf geometry carry the basis of the *.ion.nc/*.ion.xml files (--formfactor, --rmatrix)
for _atom in geom.atoms.atom:
 tshs.geometry.atoms.replace_atom([a for a in tshs.geometry.atoms.atom if a.tag == _atom.tag][0], _atom)

basis_signs(tshs)

#fermi = sisl.get_sile(folder).read_fermi_level()

scs = 0.0000 #scissors operator

nbasis= tshs.no
ncell=  tshs.nsc[0]*tshs.nsc[1]*tshs.nsc[2]
sptype=str(tshs.spin)

sptype2=sptype[5:-1].split(',')[0]   # 'Spin{unpolarized, kind=f}' in sisl >= 0.14

if formfactor:
 ffsuffix, ffnspin = {'unpolarized': ('NP', 1), 'polarized': ('sp', 2),
                      'non-colinear': ('nc', 2), 'spin-orbit': ('soc', 2)}[sptype2]
 ffname = "tb-%s_ff.bin" % ffsuffix
 fflat = np.array(tshs.geometry.cell)
 fftau, ffrad = [], []
 for ia, atom in enumerate(tshs.geometry.atoms):
  for orbital in atom.orbitals:
   fftau.append(tshs.geometry.xyz[ia])
   ffrad.append(orbital.R)
 fftau, ffrad = np.array(fftau), np.array(ffrad)
 # no lattice vectors along a direction without neighbours in SIESTA's supercell
 ffR = lattice_vectors(fflat, fftau, ffrad, periodic=[n > 1 for n in tshs.geometry.nsc])
 ffQd, ffQe = direct_q(fflat, ffmesh), exchange_g(fflat, ffecut)
 confirm_size(ffname, ffnspin*tshs.no, len(ffR), len(ffQd) + len(ffQe), ffyes, len(ffQd), len(ffQe))

if sptype2 == 'unpolarized' :

 f = open("system-info-NP.txt", "w")
 print(tshs, file=f)
 f.close()

 nbasis= tshs.no
 ncell=  tshs.nsc[0]*tshs.nsc[1]*tshs.nsc[2]
 sptype=str(tshs.spin)


 if tbformat == 'text':
  f = open("tb-NP.dat", "w")

  print(calctype(sptype2),file=f,flush=True)
  print(ncases(scs),file=f,flush=True)
  #os.system("grep 'siesta:         Fermi =' run.out | awk '{print $4;}' >>  honpas_tb-NP.dat")
  print(fermi,file=f)
  print(ncases(tshs.cell[0,0]),'',ncases(tshs.cell[0,1]),'',ncases(tshs.cell[0,2]),file=f)
  print(ncases(tshs.cell[1,0]),'',ncases(tshs.cell[1,1]),'',ncases(tshs.cell[1,2]),file=f)
  print(ncases(tshs.cell[2,0]),'',ncases(tshs.cell[2,1]),'',ncases(tshs.cell[2,2]),file=f)
  print(nbasis,file=f)
  print(ncell,file=f)
  print('#rcell x',' ','rcell y',' ','rcell z',' ','i',' ','j',' ','ReH',' ','ImH',' ','S',file=f)

  #row index j runs fastest (Wannier90 _hr order), as hamiltonian_nort_input_read expects
  for i in range(0,ncell):
   for k in range(0,nbasis):
    for j in range(0,nbasis):

     a = tshs.geometry.o2sc(k+i*nbasis)[0]
     b = tshs.geometry.o2sc(k+i*nbasis)[1]
     c = tshs.geometry.o2sc(k+i*nbasis)[2]
		
     d = tshs.H[j,k+i*nbasis]
     e = tshs.S[j,k+i*nbasis]
	
     print(ncases(a),' ',ncases(b), ' ',ncases(c), ' ',j+1,' ',k+1,' ',ncases(d),' ',ncases(0.00),' ',ncases(e),file=f)


  f.close()
 else:
  write_tb_binary(tshs, sptype2, scs, fermi)

 f = open("basis_set-NP", "w")

 print('#bindex aspecie ax ay az l m spin orbital',file=f)

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
    xyz = tshs.geometry.xyz[ia, :]
    for orbital in atom:
        print(io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',0,' ', orbital_name(orbital.l, orbital.m),file=f)
        io += 1

 f.close()


####################################################################

if sptype2 == 'polarized' :

 f = open("system-info-sp.txt", "w")
 print(tshs, file=f)
 f.close()

 nbasis= tshs.no
 ncell=  tshs.nsc[0]*tshs.nsc[1]*tshs.nsc[2]
 sptype=str(tshs.spin)


 f = open("basis_set-SP", "w")

 print('#bindex aspecie ax ay az l m spin orbital',file=f)

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
    xyz = tshs.geometry.xyz[ia, :]
    for orbital in atom:
        print(io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',1,' ', orbital_name(orbital.l, orbital.m),file=f)
        io += 1

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
    xyz = tshs.geometry.xyz[ia, :]
    for orbital in atom:
        print(nbasis+io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',-1,' ', orbital_name(orbital.l, orbital.m),file=f)
        io += 1

 f.close()


 if tbformat == 'text':
  f = open("tb-sp.dat", "w")

  print(calctype(sptype2),file=f,flush=True)
  print(ncases(scs),file=f,flush=True)
  #os.system("grep 'siesta:         Fermi =' run.out | awk '{print $4;}' >>  honpas_tb-sp.dat")
  print(fermi,file=f)
  print(ncases(tshs.cell[0,0]),'',ncases(tshs.cell[0,1]),'',ncases(tshs.cell[0,2]),file=f)
  print(ncases(tshs.cell[1,0]),'',ncases(tshs.cell[1,1]),'',ncases(tshs.cell[1,2]),file=f)
  print(ncases(tshs.cell[2,0]),'',ncases(tshs.cell[2,1]),'',ncases(tshs.cell[2,2]),file=f)
  print(2*nbasis,file=f)
  print(ncell,file=f)
  print('#rcell x',' ','rcell y',' ','rcell z',' ','i',' ','j',' ','ReH',' ','ImH',' ','S',file=f)
 #np.empty aloca todos os arrays vazios
 #alocando todos os arrays com 0

  S = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))
  reH = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))
  imH = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))

  a = np.zeros((ncell+1,(2*nbasis)+2))
  b = np.zeros((ncell+1,(2*nbasis)+2))
  c = np.zeros((ncell+1,(2*nbasis)+2))


  for i in range(0,ncell):
   for j in range(0,nbasis): 
    for k in range(0,nbasis):

 #parte up-up
  
     reH[i+1,j+1,k+1] = tshs[j,k+i*nbasis][0]
     #imH[i+1,j+1,k+1] = tshs[j,k+i*nbasis][4]
     S[i+1,j+1,k+1] = tshs.S[j,k+i*nbasis]

    

 #parte up-dn

     #reH[i+1,(j+1),(k+1)+nbasis] = tshs[j,k+i*nbasis][2]
     #imH[i+1,(j+1),(k+1)+nbasis] = tshs[j,k+i*nbasis][3]
     #S[i+1,(j+1),(k+1)+nbasis] = 0.0

 #parte dn-up

     #reH[i+1,(j+1)+nbasis,(k+1)] = tshs[j,k+i*nbasis][6]
     #imH[i+1,(j+1)+nbasis,(k+1)] = tshs[j,k+i*nbasis][7]
     #S[i+1,(j+1)+nbasis,(k+1)] = 0.0

 #parte dn-dn

     reH[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs[j,k+i*nbasis][1]
     #imH[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs[j,k+i*nbasis][5]
     S[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs.S[j,k+i*nbasis]
    
 #escrevendo a localização dos atomos da base

  for i in range(0,ncell):
   for k in range(0,nbasis): 

    a[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[0]
    b[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[1]
    c[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[2]
	
    a[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[0]
    b[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[1]
    c[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[2]
	

  #row index j runs fastest (Wannier90 _hr order), as hamiltonian_nort_input_read expects
  for i in range(1,ncell+1):
   for k in range(1,(2*nbasis)+1):
    for j in range(1,(2*nbasis)+1):
  	
 #   a = tshs.geometry.o2sc(k+i*nbasis)[0]
 #   b = tshs.geometry.o2sc(k+i*nbasis)[1]
 #   c = tshs.geometry.o2sc(k+i*nbasis)[2]
		
 #   d = tshs.H[j,k+i*nbasis]
 #   e = tshs.S[j,k+i*nbasis]
	
     print(ncases(a[i,k]),' ',ncases(b[i,k]), ' ',ncases(c[i,k]), ' ',j,' ',k,' ',ncases(reH[i,j,k]),' ',ncases(imH[i,j,k]),' ',ncases(S[i,j,k]),file=f)


  f.close()
 else:
  write_tb_binary(tshs, sptype2, scs, fermi)

####################################################################

if sptype2 == 'non-colinear' :

 f = open("system-info-nc.txt", "w")
 print(tshs, file=f)
 f.close()

 nbasis= tshs.no
 ncell=  tshs.nsc[0]*tshs.nsc[1]*tshs.nsc[2]
 sptype=str(tshs.spin)


 f = open("basis_set-SOC", "w")

 print('#bindex aspecie ax ay az l m spin orbital',file=f)

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
    xyz = tshs.geometry.xyz[ia, :]
    for orbital in atom:
        print(io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',1,' ', orbital_name(orbital.l, orbital.m),file=f)
        io += 1

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
    xyz = tshs.geometry.xyz[ia, :]
    for orbital in atom:
        print(nbasis+io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',-1,' ', orbital_name(orbital.l, orbital.m),file=f)
        io += 1

 f.close()


 if tbformat == 'text':
  f = open("tb-nc.dat", "w")

  print(calctype(sptype2),file=f,flush=True)
  print(ncases(scs),file=f,flush=True)
  #os.system("grep 'siesta:         Fermi =' run.out | awk '{print $4;}' >>  honpas_tb-nc.dat")
  print(fermi,file=f)
  print(ncases(tshs.cell[0,0]),'',ncases(tshs.cell[0,1]),'',ncases(tshs.cell[0,2]),file=f)
  print(ncases(tshs.cell[1,0]),'',ncases(tshs.cell[1,1]),'',ncases(tshs.cell[1,2]),file=f)
  print(ncases(tshs.cell[2,0]),'',ncases(tshs.cell[2,1]),'',ncases(tshs.cell[2,2]),file=f)
  print(2*nbasis,file=f)
  print(ncell,file=f)
  print('#rcell x',' ','rcell y',' ','rcell z',' ','i',' ','j',' ','ReH',' ','ImH',' ','S',file=f)

 #np.empty aloca todos os arrays vazios
 #alocando todos os arrays com 0

  S = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))
  reH = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))
  imH = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))

  a = np.zeros((ncell+1,(2*nbasis)+2))
  b = np.zeros((ncell+1,(2*nbasis)+2))
  c = np.zeros((ncell+1,(2*nbasis)+2))


  for i in range(0,ncell):
   for j in range(0,nbasis): 
    for k in range(0,nbasis):

 #parte up-up
  
      reH[i+1,j+1,k+1] = tshs[j,k+i*nbasis][0]
     #imH[i+1,j+1,k+1] = tshs[j,k+i*nbasis][4]
      S[i+1,j+1,k+1] = tshs.S[j,k+i*nbasis]

    

 #parte up-dn (sisl: H_ud = D2 + i D3, H_du = D2 - i D3)

      reH[i+1,(j+1),(k+1)+nbasis] = tshs[j,k+i*nbasis][2]
      imH[i+1,(j+1),(k+1)+nbasis] = tshs[j,k+i*nbasis][3]
      S[i+1,(j+1),(k+1)+nbasis] = 0.0

 #parte dn-up

      reH[i+1,(j+1)+nbasis,(k+1)] = tshs[j,k+i*nbasis][2]
      imH[i+1,(j+1)+nbasis,(k+1)] = -tshs[j,k+i*nbasis][3]
      S[i+1,(j+1)+nbasis,(k+1)] = 0.0

 #parte dn-dn

      reH[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs[j,k+i*nbasis][1]
     #imH[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs[j,k+i*nbasis][5]
      S[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs.S[j,k+i*nbasis]
    
 #escrevendo a localização dos atomos da base

  for i in range(0,ncell):
   for k in range(0,nbasis): 

    a[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[0]
    b[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[1]
    c[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[2]
	
    a[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[0]
    b[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[1]
    c[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[2]
	

  #row index j runs fastest (Wannier90 _hr order), as hamiltonian_nort_input_read expects
  for i in range(1,ncell+1):
   for k in range(1,(2*nbasis)+1):
    for j in range(1,(2*nbasis)+1):
  	
 #   a = tshs.geometry.o2sc(k+i*nbasis)[0]
 #   b = tshs.geometry.o2sc(k+i*nbasis)[1]
 #   c = tshs.geometry.o2sc(k+i*nbasis)[2]
		
 #   d = tshs.H[j,k+i*nbasis]
 #   e = tshs.S[j,k+i*nbasis]
	
     print(ncases(a[i,k]),' ',ncases(b[i,k]), ' ',ncases(c[i,k]), ' ',j,' ',k,' ',ncases(reH[i,j,k]),' ',ncases(imH[i,j,k]),' ',ncases(S[i,j,k]),file=f)


  f.close()
 else:
  write_tb_binary(tshs, sptype2, scs, fermi)

####################################################################

if sptype2 == 'spin-orbit' :

 f = open("system-info-soc.txt", "w")
 print(tshs, file=f)
 f.close()
 
 nbasis= tshs.no
 ncell=  tshs.nsc[0]*tshs.nsc[1]*tshs.nsc[2]
 sptype=str(tshs.spin)

 f = open("basis_set-SOC", "w")

 print('#bindex aspecie ax ay az l m spin orbital',file=f)

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
     xyz = tshs.geometry.xyz[ia, :]
     for orbital in atom:
         print(io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',1,' ', orbital_name(orbital.l, orbital.m),file=f)
         io += 1

 io = 0
 for ia, atom in enumerate(tshs.geometry.atoms):
     xyz = tshs.geometry.xyz[ia, :]
     for orbital in atom:
         print(nbasis+io+1,' ', atom.tag,' ', ncases(xyz[0]),' ', ncases(xyz[1]),' ', ncases(xyz[2]),' ', orbital.l,' ', orbital.m,' ',-1,' ', orbital_name(orbital.l, orbital.m),file=f)
         io += 1

 f.close()


 if tbformat == 'text':
  f = open("tb-soc.dat", "w")

  print(calctype(sptype2),file=f,flush=True)
  print(ncases(scs),file=f,flush=True)
  #os.system("grep 'siesta:         Fermi =' run.out | awk '{print $4;}' >>  honpas_tb-soc.dat")
  print(fermi,file=f)
  print(ncases(tshs.cell[0,0]),'',ncases(tshs.cell[0,1]),'',ncases(tshs.cell[0,2]),file=f)
  print(ncases(tshs.cell[1,0]),'',ncases(tshs.cell[1,1]),'',ncases(tshs.cell[1,2]),file=f)
  print(ncases(tshs.cell[2,0]),'',ncases(tshs.cell[2,1]),'',ncases(tshs.cell[2,2]),file=f)
  print(2*nbasis,file=f)
  print(ncell,file=f)
  print('#rcell x',' ','rcell y',' ','rcell z',' ','i',' ','j',' ','ReH',' ','ImH',' ','S',file=f)

 #np.empty aloca todos os arrays vazios
 #alocando todos os arrays com 0

  S = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))
  reH = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))
  imH = np.zeros((ncell+1,(2*nbasis)+2,(2*nbasis)+2))

  a = np.zeros((ncell+1,(2*nbasis)+2))
  b = np.zeros((ncell+1,(2*nbasis)+2))
  c = np.zeros((ncell+1,(2*nbasis)+2))


  for i in range(0,ncell):
   for j in range(0,nbasis): 
    for k in range(0,nbasis):

 #parte up-up
  
     reH[i+1,j+1,k+1] = tshs[j,k+i*nbasis][0]
     imH[i+1,j+1,k+1] = tshs[j,k+i*nbasis][4]
     S[i+1,j+1,k+1] = tshs.S[j,k+i*nbasis]

    

 #parte up-dn

     reH[i+1,(j+1),(k+1)+nbasis] = tshs[j,k+i*nbasis][2]
     imH[i+1,(j+1),(k+1)+nbasis] = tshs[j,k+i*nbasis][3]
     S[i+1,(j+1),(k+1)+nbasis] = 0.0

 #parte dn-up

     reH[i+1,(j+1)+nbasis,(k+1)] = tshs[j,k+i*nbasis][6]
     imH[i+1,(j+1)+nbasis,(k+1)] = tshs[j,k+i*nbasis][7]
     S[i+1,(j+1)+nbasis,(k+1)] = 0.0

 #parte dn-dn

     reH[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs[j,k+i*nbasis][1]
     imH[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs[j,k+i*nbasis][5]
     S[i+1,(j+1)+nbasis,(k+1)+nbasis] = tshs.S[j,k+i*nbasis]
    
 #escrevendo a localização dos atomos da base

  for i in range(0,ncell):
   for k in range(0,nbasis): 

    a[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[0]
    b[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[1]
    c[i+1,k+1] = tshs.geometry.o2sc(k+i*nbasis)[2]
	
    a[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[0]
    b[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[1]
    c[i+1,(k+1)+nbasis] = tshs.geometry.o2sc(k+i*nbasis)[2]
	

  #row index j runs fastest (Wannier90 _hr order), as hamiltonian_nort_input_read expects
  for i in range(1,ncell+1):
   for k in range(1,(2*nbasis)+1):
    for j in range(1,(2*nbasis)+1):
  	
 #   a = tshs.geometry.o2sc(k+i*nbasis)[0]
 #   b = tshs.geometry.o2sc(k+i*nbasis)[1]
 #   c = tshs.geometry.o2sc(k+i*nbasis)[2]
		
 #   d = tshs.H[j,k+i*nbasis]
 #   e = tshs.S[j,k+i*nbasis]
	
     print(ncases(a[i,k]),' ',(b[i,k]), ' ',ncases(c[i,k]), ' ',j,' ',k,' ',ncases(reH[i,j,k]),' ',ncases(imH[i,j,k]),' ',ncases(S[i,j,k]),file=f)


  f.close()
 else:
  write_tb_binary(tshs, sptype2, scs, fermi)

#os.system("rm run.out")	
####################################################################

if _args.orbitals:

 _suffix, _kind = {'unpolarized': ('NP', 'NP'), 'polarized': ('sp', 'SP'), 'non-colinear': ('nc', 'SOC'),
                   'spin-orbit': ('soc', 'SOC')}[sptype2]
 if any(o.R <= 0 or not hasattr(o, 'psi') for atom in tshs.geometry.atoms.atom for o in atom.orbitals):
  sys.exit('--orbitals needs the basis functions: run with the '
           '*.ion.nc or *.ion.xml files SIESTA wrote next to the fdf')
 write_orbitals("tb-%s_orb.npz" % _suffix, tshs.geometry.cell, _kind, "basis_set-" + _kind,
                [(xyz, max(o.R for o in atom.orbitals),
                  lambda v, atom=atom: np.array([psi(o, v) for o in atom.orbitals]), len(atom.orbitals))
                 for xyz, atom in zip(tshs.geometry.xyz, tshs.geometry.atoms)])

####################################################################

if formfactor:

 try:
  for atom in tshs.geometry.atoms.atom:
   for orbital in atom.orbitals:
    orbital.psi(np.zeros((1, 3)))
 except Exception:
  sys.exit('--formfactor needs the basis functions: run with the '
           '*.ion.nc or *.ion.xml files SIESTA wrote next to the fdf')
 ffgrid = Grid.with_spacing(fflat, ffspacing)
 ffgroups = []
 for ia, atom in enumerate(tshs.geometry.atoms):
  A = tshs.geometry.xyz[ia]
  rmax = max(orbital.R for orbital in atom.orbitals)
  lo, shape = ffgrid.box(A, rmax)
  pts = ffgrid.points(lo, shape).reshape(-1, 3) - A
  values = np.array([psi(orbital, pts) for orbital in atom.orbitals], dtype=np.float32)
  ffgroups.append(Group(tshs.geometry.a2o(ia, all=True), A, rmax, lo,
                            values.reshape((len(atom.orbitals),) + tuple(shape))))
 ffwriter = FFWriter(ffname, fflat, np.vstack([fftau]*ffnspin), ffR, np.vstack([ffQd, ffQe]),
                         len(ffQd), ffmesh, ffecut)
 compute(ffwriter, ffgrid, ffgroups, ffR, [(ffQd, 0), (ffQe, len(ffQd))],
             offsets=[s*tshs.no for s in range(ffnspin)])
 ffwriter.close()
 # F(R; Q = 0) is the overlap: against SIESTA's, on every lattice vector of the file
 ff = read_ff(ffname)
 iq0 = int(np.argmin(np.abs(ffQd).sum(axis=1)))
 Ssiesta = tshs.tocsr(tshs.S_idx).toarray().reshape(nbasis, -1, nbasis).transpose(1, 0, 2)
 sc = [tuple(int(v) for v in o) for o in tshs.geometry.lattice.sc_off]
 dS = 0.0
 for iR, R in enumerate(ffR):
  S = Ssiesta[sc.index(tuple(int(v) for v in R))] if tuple(int(v) for v in R) in sc else 0.0
  dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR, :nbasis, :nbasis]).T - S).max()))
 print("%s written (BSE_FF_FILE; grid %dx%dx%d per cell); max |F(R;0) - S(SIESTA)| = %.1e" % (
     ffname, *ffgrid.M, dS))

####################################################################	

if rmatrix:

 suffix, nspin = {'unpolarized': ('NP', 1), 'polarized': ('sp', 2),
                  'non-colinear': ('nc', 2), 'spin-orbit': ('soc', 2)}[sptype2]
 X, Sq = position_matrix(tshs.geometry)
 # the quadrature's overlap against SIESTA's, over the whole supercell
 Ssiesta = tshs.tocsr(tshs.S_idx).toarray().reshape(nbasis, -1, nbasis).transpose(1, 0, 2)
 dS = np.abs(Ssiesta - Sq).max()
 write_rmatrix("tb-%s_r.dat" % suffix, tshs.geometry, X, nspin, inputfdf)
 print("tb-%s_r.dat written (BSE_CENTER_FILE); max |S(quadrature) - S(SIESTA)| = %.1e" % (suffix, dS))

ff_only_finish()
