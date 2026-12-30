#!/usr/bin/env python3
"""OpenMX H(R) and S(R) -> WanTiBEXOS tight-binding file and basis file.

    python3 openmx2wtb.py SYSTEM.scfout [-o OUTDIR] [--name openmx] [--efermi EV] [--rmatrix]
                          [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100] [--ff-spacing 0.15]
                           [--pao-dir DIR] [--yes]]

Reads the .scfout that OpenMX (3.9, 4.0: scfout format 3) writes with
'HS.fileout on' and writes

  <name>-<TYPE>.dat   H(R) - E0 S(R) and S(R) in the non-orthogonal WanTiBEXOS
                      layout (as siesta2wtb.py --format text, DFT= S), eV and
                      Angstrom, Fermi level 0
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: the position matrix <m,0|r|n,R> of the
                      basis (Angstrom), in the layout of siesta2wtb.py --rmatrix
                      (Wannier90 seedname_r.dat; BSE_CENTER_FILE)
  <name>-<TYPE>_ff.bin with --formfactor: the form factors <m,0|exp(iQ.r)|n,R>
                      of the basis (BSE_FF_FILE), for the Q of the BSE mesh
                      --mesh and the G up to --ff-ecut eV

TYPE is NP (scf.SpinPolarization off), SP (on) or SOC (nc, with or without
scf.SpinOrbit.Coupling: 2n x 2n spinors, up block first).

The .scfout holds, for every atom and each of its neighbours (atom natn in the
cell atv_ijk[ncn]), the blocks <i,0|H|j,R> and <i,0|S|j,R> in Hartree; the
input file of the run is appended at its end, from which the species, their
basis (e.g. Mo7.0-s2p1d1) and the atom list come. Spin blocks (Band_DFT_NonCol.c):

  H_uu = Hks[0] + i iHks[0],  H_dd = Hks[1] + i iHks[1],
  H_ud = Hks[2] + i (Hks[3] + iHks[2]),  H_du(R) = H_ud(-R)^+

(iHks: spin-orbit and DFT+U, only for SpinP_switch = 3). S is spin diagonal.

Energy zero E0: the chemical potential of the run (ChemP of the .scfout), or
--efermi (eV). For an insulator OpenMX's ChemP at finite electronic
temperature lies inside the gap, as wtb.x needs.

Orbitals (Get_Orbitals.c): atom by atom; for each atom l = 0, 1, ...; for each
l its radial functions (the multiplicity of the basis string, s2 = two); for
each of them the real harmonics in OpenMX's order, all with the plain
Cartesian sign (no Condon-Shortley phase):
  p: px py pz;  d: d3z2-r2 dx2-y2 dxy dxz dyz;
  f: f5z3-3zr2 f5xz2-xr2 f5yz2-yr2 fz(x2-y2) fxyz fx(x2-3y2) fy(3x2-y2)
basis_set-* names them in the (l, m) convention of sisl (m = -l..l). The H is
left in OpenMX's order. g shells (l = 4) are not named: basis_set-* is not
written then. With orbital optimization (orbitalOpt.Method, basis strings
such as Mo7.0-s3>2p2>1) the H is in the contracted orbitals, named by the
contracted counts; if the orbital count of the basis strings differs from the
one of the .scfout, basis_set-* is not written either.

--rmatrix: X_ij(R) = <i,0| r |j,R>, absolute coordinates in the frame of
basis_set-*, spin diagonal. OpenMX computes it on its real-space grid with r
measured from the atom A of orbital i (OLPpo, Calc_OLPpo in SCF2File.c), so
X = OLPpo + tau_A S. Printed checks: X_ij(R) - X_ji(-R) = R S_ij(R) (r is not
translation invariant) and <i|r|i> = tau_i,
which hold only with that origin (their size is the accuracy of OpenMX's grid,
scf.energycutoff).

--formfactor: F_mn(R; Q) = <phi_m,0| exp(iQ.r) |phi_n,R>, as siesta2wtb.py
--formfactor (format and Q sets in the comment above FF_MAGIC). The orbitals
are rebuilt as OpenMX builds them (Get_Orbitals.c): the radial functions of the
.pao file of each species (the first ones of each l, by the basis string;
cubic spline in r, zero beyond radial.cutoff.pao) times the real harmonics AF.
The .pao files come from DATA.PATH of the input (relative to the .scfout),
else $OPENMX_DATA, or --pao-dir. F(R; 0) is the overlap, compared with
OpenMX's S(R) (computed by OpenMX in Fourier space, an independent check).
With orbital optimization OpenMX does not keep the contraction coefficients of
the .scfout's basis, only those of an orthonormalized combination of the same
contracted orbitals (<Species>_<atom>.pao of CntOrb.fileout on, 15 digits, else
<System.Name>.oopt, 5 digits; in the folder of the .scfout): the form factors
are computed with them and taken to the basis of the .scfout by the matrix T
fitted to OpenMX's overlap (S = T S' T^T; see the comment above
read_contraction). Its residual is printed.

Needs numpy (and scipy for --formfactor).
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
SCFOUT_VERSION = 3
MAX_LINE = 256                     # the input file is stored in lines of 256 chars

# OpenMX's real harmonics (Get_Orbitals.c, AF[l][M]) as (l, m) of sisl
OPENMX_LM = {0: [0], 1: [1, -1, 0], 2: [0, 2, -2, 1, -1], 3: [0, 1, -1, 2, -2, 3, -3]}
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}
SHELL_L = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4}


def orbital_name(l, m):
    """s, px, ..., the last column of basis_set-*"""
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


# ------------------------------------------------------------------ .scfout
class Reader:
    """sequential reads of a binary file of one endianness"""

    def __init__(self, raw, endian):
        self.raw, self.pos, self.e = raw, 0, endian

    def ints(self, n):
        v = np.frombuffer(self.raw, dtype=self.e + "i4", count=n, offset=self.pos)
        self.pos += 4 * n
        return v.astype(int)

    def doubles(self, n):
        v = np.frombuffer(self.raw, dtype=self.e + "f8", count=n, offset=self.pos)
        self.pos += 8 * n
        return v


def read_scfout(path):
    """the content of a .scfout (read_scfout.c of OpenMX 4.0, format 3), in
    Hartree and Bohr; the matrices as lists of blocks per (atom, neighbour)"""
    raw = Path(path).read_bytes()
    for e in "<>":
        head = np.frombuffer(raw, dtype=e + "i4", count=6)
        if head[0] > 0 and 0 <= head[1] < 4 * (SCFOUT_VERSION + 1):
            break
    else:
        raise SystemExit(f"{path}: not a .scfout file")
    f = Reader(raw, e)
    natom, sv, _, _, _, ncell = f.ints(6)
    spinp, version = sv % 4, sv // 4
    if version != SCFOUT_VERSION:
        raise SystemExit(f"{path}: .scfout format {version}; this script reads format {SCFOUT_VERSION} "
                         "(OpenMX 3.9 and 4.0)")
    if spinp == 2:
        raise SystemExit(f"{path}: SpinP_switch = 2 is not a spin type of OpenMX")
    order_max = int(f.ints(1)[0])
    f.doubles(4 * (ncell + 1))                                   # atv (Bohr)
    atv_ijk = f.ints(4 * (ncell + 1)).reshape(-1, 4)[:, 1:]
    tno = f.ints(natom)
    fnan = f.ints(natom)
    natn = [f.ints(n + 1) - 1 for n in fnan]                     # 0-based atoms
    ncn = [f.ints(n + 1) for n in fnan]
    tv = f.doubles(12).reshape(3, 4)[:, 1:]
    f.doubles(12)                                                # rtv
    xyz = f.doubles(4 * natom).reshape(natom, 4)[:, 1:]
    shapes = [(tno[a], tno[b]) for a in range(natom) for b in natn[a]]
    size = sum(p * q for p, q in shapes)

    def blocks():
        flat = f.doubles(size)
        out, k = [], 0
        for p, q in shapes:
            out.append(flat[k:k + p * q].reshape(p, q))
            k += p * q
        return out

    Hks = [blocks() for _ in range(spinp + 1)]
    iHks = [blocks() for _ in range(3)] if spinp == 3 else None
    OLP = blocks()
    # <i,0| (r - tau_A)^(order+1) |j,R>, tau_A the atom of i (Calc_OLPpo in SCF2File.c)
    OLPpo = [[blocks() for _ in range(order_max)] for _ in range(3)]
    OLPpo = [d[0] for d in OLPpo] if order_max > 0 else None
    for _ in range(3):                                           # OLPmo
        blocks()
    for _ in range(spinp + 1):                                   # DM
        blocks()
    for _ in range(2):                                           # iDM
        blocks()
    f.ints(1)                                                    # Solver
    d = f.doubles(10)
    nline = int(f.ints(1)[0]) if f.pos < len(raw) else 0
    text = []
    for _ in range(nline):
        s = raw[f.pos:f.pos + MAX_LINE]
        f.pos += MAX_LINE
        text.append(s.split(b"\0")[0].decode("latin-1").rstrip("\n"))
    pairs = [(a, b, tuple(int(x) for x in atv_ijk[c])) for a in range(natom)
             for b, c in zip(natn[a], ncn[a])]
    return dict(natom=natom, spinp=spinp, tno=tno, cell=tv, xyz=xyz, pairs=pairs, Hks=Hks,
                iHks=iHks, OLP=OLP, OLPpo=OLPpo, chemp=float(d[0]), etemp=float(d[1]), nelec=float(d[8]),
                input="\n".join(text), dir=str(Path(path).resolve().parent), stem=Path(path).stem)


def real_space(sc, e0):
    """{R: (H(R) - e0 S(R), S(R))} in eV on the full basis (2n x 2n spinors for
    SOC, up block first; block diagonal for SP), R integer, H_ij(R) = <i,0|H|j,R>"""
    tno, spinp = sc["tno"], sc["spinp"]
    first = np.concatenate([[0], np.cumsum(tno)])
    no = int(first[-1])
    ns = 1 if spinp == 0 else 2
    out = {}
    for k, (a, b, R) in enumerate(sc["pairs"]):
        if R not in out:
            out[R] = (np.zeros((ns * no, ns * no), complex), np.zeros((ns * no, ns * no)))
        H, S = out[R]
        ia, ib = slice(first[a], first[a + 1]), slice(first[b], first[b + 1])
        s = sc["OLP"][k]
        if spinp == 3:
            hk, ih = [h[k] for h in sc["Hks"]], [h[k] for h in sc["iHks"]]
            uu, dd = hk[0] + 1j * ih[0], hk[1] + 1j * ih[1]
            ud = hk[2] + 1j * (hk[3] + ih[2])
            blocks = ((0, 0, uu), (1, 1, dd), (0, 1, ud))
        else:
            blocks = [(sp, sp, sc["Hks"][sp][k]) for sp in range(ns)]
        for s1, s2, h in blocks:
            H[s1 * no + first[a]:s1 * no + first[a + 1], s2 * no + first[b]:s2 * no + first[b + 1]] += h
        for sp in range(ns):
            S[sp * no:(sp + 1) * no, sp * no:(sp + 1) * no][ia, ib] += s
    if spinp == 3:                                   # H_du(R) = H_ud(-R)^+
        for R, (H, _) in out.items():
            mR = tuple(-x for x in R)
            if mR not in out:
                raise SystemExit(f"the .scfout has R = {R} but not -R")
            H[no:, :no] = out[mR][0][:no, no:].conj().T
    for H, S in out.values():
        H -= e0 * S
        H *= HARTREE
    herm = max(np.abs(out[R][0] - out[tuple(-x for x in R)][0].conj().T).max() for R in out)
    if herm > 1e-6:                                  # OpenMX's own H is Hermitian to ~1e-8 eV
        print(f"WARNING: H(R) - H(-R)^+ up to {herm:.1e} eV", file=sys.stderr)
    return dict(sorted(out.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0])))


def position_matrix(sc):
    """{R: X (no, no, 3)} in Angstrom, X_ij(R) = <i,0| r |j,R> in absolute coordinates (the frame
    of basis_set-*): the OLPpo of the .scfout, r measured from the atom A of i, plus tau_A S_ij(R)"""
    if sc["OLPpo"] is None:
        raise SystemExit("the .scfout has no position matrix (order_max = 0)")
    tno = sc["tno"]
    first = np.concatenate([[0], np.cumsum(tno)])
    no = int(first[-1])
    out = {}
    for k, (a, b, R) in enumerate(sc["pairs"]):
        X = out.setdefault(R, np.zeros((no, no, 3)))
        for d in range(3):
            X[first[a]:first[a + 1], first[b]:first[b + 1], d] += (
                sc["OLPpo"][d][k] + sc["xyz"][a][d] * sc["OLP"][k])
    for X in out.values():
        X *= BOHR
    return out


def check_position_matrix(X, sc):
    """the largest |X_ij(R) - X_ji(-R) - R S_ij(R)| and |X_ii(0) - tau_i S_ii(0)| (A). r is not
    translation invariant: <j,0|r|i,-R> = <i,0|r - R|j,R>. Both vanish only with the right
    origin (the atom of i in OpenMX's OLPpo); their size is the accuracy of OpenMX's grid"""
    tno = sc["tno"]
    first = np.concatenate([[0], np.cumsum(tno)])
    no = int(first[-1])
    S = {}
    for k, (a, b, R) in enumerate(sc["pairs"]):
        S.setdefault(R, np.zeros((no, no)))[first[a]:first[a + 1], first[b]:first[b + 1]] = sc["OLP"][k]
    cell = sc["cell"] * BOHR
    trans = max(np.abs(Xr - X[tuple(-x for x in R)].transpose(1, 0, 2)
                       - S[R][:, :, None] * (np.array(R) @ cell)).max() for R, Xr in X.items())
    tau = np.repeat(sc["xyz"] * BOHR, tno, axis=0)
    diag = np.abs(np.einsum("iid->id", X[(0, 0, 0)]) - tau * np.diag(S[(0, 0, 0)])[:, None]).max()
    return trans, diag


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix): integer R, then m n Re(x) Im(x)
    Re(y) Im(y) Re(z) Im(z), m (home-cell orbital) fastest; r is spin diagonal (same X in
    both spin blocks, up-down blocks zero)"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"openmx2wtb.py: <m,0|r|n,R> (Angstrom) of the OpenMX basis of {source}\n")
        f.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s else zero
                            f.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s * no + n_ + 1)
                                    + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


# ------------------------------------------------------------------ form factors
# --formfactor: form factors of the OpenMX basis, copied verbatim from the
# confined-orbital part of wtb_formfactor.py (as in siesta2wtb.py and
# yaehmop2wtb.py; if the algorithm changes there, change it here too)
#
#   F_mn(R; Q) = <m,0| exp(iQ.r) |n,R> = int phi_m(r)^* exp(iQ.r) phi_n(r - R) d^3r,
#
# r measured from the origin of the lattice (the frame of basis_set-*), so that
# the Bloch states have the exact pair densities
# <c k|exp(iQ.r)|c' k'> = sum_mn c_m(k)^* c'_n(k') sum_R exp(ik'.R) F_mn(R; Q),
# Q = k - k' + G (F_mn(R; 0) is the overlap S_mn(R)). Two sets of Q: the direct
# term, every vector of the BSE mesh (--mesh) as its shortest images q - G (as
# bse_q_images of WanTiBEXOS), and the exchange term, the G != 0 with
# hbar^2 G^2/2m <= --ff-ecut. Sums over a real-space grid aligned with the
# lattice vectors (--ff-spacing), over the intersection of the spheres of the
# two atoms (the radial functions of the .pao files vanish beyond
# radial.cutoff.pao).
#
# File <name>-<TYPE>_ff.bin, little-endian stream (Fortran access='stream'):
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


def read_pao(path):
    """(r in bohr, {l: radial functions (mul, nr)}, cutoff in bohr) of an OpenMX .pao file:
    the blocks <pseudo.atomic.orbitals.L=l, columns ln r, r, R_l,0(r), R_l,1(r), ..."""
    text = Path(path).read_text()
    rad, r = {}, None
    for m in re.finditer(r"<pseudo\.atomic\.orbitals\.L=(\d+)\s*\n(.*?)pseudo\.atomic\.orbitals\.L=\1>",
                         text, re.S):
        d = np.array([l.split() for l in m.group(2).strip().splitlines()], float)
        r = d[:, 1]
        rad[int(m.group(1))] = d[:, 2:].T
    if not rad:
        raise SystemExit(f"{path}: no pseudo.atomic.orbitals blocks")
    c = re.search(r"^\s*radial\.cutoff\.pao\s+(\S+)", text, re.M)
    nz = max(np.nonzero(np.abs(f).max(axis=0) > 0)[0][-1] for f in rad.values())
    rc = float(c.group(1)) if c else float(r[min(nz + 1, len(r) - 1)])
    return r, rad, rc


def ylm_openmx(l, u):
    """OpenMX's real harmonics AF[l][M] (Get_Orbitals.c) at the unit vectors u (n, 3): (2l+1, n)"""
    x, y, z = u[:, 0], u[:, 1], u[:, 2]
    if l == 0:
        return np.full((1, len(x)), 0.282094791773878)
    if l == 1:
        return 0.48860251190292 * np.array([x, y, z])
    if l == 2:
        return np.array([0.94617469575756 * z * z - 0.31539156525252, 0.54627421529604 * (x * x - y * y),
                         1.09254843059208 * x * y, 1.09254843059208 * x * z, 1.09254843059208 * y * z])
    if l == 3:
        return np.array([0.373176332590116 * (5 * z ** 3 - 3 * z), 0.457045799464466 * x * (5 * z * z - 1),
                         0.457045799464466 * y * (5 * z * z - 1), 1.44530572132028 * z * (x * x - y * y),
                         2.89061144264055 * x * y * z, 0.590043589926644 * x * (x * x - 3 * y * y),
                         0.590043589926644 * y * (3 * x * x - y * y)])
    raise SystemExit(f"--formfactor: l = {l} shells are not supported")


def parse_basis(basis):
    """[(l, primitive count, contracted count)] of a basis string: Mo7.0-s2p1d1, or with orbital
    optimization Mo7.0-s3>2p2>1 (primitive>contracted, SpeciesString2int in Input_std.c); None
    when not understood"""
    m = re.search(r"-((?:[spdfg]\d+(?:>\d+)?)+)$", basis)
    if not m:
        return None
    return [(SHELL_L[c], int(n), int(k) if k else int(n))
            for c, n, k in re.findall(r"([spdfg])(\d+)(?:>(\d+))?", m.group(1))]


class Species:
    """the basis orbitals of one atom (Angstrom units): radial functions of its .pao (the first
    ones of each l, as OpenMX takes them; with orbital optimization the contractions
    sum_p C[l][k, p] R_l,p) times OpenMX's real harmonics"""

    def __init__(self, pao, shells, coef=None):
        from scipy.interpolate import CubicSpline
        r, rad, rc = read_pao(pao)
        self.rc = rc * BOHR
        self.r0 = r[0] * BOHR
        self.parts = []                                   # (l, spline of R_l(r) in A^-3/2)
        self.shells = []                                  # (l, number of radial functions)
        for l, nprim, ncnt in sorted(shells):
            if l not in rad or nprim > len(rad[l]):
                raise SystemExit(f"{pao}: no {nprim} radial functions for l = {l}")
            funcs = rad[l][:ncnt] if coef is None else coef[l] @ rad[l][:nprim]
            for f in funcs:
                self.parts.append((l, CubicSpline(r * BOHR, f * BOHR ** -1.5)))
            self.shells.append((l, len(funcs)))
        self.norb = sum(2 * l + 1 for l, _ in self.parts)

    def values(self, v):
        """the orbitals at the points v (n, 3) relative to the atom: (norb, n)"""
        d = np.linalg.norm(v, axis=1)
        u = v / np.maximum(d, 1e-12)[:, None]
        rr = np.clip(d, self.r0, None)
        out = []
        for l, sp in self.parts:
            R = np.where(d <= self.rc, sp(rr), 0.0)
            if l > 0:
                R = np.where(d < self.r0, 0.0, R)        # RadialF: below the first point, 0 for l > 0
            out.append(R[None, :] * ylm_openmx(l, u))
        return np.concatenate(out)


# Orbital optimization (orbitalOpt.Method): the H of the .scfout is in the contracted orbitals
# phi_k = sum_p C[k, p] chi_p (Contract_Hamiltonian.c, chi_p the p-th radial function of the same
# l and m), but OpenMX deletes the files with C (<name>.ccs<atom>, Merge_LogFile.c). What it keeps
# (out_OrbOpt in OutData.c, after the .scfout's H was built) are coefficients C' of the same
# orbitals after a Gauss-Jordan elimination and a Gram-Schmidt orthonormalization within each
# (atom, l): the same subspace, C = T C' with an unknown T (ncnt x ncnt per atom and l, the same
# for every m, as the contraction is restricted). C' comes from the <Contraction.coefficients
# block of the <Species>_<atom>.pao files of CntOrb.fileout (15 digits), else from <name>.oopt
# (5 digits). T is fitted to OpenMX's overlap: S(R) = T S'(R) T^T, S' the overlap of the C'
# orbitals (F(R; 0) on the grid). The on-site block fixes T = S_on^1/2 Q M^-1/2 (M the on-site
# overlap of the C' orbitals) up to an orthogonal Q per (atom, l), and the overlaps with the
# neighbours fix Q (alternating orthogonal Procrustes, several starts).
def read_contraction(sc, ia, label, shells):
    """C'[l] (ncnt, nprim) of atom ia (0-based) and the file it was read from: <label>_<atom>.pao
    (15 digits) if it agrees with <System.Name>.oopt (5 digits; the .pao files of CntOrb.fileout
    do not carry System.Name, so another run in the same folder overwrites them), else the .oopt"""
    pao = Path(sc["dir"]) / f"{label}_{ia + 1}.pao"
    oopt = Path(sc["dir"]) / f"{sc['stem']}.oopt"

    def table(rows, src):
        try:
            return {l: np.array([[rows[(l, k)].get(p, 0.0) for p in range(n)] for k in range(c)])
                    for l, n, c in shells}
        except KeyError:
            raise SystemExit(f"--formfactor: {src.name}: no coefficients for every shell of atom {ia + 1}")

    from_oopt = from_pao = None
    if oopt.is_file():
        rows = {}
        for at, l, k, mm, vals in re.findall(r"Atom=\s*(\d+)\s+L=\s*(\d+)\s+Mul=\s*(\d+)\s+M=\s*(\d+)\s+(.*)",
                                              oopt.read_text()):
            if int(at) == ia + 1 and int(mm) == 0:
                rows[(int(l), int(k))] = dict(enumerate(float(x) for x in vals.split()))
        from_oopt = table(rows, oopt)
    if pao.is_file():
        blk = re.search(r"<Contraction\.coefficients(.*?)Contraction\.coefficients>", pao.read_text(), re.S)
        if blk:
            rows = {}
            for l, k, p, c in re.findall(r"Atom=\s*\d+\s+L=\s*(\d+)\s+Mul=\s*(\d+)\s+p=\s*(\d+)\s+(\S+)",
                                         blk.group(1)):
                rows.setdefault((int(l), int(k)), {})[int(p)] = float(c)
            from_pao = table(rows, pao)
    if from_pao is not None and from_oopt is not None:
        diff = max(np.abs(from_pao[l] - from_oopt[l]).max() for l in from_pao)
        if diff < 1e-4:
            return from_pao, pao
        print(f"WARNING: {pao.name} does not match {oopt.name} (coefficients differ by {diff:.1e}: "
              f"from another run?); using {oopt.name} (5 digits)", file=sys.stderr)
        return from_oopt, oopt
    if from_pao is not None:
        return from_pao, pao
    if from_oopt is not None:
        return from_oopt, oopt
    raise SystemExit(f"--formfactor: run with orbital optimization, but neither {oopt.name} nor {pao.name} "
                     f"(CntOrb.fileout on) is in {sc['dir']}: the contraction coefficients are needed")


def species_basis(sc, pao_dir):
    """the Species of each atom, from the input file in the .scfout and the .pao files in
    pao_dir (default: DATA.PATH of the input + /PAO, relative to the .scfout, else
    $OPENMX_DATA/PAO); with orbital optimization also the contraction coefficients C' of each
    atom. Returns (sites, pao_dir, the files the coefficients came from)"""
    import os
    text = sc["input"]
    spec = re.search(r"<\s*Definition\.of\.Atomic\.Species(.*?)Definition\.of\.Atomic\.Species\s*>", text, re.S | re.I)
    atoms = re.search(r"<\s*Atoms\.SpeciesAndCoordinates\b(.*?)Atoms\.SpeciesAndCoordinates\s*>", text, re.S | re.I)
    if not spec or not atoms:
        raise SystemExit("--formfactor: no species or atoms block in the input file of the .scfout")
    if pao_dir is None:
        m = re.search(r"^\s*DATA\.PATH\s+(\S+)", text, re.M | re.I)
        cands = [Path(sc["dir"]) / (m.group(1) if m else "../DFT_DATA19") / "PAO"]
        if os.environ.get("OPENMX_DATA"):
            cands.append(Path(os.environ["OPENMX_DATA"]) / "PAO")
        pao_dir = next((c for c in cands if c.is_dir()), None)
        if pao_dir is None:
            raise SystemExit("--formfactor: PAO folder not found (" + ", ".join(map(str, cands))
                             + "); give --pao-dir")
    species = {}
    for l in spec.group(1).splitlines():
        p = l.split("#")[0].split()
        if len(p) < 2:
            continue
        shells = parse_basis(p[1])
        if not shells:
            raise SystemExit(f"--formfactor: basis '{p[1]}' not understood")
        species[p[0]] = (Path(pao_dir) / (p[1].split("-")[0] + ".pao"), shells)
    contracted = ">" in spec.group(1)
    sites, srcs = [], set()
    for ia, l in enumerate(l for l in atoms.group(1).splitlines() if l.split("#")[0].strip()):
        lab = l.split()[1]
        pao, shells = species[lab]
        coef, src = read_contraction(sc, ia, lab, shells) if contracted else (None, None)
        if src is not None:
            srcs.add(src.name)
        site = Species(pao, shells, coef)
        if site.norb != sc["tno"][ia]:
            raise SystemExit(f"--formfactor: atom {ia + 1} ({lab}) has {site.norb} orbitals in its "
                             f"basis, {sc['tno'][ia]} in the .scfout")
        sites.append(site)
    return sites, pao_dir, sorted(srcs)


def contraction_gauge(sites, Sref, Sp, nstart=24, seed=1):
    """T (no x no, block diagonal per atom and l) with Sref(R) = T Sp(R) T^T for the R stacked in
    Sref, Sp (nR, no, no), Sref[0] and Sp[0] at R = 0; see the comment above read_contraction.
    Returns T and max |Sref - T Sp T^T|"""
    no = Sref.shape[1]
    blocks, i0 = [], 0
    for site in sites:
        for l, n in site.shells:
            nm = 2 * l + 1
            blocks.append(i0 + np.arange(n * nm).reshape(n, nm))      # index of (k, m)
            i0 += n * nm

    def msqrt(A, power):
        w, v = np.linalg.eigh(0.5 * (A + A.T))
        return (v * w ** power) @ v.T

    def full(mats):
        X = np.zeros((no, no))
        for idx, A in zip(blocks, mats):
            for m in range(idx.shape[1]):
                X[np.ix_(idx[:, m], idx[:, m])] = A
        return X

    onsite = lambda S, idx: np.mean([S[0][np.ix_(idx[:, m], idx[:, m])] for m in range(idx.shape[1])], axis=0)
    U = [msqrt(onsite(Sref, idx), 0.5) for idx in blocks]
    V = [msqrt(onsite(Sp, idx), -0.5) for idx in blocks]
    Ui, Vf = np.linalg.inv(full(U)), full(V)
    Sh = np.einsum("ij,rjk,lk->ril", Ui, Sref, Ui)                   # = Q Sc Q^T
    Sc = np.einsum("ij,rjk,lk->ril", Vf, Sp, Vf)
    rng = np.random.default_rng(seed)
    best = None
    for start in range(nstart):
        Q = [np.eye(len(idx)) if start == 0 else np.linalg.qr(rng.normal(size=(len(idx),) * 2))[0]
             for idx in blocks]
        Y = Sc @ full(Q).T                                            # Sc Q^T
        for sweep in range(200):
            change = 0.0
            for b, idx in enumerate(blocks):
                rows = Sh[:, idx, :]                                  # (nR, n, nm, no)
                K = np.einsum("rkmj,rlmj->kl", rows, Y[:, idx, :])
                # no information from the block with itself at R = 0
                K -= np.einsum("kmj,lmj->kl", rows[0][:, :, idx.ravel()], Y[0][idx][:, :, idx.ravel()])
                W, _, Zt = np.linalg.svd(K)
                new = W @ Zt
                change = max(change, np.abs(new - Q[b]).max())
                for m in range(idx.shape[1]):                         # columns of Y in the block
                    Y[:, :, idx[:, m]] = Sc[:, :, idx[:, m]] @ new.T
                Q[b] = new
            if change < 1e-10:
                break
        T = full([u @ q @ v for u, q, v in zip(U, Q, V)])
        res = np.abs(Sref - np.einsum("ij,rjk,lk->ril", T, Sp, T)).max()
        if best is None or res < best[1]:
            best = (T, res)
        if res < 1e-6:
            break
    return best


def formfactor_file(path, sc, sites, cells, kind, mesh, ecut, spacing, yes, contracted=False):
    """Writes <name>-<TYPE>_ff.bin (see the comment above FF_MAGIC), the same F on both spin
    blocks for SP and SOC; with orbital optimization (contracted) F is computed with the C'
    orbitals and then taken to the basis of the .scfout, F -> T F T^T (contraction_gauge).
    Returns the grid and the largest |F(R; 0) - S(OpenMX)| over the R of both."""
    nspin = 1 if kind == "NP" else 2
    tno = sc["tno"]
    first = np.concatenate([[0], np.cumsum(tno)])
    no = int(first[-1])
    cell = sc["cell"] * BOHR
    xyz = sc["xyz"] * BOHR
    tau = np.repeat(xyz, tno, axis=0)
    rad = np.repeat([s.rc for s in sites], tno)
    R = lattice_vectors(cell, tau, rad)
    Qd, Qe = direct_q(cell, mesh), exchange_g(cell, ecut)
    confirm_size(path, nspin * no, len(R), len(Qd) + len(Qe), yes, len(Qd), len(Qe))
    grid = Grid.with_spacing(cell, spacing)
    groups = []
    for ia, (A, site) in enumerate(zip(xyz, sites)):
        lo, shape = grid.box(A, site.rc)
        pts = grid.points(lo, shape).reshape(-1, 3) - A
        vals = site.values(pts).astype(np.float32).reshape((site.norb,) + tuple(shape))
        groups.append(Group(range(first[ia], first[ia + 1]), A, site.rc, lo, vals))
    writer = FFWriter(path, cell, np.vstack([tau] * nspin), R, np.vstack([Qd, Qe]), len(Qd), mesh, ecut)
    compute(writer, grid, groups, R, [(Qd, 0), (Qe, len(Qd))], offsets=[s * no for s in range(nspin)])
    writer.close()
    if contracted:
        ff = read_ff(path)
        iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
        both = [iR for iR, Rv in enumerate(R) if tuple(int(x) for x in Rv) in cells]
        both.sort(key=lambda i: np.abs(R[i]).sum())                  # R = 0 first
        if np.abs(R[both[0]]).sum() != 0:
            raise SystemExit("--formfactor: R = 0 missing")
        Sref = np.array([cells[tuple(int(x) for x in R[i])][1][:no, :no].real for i in both])
        Sp = np.array([np.asarray(ff["F"][iq0, i]).T.real[:no, :no] for i in both])
        del ff
        T, res = contraction_gauge(sites, Sref, Sp.astype(float))
        print(f"orbital optimization: contraction fitted to the overlap of the .scfout, "
              f"max |S - T S' T^T| = {res:.1e}", flush=True)
        if res > 1e-3:
            print("WARNING: the contracted orbitals could not be matched to the basis of the .scfout "
                  f"(max |S - T S' T^T| = {res:.1e}): the form factors are not reliable", file=sys.stderr)
        sc["contraction"] = T
        Tn = np.kron(np.eye(nspin), T).astype(np.complex64)
        F = np.memmap(path, dtype="<c8", mode="r+", offset=writer.offset, shape=writer.shape)
        for iq in range(F.shape[0]):                # F[q, R] holds F(m, n) as [n, m]: also T F T^T
            F[iq] = np.einsum("ij,rjk,lk->ril", Tn, np.asarray(F[iq]), Tn)
        F.flush()
        del F
    # F(R; Q = 0) is the overlap: against OpenMX's S(R) on the R of both
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        c = cells.get(tuple(int(x) for x in Rv))
        if c is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T - c[1]).max()))
    return grid, dS


# ------------------------------------------------------------------ input file
def basis_labels(sc):
    """[(species, xyz in A, l, m)] per orbital from the input file in the .scfout,
    or (None, why) when they cannot be named"""
    text = sc["input"]
    if not text:
        return None, "no input file in the .scfout"

    def block(name):
        m = re.search(r"<\s*" + re.escape(name) + r"\b(.*?)" + re.escape(name) + r"\s*>", text, re.S | re.I)
        if not m:
            return None
        return [l.split("#")[0].split() for l in m.group(1).splitlines() if l.split("#")[0].strip()]

    spec = block("Definition.of.Atomic.Species")
    atoms = block("Atoms.SpeciesAndCoordinates")
    if not spec or not atoms:
        return None, "no species or atoms block in the input file"
    shells = {}
    for p in spec:
        lab, basis = p[0], p[1]
        sh = parse_basis(basis)                      # with orbital optimization: the contracted count
        if not sh:
            return None, f"basis '{basis}' of species {lab} not understood"
        shells[lab] = [(l, k) for l, _, k in sh]
    if len(atoms) != sc["natom"]:
        return None, f"{len(atoms)} atoms in the input file, {sc['natom']} in the .scfout"
    labels = []
    for ia, p in enumerate(atoms):
        lab = p[1]
        if lab not in shells:
            return None, f"species {lab} of atom {ia + 1} not defined"
        orbs = []
        for l, mul in sorted(shells[lab]):
            if l not in OPENMX_LM:
                return None, f"species {lab} has an l = {l} shell (not named)"
            orbs += [(l, m) for _ in range(mul) for m in OPENMX_LM[l]]
        if len(orbs) != sc["tno"][ia]:
            return None, (f"atom {ia + 1} ({lab}): {len(orbs)} orbitals in the basis string, "
                          f"{sc['tno'][ia]} in the .scfout")
        pos = sc["xyz"][ia] * BOHR
        labels += [(lab, pos, l, m) for l, m in orbs]
    return labels, ""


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
                    f.write(f"{pre}{i + 1}   {j + 1}   {H[i, j].real:.12e}   {H[i, j].imag:.12e}   "
                            f"{S[i, j]:.12e}\n")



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
            for lab, p, l, m in labels:
                b += 1
                f.write(f"{b}   {lab}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {m}   {spin}   "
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
    ap.add_argument("scfout", help="the .scfout of the run (HS.fileout on)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="openmx", help="prefix of the TB file [openmx]")
    ap.add_argument("--efermi", type=float, default=None,
                    help="energy zero in eV [the chemical potential of the run]")
    ap.add_argument("--rmatrix", action="store_true",
                    help="also write <name>-<TYPE>_r.dat, the position matrix of the basis (BSE_CENTER_FILE)")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0,
                    help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=0.15,
                    help="--formfactor: real-space grid spacing, A [0.15]")
    ap.add_argument("--pao-dir", default=None,
                    help="--formfactor: folder of the .pao files [DATA.PATH of the input + /PAO, "
                         "else $OPENMX_DATA/PAO]")
    ap.add_argument("--yes", action="store_true",
                    help="--formfactor: write the file even when it exceeds 1 GB")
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
        ap.error("--formfactor needs --mesh NGX NGY NGZ, the k-point mesh of the BSE")

    sc = read_scfout(a.scfout)
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    kind = {0: "NP", 1: "SP", 3: "SOC"}[sc["spinp"]]
    no = int(sc["tno"].sum())
    e0 = sc["chemp"] if a.efermi is None else a.efermi / HARTREE
    why = "chemical potential of the run" if a.efermi is None else "--efermi"
    cell = sc["cell"] * BOHR
    cells = real_space(sc, e0)
    print(f"{a.scfout}: {kind}, {sc['natom']} atoms, {no} orbitals{' x 2 spins' if kind != 'NP' else ''}, "
          f"{len(cells)} R vectors; E0 = {e0 * HARTREE:.6f} eV ({why}); file holds H - E0 S")
    tb = outdir / f"{a.name}-{kind}.dat"
    tb, _layout = write_tb_file(tb, kind, cell, cells, a.format)
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout})")
    labels, why = basis_labels(sc)
    bfile = outdir / f"basis_set-{kind}"
    if labels is None:
        print(f"WARNING: {bfile} not written: {why}", file=sys.stderr)
    else:
        write_basis(bfile, labels, (0,) if kind == "NP" else (1, -1))
        print(f"written: {bfile}")
    if a.rmatrix:
        X = position_matrix(sc)
        X = {R: X[R] for R in cells}                 # the R of the TB file, in its order
        trans, diag = check_position_matrix(X, sc)
        rfile = outdir / f"{a.name}-{kind}_r.dat"
        write_rmatrix(rfile, X, 1 if kind == "NP" else 2, Path(a.scfout).name)
        print(f"written: {rfile} (BSE_CENTER_FILE); max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {trans:.1e} A, "
              f"max |<i|r|i> - tau_i| = {diag:.1e} A")
    if a.formfactor or a.orbitals:
        sites, pao_dir, csrc = species_basis(sc, a.pao_dir)
        if csrc:
            print(f"orbital optimization: contraction coefficients from {', '.join(csrc)}")
    if a.formfactor:
        ffile = outdir / f"{a.name}-{kind}_ff.bin"
        grid, dS = formfactor_file(ffile, sc, sites, cells, kind, a.mesh, a.ff_ecut, a.ff_spacing, a.yes,
                                   contracted=bool(csrc))
        print(f"written: {ffile} (BSE_FF_FILE; grid {grid.M[0]}x{grid.M[1]}x{grid.M[2]} per cell); "
              f"radial functions from {pao_dir}; max |F(R;0) - S(OpenMX)| = {dS:.1e}")
    if a.orbitals:
        if csrc and "contraction" not in sc:
            raise SystemExit("--orbitals: with orbital optimization the contraction is fitted by --formfactor: give both")
        T = sc.get("contraction", np.eye(no))
        first = np.concatenate([[0], np.cumsum(sc["tno"])])
        blocks = [T[i:j, i:j] for i, j in zip(first[:-1], first[1:])]
        write_orbitals(outdir / f"{a.name}-{kind}_orb.npz", cell, kind, bfile,
                       [(p, s.rc, s.values if not csrc else lambda v, s=s, b=b: b @ s.values(v), s.norb)
                        for p, s, b in zip(sc["xyz"] * BOHR, sites, blocks)])


if __name__ == "__main__":
    main()
    ff_only_finish()
