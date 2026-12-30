#!/usr/bin/env python3
"""ABACUS H(R) and S(R) (LCAO, numerical atomic orbitals) -> WanTiBEXOS tight-binding file and basis file.

    python3 abacus2wtb.py RUNDIR [--suffix SUFFIX] [-o OUTDIR] [--name abacus] [--efermi EV] [--rmatrix]
                          [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100] [--ff-spacing 0.15] [--yes]]

RUNDIR is the folder of an ABACUS LCAO run with k-points (not gamma_only) made with

    out_mat_hs2  1 12        (H(R), S(R); 12 digits)
    out_mat_r    1           (with --rmatrix: r(R))

(ABACUS 3.x file names: OUT.<suffix>/data-HR-sparse_SPIN<s>.csr, data-SR-sparse_SPIN0.csr,
data-rR-sparse.csr). Writes

  <name>-<TYPE>.dat   H(R) - E_F S(R) and S(R) in the non-orthogonal WanTiBEXOS layout
                      (as siesta2wtb.py --format text, DFT= S), eV and Angstrom, Fermi level 0
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: <m,0|r|n,R> (Angstrom), the layout of siesta2wtb.py
                      --rmatrix (BSE_CENTER_FILE)
  <name>-<TYPE>_ff.bin with --formfactor: the form factors <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE),
                      from the radial functions of the .orb files (as openmx2wtb.py); F(R;0)
                      is compared with ABACUS's S

TYPE is NP (nspin 1), SP (nspin 2: up block, then down block) or SOC (nspin 4, noncollinear
or lspinorb: 2n x 2n spinors; ABACUS interleaves the spin of each orbital, the file has the up
block first).

Files: a header (STEP, matrix dimension, number of R), then per R a line 'Rx Ry Rz nnz' and,
when nnz > 0, three lines in CSR (values, column indices, row pointers); complex values (nspin 4)
as (re,im). H in Rydberg, S dimensionless, r in bohr. H_ij(R) = <i,0|H|j,R>, R in units of the
lattice vectors, for the atoms at the positions of STRU.

The geometry (lattice, atoms, species, orbital files) is read from RUNDIR/STRU; the shells of
each species from the header of its .orb file (Lmax, number of zeta per l); E_F from
OUT.<suffix>/running_scf.log (EFERMI) or --efermi.

Orbitals (ABACUS): atom by atom (species blocks in the order of STRU), for each atom l = 0, 1,
...; for each l its zeta; for each zeta m in the order 0, 1, -1, 2, -2, ... and ABACUS's real
harmonics differ from the usual ones (those of sisl) by (-1)^m. The script flips the sign of
the odd-m orbitals in H, S and r, so that the orbitals of the file are the usual real harmonics
and basis_set-* names them exactly (s, pz, px, py, dz2, dxz, dyz, dx2-y2, dxy, ...); the order
is left as in ABACUS.

Needs numpy (and scipy for --formfactor).
"""
import argparse
import re
import sys
from pathlib import Path

import struct
import os
import numpy as np

RYDBERG = 13.605693122994          # eV
BOHR = 0.529177210903              # Angstrom

ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    """s, px, ..., the last column of basis_set-*"""
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


def abacus_m(l):
    """ABACUS's order of m in a shell: 0, 1, -1, 2, -2, ..."""
    return [0] + [s * m for m in range(1, l + 1) for s in (1, -1)]


# ------------------------------------------------------------------ STRU and .orb
def read_stru(path):
    """lattice (A, rows), species [(label, upf)], orbital files, atoms [(label, xyz A)]"""
    lines = [l.split("#")[0].split("//")[0].strip() for l in Path(path).read_text().splitlines()]
    lines = [l for l in lines if l]
    sec = {}
    cur = None
    for l in lines:
        if re.fullmatch(r"[A-Z_]+", l.split()[0]) and len(l.split()) == 1:
            cur = l.split()[0]
            sec[cur] = []
        elif cur:
            sec[cur].append(l)
    species = [(p.split()[0], p.split()[2] if len(p.split()) > 2 else None) for p in sec["ATOMIC_SPECIES"]]
    orbs = [p.split()[0] for p in sec.get("NUMERICAL_ORBITAL", [])]
    a0 = float(sec["LATTICE_CONSTANT"][0].split()[0]) * BOHR              # bohr -> A
    if "LATTICE_VECTORS" not in sec:
        raise SystemExit(f"{path}: no LATTICE_VECTORS (latname is not supported)")
    lat = np.array([[float(x) for x in l.split()[:3]] for l in sec["LATTICE_VECTORS"][:3]]) * a0
    pos = sec["ATOMIC_POSITIONS"]
    mode = pos[0].split()[0].lower()
    atoms, i = [], 1
    labels = [s for s, _ in species]
    while i < len(pos):
        lab = pos[i].split()[0]
        if lab not in labels:
            raise SystemExit(f"{path}: atom block '{lab}' not in ATOMIC_SPECIES")
        n = int(pos[i + 2].split()[0])
        for k in range(n):
            v = np.array([float(x) for x in pos[i + 3 + k].split()[:3]])
            if mode == "direct":
                xyz = v @ lat
            elif mode == "cartesian":
                xyz = v * a0
            elif mode == "cartesian_angstrom":
                xyz = v
            elif mode == "cartesian_au":
                xyz = v * BOHR
            else:
                raise SystemExit(f"{path}: ATOMIC_POSITIONS {pos[0]} not supported")
            atoms.append((lab, xyz))
        i += 3 + n
    return dict(lattice=lat, species=species, orbitals=orbs, atoms=atoms)


def orb_shells(path):
    """number of zeta of each l (from the header of an ABACUS .orb file)"""
    text = Path(path).read_text(errors="replace")
    lmax = int(re.search(r"Lmax\s+(\d+)", text).group(1))
    out = []
    for l, name in zip(range(lmax + 1), "SPDFGH"):
        m = re.search(r"Number of %sorbital-->\s+(\d+)" % name, text)
        out.append(int(m.group(1)) if m else 0)
    return out


def basis_labels(stru, rundir, orbital_dir):
    """[(label, xyz A, l, m, sign)] per orbital in ABACUS's order; sign = (-1)^m flips ABACUS's
    harmonics to the usual ones"""
    shells = {}
    for (lab, _), f in zip(stru["species"], stru["orbitals"]):
        p = Path(orbital_dir) / f if orbital_dir else Path(rundir) / f
        if not p.is_file():
            raise SystemExit(f"orbital file {p} not found (orbital_dir of INPUT)")
        shells[lab] = orb_shells(p)
    out = []
    for lab, xyz in stru["atoms"]:
        for l, nz in enumerate(shells[lab]):
            for _ in range(nz):
                out += [(lab, xyz, l, m, -1 if m % 2 else 1) for m in abacus_m(l)]
    return out


def input_keys(path):
    kw = {}
    if Path(path).is_file():
        for l in Path(path).read_text().splitlines():
            p = l.split("#")[0].split()
            if len(p) >= 2:
                kw[p[0].lower()] = p[1:]
    return kw


# ------------------------------------------------------------------ CSR files
def _value(tok, cplx):
    if cplx:
        re_, im = tok.strip("()").split(",")
        return complex(float(re_), float(im))
    return float(tok)


def read_csr_file(path, n, cplx, ncomp=1):
    """{R: [dense (n, n)] * ncomp} of an ABACUS sparse file; ncomp = 3 for r(R) (x, y, z)"""
    toks = Path(path).read_text().split("\n")
    i = 0
    while not re.match(r"\s*-?\d+\s+-?\d+\s+-?\d+", toks[i]) or "Matrix" in toks[i]:
        i += 1
    out = {}
    dt = complex if cplx else float
    while i < len(toks):
        p = toks[i].split()
        if len(p) < 3:
            i += 1
            continue
        R = tuple(int(x) for x in p[:3])
        i += 1
        mats = []
        for c in range(ncomp):
            if ncomp == 1:
                nnz = int(p[3])
            else:
                nnz = int(toks[i].split()[0])
                i += 1
            M = np.zeros((n, n), dt)
            if nnz:
                v = np.array([_value(t, cplx) for t in toks[i].split()], dt)
                col = np.array(toks[i + 1].split(), int)
                ptr = np.array(toks[i + 2].split(), int)
                rows = np.repeat(np.arange(n), np.diff(ptr))
                M[rows, col] = v
                i += 3
            mats.append(M)
        out[R] = mats
    return out


def find_out(rundir, suffix):
    if suffix:
        d = Path(rundir) / f"OUT.{suffix}"
    else:
        c = sorted(Path(rundir).glob("OUT.*"))
        if len(c) != 1:
            raise SystemExit(f"{rundir}: {len(c)} OUT.* folders; give --suffix")
        d = c[0]
    if not d.is_dir():
        raise SystemExit(f"{d} not found")
    return d


def fermi_level(outdir):
    log = Path(outdir) / "running_scf.log"
    if log.is_file():
        v = re.findall(r"EFERMI\s*=\s*(\S+)\s*eV", log.read_text(errors="replace"))
        if v:
            return float(v[-1])
    return None


def real_space(outdir, nspin, n, sign):
    """{R: (H(R) in eV, S(R))} on the file's basis: (n, n) NP; (2n, 2n) SP (blocks) and SOC
    (ABACUS's interleaved spin reordered to blocks); orbitals flipped by sign"""
    cplx = nspin == 4
    nb = n if nspin == 1 else 2 * n
    S = read_csr_file(outdir / "data-SR-sparse_SPIN0.csr", nb if cplx else n, cplx)
    Hs = [read_csr_file(outdir / f"data-HR-sparse_SPIN{s}.csr", nb if cplx else n, cplx)
          for s in range(1 if nspin != 2 else 2)]
    perm = np.concatenate([np.arange(0, nb, 2), np.arange(1, nb, 2)]) if cplx else None
    sg = np.concatenate([sign] * (1 if nspin == 1 else 2))
    out = {}
    for R in sorted(set(S) | set().union(*Hs), key=lambda R: (sum(map(abs, R)), R)):
        z = np.zeros((n, n))
        if nspin == 1:
            H, SS = Hs[0].get(R, [z])[0], S.get(R, [z])[0]
        elif nspin == 2:
            s0 = S.get(R, [z])[0]
            H = np.block([[Hs[0].get(R, [z])[0], z], [z, Hs[1].get(R, [z])[0]]])
            SS = np.block([[s0, z], [z, s0]])
        else:
            zz = np.zeros((nb, nb), complex)
            H = Hs[0].get(R, [zz])[0][np.ix_(perm, perm)]
            SS = S.get(R, [zz])[0][np.ix_(perm, perm)]
            if np.abs(SS.imag).max() > 1e-10:
                print(f"WARNING: S(R={R}) has an imaginary part {np.abs(SS.imag).max():.1e}", file=sys.stderr)
            SS = SS.real
        out[R] = (H * RYDBERG * np.outer(sg, sg), SS * np.outer(sg, sg))
    return out


def position_matrix(outdir, n, sign):
    """{R: X (n, n, 3)} in A from data-rR-sparse.csr (bohr), orbitals flipped by sign"""
    path = outdir / "data-rR-sparse.csr"
    dim = int(re.search(r"Matrix Dimension of r\(R\):\s*(\d+)", path.read_text()[:300]).group(1))
    r = read_csr_file(path, dim, False, ncomp=3)
    ss = np.outer(sign, sign)
    # nspin 4: r on the spinor basis (spin interleaved, spin diagonal): its up-up block
    take = slice(None) if dim == n else slice(0, dim, 2)
    return {R: np.stack([c[take, take] for c in m], axis=-1) * BOHR * ss[:, :, None] for R, m in r.items()}


def check_position_matrix(X, cells, lat, labels):
    """the largest |X_ij(R) - X_ji(-R) - R S_ij(R)| and |X_ii(0) - tau_i S_ii(0)| (A)"""
    n = len(labels)
    trans = 0.0
    for R, Xr in X.items():
        mR = tuple(-x for x in R)
        if mR not in X or R not in cells:
            continue
        S = cells[R][1][:n, :n]
        trans = max(trans, np.abs(Xr - X[mR].transpose(1, 0, 2) - S[:, :, None] * (np.array(R) @ lat)).max())
    tau = np.array([p for _, p, _, _, _ in labels])
    diag = np.abs(np.einsum("iid->id", X[(0, 0, 0)]) - tau * np.diag(cells[(0, 0, 0)][1][:n, :n])[:, None]).max()
    return trans, diag


# ------------------------------------------------------------------ form factors
# --formfactor: form factors of the ABACUS basis, copied verbatim from the confined-orbital part of
# wtb_formfactor.py (as in siesta2wtb.py, yaehmop2wtb.py, openmx2wtb.py and cp2k2wtb.py; if the
# algorithm changes there, change it here too). F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>, r from the
# origin of the lattice (the frame of basis_set-*); Q: the vectors of the BSE mesh (--mesh,
# shortest images, as bse_q_images of WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= --ff-ecut.
# Sums over a real-space grid (--ff-spacing) over the intersection of the spheres of the two atoms
# (the radial functions of the .orb files vanish beyond their mesh). File <name>-<TYPE>_ff.bin:
# 'WTBFF001'; norb, nR, nQ, ndir, nexc, mesh(3); ecut; lat(3,3); tau(3,norb); R(3,nR); Qc(3,nQ);
# complex(4) F(norb,norb,nR,nQ), F(m,n,iR,iQ) = <m,0|exp(iQ.r)|n,R>.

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


def read_orb(path):
    """(r in bohr, {l: [radial functions on r]}) of an ABACUS .orb file (uniform mesh from r = 0)"""
    text = Path(path).read_text(errors="replace")
    mesh = int(re.search(r"Mesh\s+(\d+)", text).group(1))
    dr = float(re.search(r"\bdr\s+(\S+)", text).group(1))
    parts = re.split(r"\s*Type\s+L\s+N\s*\n", text)[1:]
    rad = {}
    for p in parts:
        tok = p.split()
        l = int(tok[1])
        rad.setdefault(l, []).append(np.array(tok[3:3 + mesh], float))
    return dr * np.arange(mesh), rad


class Species:
    """the orbitals of one ABACUS species (Angstrom units): radial functions of its .orb (spline
    in r) times the usual real harmonics, in ABACUS's order (l, zeta, m = 0, 1, -1, ...) and with
    the sign of the file (odd m flipped, see basis_labels)"""

    def __init__(self, path, shells):
        from scipy.interpolate import CubicSpline
        r, rad = read_orb(path)
        self.rc = r[-1] * BOHR
        self.parts = []
        for l, nz in enumerate(shells):
            for k in range(nz):
                f = rad[l][k]
                norm = getattr(np, "trapezoid", getattr(np, "trapz", None))(f * f * r * r, r)
                if abs(norm - 1.0) > 1e-3:
                    print(f"WARNING: {path}: radial function l={l} zeta={k} has norm {norm:.4f}", file=sys.stderr)
                self.parts.append((l, CubicSpline(r * BOHR, f * BOHR ** -1.5)))
        self.norb = sum(2 * l + 1 for l, _ in self.parts)

    def values(self, v):
        d = np.linalg.norm(v, axis=1)
        u = v / np.maximum(d, 1e-12)[:, None]
        out = []
        for l, sp in self.parts:
            R = np.where(d <= self.rc, sp(np.minimum(d, self.rc)), 0.0)
            Y = ylm_real(l, u)                                    # m = -l..l
            out.append(R[None, :] * Y[[m + l for m in abacus_m(l)]])
        return np.concatenate(out)


def species_of_atoms(stru, rundir, orbital_dir):
    sp = {}
    for (lab, _), f in zip(stru["species"], stru["orbitals"]):
        p = Path(orbital_dir) / f if orbital_dir else Path(rundir) / f
        sp[lab] = Species(p, orb_shells(p))
    return [sp[lab] for lab, _ in stru["atoms"]]


def formfactor_file(path, stru, sites, cells, kind, mesh, ecut, spacing, yes):
    """Writes <name>-<TYPE>_ff.bin, the same F on both spin blocks for SP and SOC. Returns the grid
    and the largest |F(R; 0) - S(ABACUS)| over the R of both."""
    nspin = 1 if kind == "NP" else 2
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    cell = stru["lattice"]
    xyz = np.array([p for _, p in stru["atoms"]])
    tau = np.repeat(xyz, [s.norb for s in sites], axis=0)
    rad = np.repeat([s.rc for s in sites], [s.norb for s in sites])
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
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        c = cells.get(tuple(int(x) for x in Rv))
        if c is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T - c[1]).max()))
    return grid, dS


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
                    h = complex(H[i, j])
                    f.write(f"{pre}{i + 1}   {j + 1}   {h.real:.12e}   {h.imag:.12e}   {S[i, j]:.12e}\n")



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
            for lab, p, l, m, _ in labels:
                b += 1
                f.write(f"{b}   {lab}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {m}   {spin}   "
                        f"{orbital_name(l, m)}\n")


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix): integer R, then m n Re(x) Im(x)
    Re(y) Im(y) Re(z) Im(z), m (home-cell orbital) fastest; r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"abacus2wtb.py: <m,0|r|n,R> (Angstrom) of the ABACUS basis of {source}\n")
        f.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s else zero
                            f.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s * no + n_ + 1)
                                    + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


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
    ap.add_argument("rundir", help="the folder of the ABACUS run (INPUT, STRU, OUT.<suffix>)")
    ap.add_argument("--suffix", default=None, help="the suffix of INPUT [the only OUT.* folder]")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="abacus", help="prefix of the TB file [abacus]")
    ap.add_argument("--efermi", type=float, default=None, help="energy zero in eV [EFERMI of the log]")
    ap.add_argument("--rmatrix", action="store_true",
                    help="also write <name>-<TYPE>_r.dat from data-rR-sparse.csr (out_mat_r 1)")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0,
                    help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=0.15,
                    help="--formfactor: real-space grid spacing, A [0.15]")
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

    rundir = Path(a.rundir)
    kw = input_keys(rundir / "INPUT")
    out = find_out(rundir, a.suffix or (kw.get("suffix", [None])[0]))
    stru = read_stru(rundir / kw.get("stru_file", ["STRU"])[0])
    odir = kw.get("orbital_dir", [None])[0]
    labels = basis_labels(stru, rundir, rundir / odir if odir else None)
    n = len(labels)
    nspin = int(kw.get("nspin", ["1"])[0])
    if kw.get("lspinorb", ["0"])[0] in ("1", "true", "T") or kw.get("noncolin", ["0"])[0] in ("1", "true", "T"):
        nspin = 4
    head = (out / "data-HR-sparse_SPIN0.csr").read_text().split("\n")[:3]
    dim = int(re.search(r"Matrix Dimension of H\(R\):\s*(\d+)", "\n".join(head)).group(1))
    if dim != (2 * n if nspin == 4 else n):
        raise SystemExit(f"H(R) has dimension {dim}; the orbital files give {n} orbitals (nspin {nspin})")
    kind = {1: "NP", 2: "SP", 4: "SOC"}[nspin]
    ef = a.efermi if a.efermi is not None else fermi_level(out)
    if ef is None:
        raise SystemExit("no EFERMI in running_scf.log; give --efermi")
    sign = np.array([s for *_, s in labels], float)
    cells = real_space(out, nspin, n, sign)
    for R, (H, S) in cells.items():
        cells[R] = (H - ef * S, S)
    lat = stru["lattice"]
    print(f"{rundir}: {kind}, {len(stru['atoms'])} atoms, {n} orbitals{' x 2 spins' if kind != 'NP' else ''}, "
          f"{len(cells)} R vectors; E_F = {ef:.6f} eV ({'--efermi' if a.efermi is not None else 'EFERMI of the log'}); "
          f"file holds H - E_F S")
    odir_ = Path(a.outdir)
    odir_.mkdir(parents=True, exist_ok=True)
    tb = odir_ / f"{a.name}-{kind}.dat"
    tb, _layout = write_tb_file(tb, kind, lat, cells, a.format)
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout})")
    bfile = odir_ / f"basis_set-{kind}"
    write_basis(bfile, labels, (0,) if kind == "NP" else (1, -1))
    print(f"written: {bfile}")
    if a.rmatrix:
        X = position_matrix(out, n, sign)
        trans, diag = check_position_matrix(X, cells, lat, labels)
        rfile = odir_ / f"{a.name}-{kind}_r.dat"
        write_rmatrix(rfile, X, 1 if kind == "NP" else 2, rundir.name)
        print(f"written: {rfile} (BSE_CENTER_FILE); max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {trans:.1e} A, "
              f"max |<i|r|i> - tau_i| = {diag:.1e} A")
    if a.formfactor or a.orbitals:
        sites = species_of_atoms(stru, rundir, rundir / odir if odir else None)
    if a.orbitals:
        write_orbitals(odir_ / f"{a.name}-{kind}_orb.npz", lat, kind, bfile,
                       [(p, s.rc, s.values, s.norb) for (_, p), s in zip(stru["atoms"], sites)])
    if a.formfactor:
        ffile = odir_ / f"{a.name}-{kind}_ff.bin"
        grid, dS = formfactor_file(ffile, stru, sites, cells, kind, a.mesh, a.ff_ecut, a.ff_spacing, a.yes)
        print(f"written: {ffile} (BSE_FF_FILE; grid {grid.M[0]}x{grid.M[1]}x{grid.M[2]} per cell); "
              f"max |F(R;0) - S(ABACUS)| = {dS:.1e}")


if __name__ == "__main__":
    main()
    ff_only_finish()
