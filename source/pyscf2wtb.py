#!/usr/bin/env python3
"""PySCF (pyscf.pbc, Gaussian basis, k-points) -> WanTiBEXOS tight-binding file and basis file.

Runs with the Python of PySCF (module pyscf-2.15.1: pyscf-python). Two ways:

  in the user's script, after the SCF:
      import pyscf2wtb
      pyscf2wtb.export(mf, outdir=".", name="pyscf", rmatrix=True, formfactor=(6, 6, 1))

  from the chkfile of a run (rebuilds the Fock matrix once from the saved density):
      pyscf-python pyscf2wtb.py run.chk --xc pbe [--df gdf|fftdf] [-o OUTDIR] [--name pyscf]
                   [--efermi EV] [--rmatrix] [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100]
                   [--ff-spacing 0.2] [--yes]]

mf: a converged k-point SCF on a full, Gamma-centred mesh (kpts = cell.make_kpts(mesh), no k
symmetry): KRKS/KRHF -> NP, KUKS/KUHF -> SP, KGKS/KGHF -> SOC (e.g. with .x2c1e(), spin-orbit
X2C, all-electron basis). Writes

  <name>-<TYPE>.dat   H(R) - E0 S(R) and S(R) in the non-orthogonal WanTiBEXOS layout (as
                      siesta2wtb.py --format text, DFT= S), eV and Angstrom, Fermi level 0
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with rmatrix: <m,0|r|n,R> (Angstrom, absolute), analytic (int1e_r)
  <name>-<TYPE>_ff.bin with formfactor: <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE), by the analytic Fourier
                      transform of the Gaussian pairs (pyscf.gto.ft_ao; exact) or on a grid

H(R) = (1/N) sum_k exp(-2 pi i k.R) F(k) on the k mesh, R taken, for each pair of atoms, as the
shortest image (Wigner-Seitz) in the supercell of the mesh; exact when the mesh covers the range
of the basis (H(k) = sum_R exp(2 pi i k.R) H(R), H_ij(R) = <i,0|H|j,R>, PySCF's Bloch sums).
S(R) is computed exactly (overlap between the cell and the cell shifted by R); the script
prints max |S_FT(R) - S(R)|, the aliasing of the mesh, and warns when it is large (then use a
denser k mesh: diffuse bases such as gth-dzvp need ~8x8x8 for bulk Si).

Energy zero E0: the midgap of the SCF eigenvalues when there is a gap, else the highest
occupied level (or the chemical potential with smearing), or efermi (eV).

Orbitals: atom by atom, the shells in the order of the basis, the spherical functions of each
shell: p in PySCF's order x y z, d and f with m = -l..l (the convention of sisl: dxy dyz dz2 dxz
dx2-y2), from cell.ao_labels(). SOC (GHF): the alpha block, then the beta block.

Needs numpy and pyscf (scipy for nothing more).
"""
import argparse
import itertools
import sys
from pathlib import Path

import struct
import os
import numpy as np

HARTREE = 27.211386245988          # eV
BOHR = 0.529177210903              # Angstrom

ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


def basis_labels(cell):
    """[(symbol, xyz A, l, m)] per AO of the cell (spherical basis)"""
    if cell.cart:
        raise SystemExit("cartesian basis (cell.cart = True) is not supported: use spherical functions")
    xyz = cell.atom_coords() * BOHR
    out = []
    for ib in range(cell.nbas):
        a, l = cell.bas_atom(ib), cell.bas_angular(ib)
        for _ in range(cell.bas_nctr(ib)):
            for k in range(2 * l + 1):
                m = (1, -1, 0)[k] if l == 1 else k - l          # p: x y z; d, f, ...: m = -l..l
                out.append((cell.atom_pure_symbol(a), xyz[a], l, m))
    if len(out) != cell.nao_nr():
        raise SystemExit("orbital count mismatch in basis_labels")
    return out


def shifted(cell, R):
    """the cell's atoms translated by the lattice vector R (integers), as a molecule-like copy"""
    c = cell.copy()
    A = cell.lattice_vectors()
    c.atom = [(cell.atom_symbol(i), cell.atom_coord(i) + np.asarray(R) @ A) for i in range(cell.natm)]
    c.unit = "Bohr"
    c.build(False, False)
    return c


# ------------------------------------------------------------------ H(R), S(R)
def kind_of(mf):
    """NP (KRHF/KRKS), SP (KUHF/KUKS) or SOC (KGHF/KGKS, e.g. with .x2c1e())"""
    from pyscf.pbc.scf import kghf, kuhf
    if isinstance(mf, kghf.KGHF):
        return "SOC"
    if isinstance(mf, kuhf.KUHF):
        return "SP"
    return "NP"


def fock_k(mf, kind):
    """[(nk, nb, nb)] Fock matrices (Hartree) on the file's basis: NP (n), SP (2n blocks), SOC (2n)"""
    F = np.asarray(mf.get_fock())
    if kind == "SP":
        nk, n = F.shape[1], F.shape[-1]
        out = np.zeros((nk, 2 * n, 2 * n), F.dtype)
        out[:, :n, :n], out[:, n:, n:] = F[0], F[1]
        return out
    return F


def real_space(mf, kind):
    """{R: (H(R) Hartree, S_FT(R))} by Fourier transform on the mesh (Wigner-Seitz images per atom
    pair) and the mesh N"""
    cell = mf.cell
    kfrac = cell.get_scaled_kpts(mf.kpts)
    N = np.array([len(np.unique(np.round(np.mod(kfrac[:, i], 1) * 1e6) % 1000000)) for i in range(3)])
    if len(kfrac) != np.prod(N):
        raise SystemExit(f"{len(kfrac)} k points: not a full mesh (use kpts = cell.make_kpts(mesh), no symmetry)")
    if np.abs(kfrac * N - np.round(kfrac * N)).max() > 1e-4:
        raise SystemExit("the k mesh is not Gamma-centred (use cell.make_kpts(mesh) without scaled_center)")
    F = fock_k(mf, kind)
    S = np.asarray(mf.get_ovlp())
    n = cell.nao_nr()
    nb = F.shape[-1]
    if S.shape[-1] != nb:                                    # SP/SOC: spin blocks of S
        z = np.zeros_like(S)
        S = np.block([[S, z], [z, S]]) if S.ndim == 2 else np.array([np.block([[s, z[0]], [z[0], s]]) for s in S])
    A = cell.lattice_vectors()
    pos = cell.atom_coords()
    atom_of = np.zeros(n, int)
    for a, (_, _, p0, p1) in enumerate(cell.aoslice_by_atom()):
        atom_of[p0:p1] = a
    atom_b = np.concatenate([atom_of] * (nb // n))
    HR, SR = {}, {}
    for Rg in itertools.product(*[range(int(x)) for x in N]):
        Rg = np.array(Rg)
        ph = np.exp(-2j * np.pi * kfrac @ Rg)
        h = np.einsum("k,kij->ij", ph, F) / len(kfrac)
        s = np.einsum("k,kij->ij", ph, S) / len(kfrac)
        for a in range(cell.natm):
            for b in range(cell.natm):
                cands = [Rg + np.array(sh) * N for sh in itertools.product((-1, 0), repeat=3)]
                d = [np.linalg.norm(pos[b] + c @ A - pos[a]) for c in cands]
                R = tuple(int(x) for x in cands[int(np.argmin(d))])
                if R not in HR:
                    HR[R] = np.zeros((nb, nb), complex)
                    SR[R] = np.zeros((nb, nb), complex)
                ma, mb = atom_b == a, atom_b == b
                HR[R][np.ix_(ma, mb)] = h[np.ix_(ma, mb)]
                SR[R][np.ix_(ma, mb)] = s[np.ix_(ma, mb)]
    if kind != "SOC":
        im = max(np.abs(v.imag).max() for v in HR.values())
        if im > 1e-6:
            print(f"WARNING: H(R) has an imaginary part up to {im:.1e} Ha", file=sys.stderr)
    return dict(sorted(HR.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0]))), SR, N


def exact_overlap(cell, Rs, nb):
    """{R: S(R)} exact (pyscf.gto.intor_cross), on the file's basis (spin blocks for nb = 2n)"""
    from pyscf import gto as mgto
    n = cell.nao_nr()
    out = {}
    for R in Rs:
        s = mgto.intor_cross("int1e_ovlp", cell, shifted(cell, R))
        out[R] = s if nb == n else np.block([[s, np.zeros_like(s)], [np.zeros_like(s), s]])
    return out


def energy_zero(mf, kind, efermi):
    if efermi is not None:
        return efermi / HARTREE, "efermi"
    mu = getattr(mf, "mu", None)
    if mu is not None and np.ndim(mu) == 0 and getattr(mf, "sigma", None):
        return float(mu), "chemical potential (smearing)"
    e = np.concatenate([np.ravel(x) for x in mf.mo_energy]) if kind != "SP" else \
        np.concatenate([np.ravel(x) for s in mf.mo_energy for x in s])
    o = np.concatenate([np.ravel(x) for x in mf.mo_occ]) if kind != "SP" else \
        np.concatenate([np.ravel(x) for s in mf.mo_occ for x in s])
    homo, lumo = e[o > 1e-6].max(), e[o <= 1e-6].min() if np.any(o <= 1e-6) else None
    if lumo is not None and lumo - homo > 1e-3 / HARTREE:
        return 0.5 * (homo + lumo), f"midgap (HOMO {homo * HARTREE:.4f}, LUMO {lumo * HARTREE:.4f} eV)"
    return float(homo), "highest occupied level"


# ------------------------------------------------------------------ position matrix
def position_matrix(cell, Rs):
    """{R: X (n, n, 3)} in A, X_ij(R) = <i,0| r |j,R>, r from the origin (analytic, int1e_r)"""
    from pyscf import gto as mgto
    out = {}
    with cell.with_common_orig((0.0, 0.0, 0.0)):
        for R in Rs:
            out[R] = np.moveaxis(mgto.intor_cross("int1e_r", cell, shifted(cell, R)), 0, -1) * BOHR
    return out


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"pyscf2wtb.py: <m,0|r|n,R> (Angstrom) of the PySCF basis of {source}\n")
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
# Copied verbatim from the confined-orbital part of wtb_formfactor.py (as in siesta2wtb.py,
# yaehmop2wtb.py, openmx2wtb.py, cp2k2wtb.py and abacus2wtb.py; if the algorithm changes there,
# change it here too). F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>, r from the origin of the lattice; Q:
# the vectors of the BSE mesh (shortest images, as bse_q_images of WanTiBEXOS) and the G != 0
# with hbar^2 G^2/2m <= ff_ecut. Sums over a real-space grid over the intersection of the
# spheres of the two atoms (each atom's Gaussians cut where they fall below ff_tol, default 1e-6,
# pbc.gto.cell.bas_rcut: with 1e-8 the diffuse functions of gth bases made it ~500 times slower). File <name>-<TYPE>_ff.bin: 'WTBFF001'; norb, nR, nQ, ndir, nexc,
# mesh(3); ecut; lat(3,3); tau(3,norb); R(3,nR); Qc(3,nQ); complex(4) F(norb,norb,nR,nQ).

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


def atom_radius(cell, a, precision=1e-8):
    """the largest cutoff radius (A) of the shells of atom a (pyscf.pbc.gto.cell.bas_rcut)"""
    from pyscf.pbc.gto.cell import bas_rcut
    return max(bas_rcut(cell, ib, precision) for ib in range(cell.nbas) if cell.bas_atom(ib) == a) * BOHR


def atom_values(cell, a, pts_A):
    """the AOs of atom a (not periodic: one image) at the points pts (A): (nao_a, npts)"""
    from pyscf.gto.eval_gto import eval_gto
    sh0, sh1, p0, p1 = cell.aoslice_by_atom()[a]
    ao = eval_gto(cell, "GTOval_sph", np.asarray(pts_A) / BOHR, shls_slice=(sh0, sh1))
    return np.asarray(ao).T * BOHR ** -1.5


def atom_functions(cell, atom_of, idx, factor):
    """[(centre, rc, values, number of orbitals)] for write_orbitals; orbital i = factor[i] * PySCF function idx[i], on
    the atom atom_of[i]"""
    from pyscf.gto.eval_gto import eval_gto
    out = []
    for a, xyz in enumerate(cell.atom_coords()):
        sh0, sh1, p0, _ = cell.aoslice_by_atom()[a]
        own = np.nonzero(np.asarray(atom_of) == a)[0]

        def values(v, xyz=xyz, sh=(sh0, sh1), col=np.asarray(idx)[own] - p0, fac=np.asarray(factor)[own]):
            ao = eval_gto(cell, "GTOval_sph", np.asarray(v) / BOHR + xyz, shls_slice=sh)
            return (np.asarray(ao)[:, col] * fac).T * BOHR ** -1.5

        out.append((xyz * BOHR, atom_radius(cell, a), values, len(own)))
    return out


def formfactor_file(path, cell, cells, kind, mesh, ecut, spacing, yes, tol=1e-6):
    """Writes <name>-<TYPE>_ff.bin (the same F on both spin blocks for SP and SOC). Returns the grid
    and the largest |F(R; 0) - S(R)| over the R of both."""
    nspin = 1 if kind == "NP" else 2
    lat = cell.lattice_vectors() * BOHR
    xyz = cell.atom_coords() * BOHR
    sl = cell.aoslice_by_atom()
    nao_a = [p1 - p0 for _, _, p0, p1 in sl]
    no = cell.nao_nr()
    rads = [atom_radius(cell, a, tol) for a in range(cell.natm)]
    tau = np.repeat(xyz, nao_a, axis=0)
    R = lattice_vectors(lat, tau, np.repeat(rads, nao_a))
    Qd, Qe = direct_q(lat, mesh), exchange_g(lat, ecut)
    confirm_size(path, nspin * no, len(R), len(Qd) + len(Qe), yes, len(Qd), len(Qe))
    grid = Grid.with_spacing(lat, spacing)
    groups = []
    for a in range(cell.natm):
        lo, shape = grid.box(xyz[a], rads[a])
        pts = grid.points(lo, shape).reshape(-1, 3)
        vals = atom_values(cell, a, pts).astype(np.float32).reshape((nao_a[a],) + tuple(shape))
        groups.append(Group(range(sl[a][2], sl[a][3]), xyz[a], rads[a], lo, vals))
    writer = FFWriter(path, lat, np.vstack([tau] * nspin), R, np.vstack([Qd, Qe]), len(Qd), mesh, ecut)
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


def formfactor_file_analytic(path, cell, cells, kind, mesh, ecut, yes, tol=1e-8):
    """<name>-<TYPE>_ff.bin by PySCF's analytic Fourier transform of Gaussian pairs (pyscf.gto.ft_ao.
    ft_aopair, C with OpenMP): F_mn(R; Q) = int phi_m(r) phi_n(r - R) exp(iQ.r) dr exactly, for a
    molecule made of the cell and the cell shifted by R (block cell 0 x cell R), with G = -Q. No grid:
    exact also for compact (core) functions, and orders of magnitude faster than the grid. Q sets,
    lattice vectors and file as formfactor_file. Returns None and the largest |F(R; 0) - S(R)|."""
    from pyscf import gto as mgto
    from pyscf.gto.ft_ao import ft_aopair
    nspin = 1 if kind == "NP" else 2
    lat = cell.lattice_vectors() * BOHR
    xyz = cell.atom_coords() * BOHR
    nao_a = [p1 - p0 for _, _, p0, p1 in cell.aoslice_by_atom()]
    no = cell.nao_nr()
    rads = [atom_radius(cell, a, tol) for a in range(cell.natm)]
    tau = np.repeat(xyz, nao_a, axis=0)
    R = lattice_vectors(lat, tau, np.repeat(rads, nao_a))
    Qd, Qe = direct_q(lat, mesh), exchange_g(lat, ecut)
    Qc = np.vstack([Qd, Qe])
    confirm_size(path, nspin * no, len(R), len(Qc), yes, len(Qd), len(Qe))
    Gv = -(Qc @ recip(lat)) * BOHR                           # 1/bohr, G = -Q
    writer = FFWriter(path, lat, np.vstack([tau] * nspin), R, Qc, len(Qd), mesh, ecut)

    def as_mol(c):
        m = mgto.Mole()
        m.atom = [(c.atom_symbol(i), c.atom_coord(i)) for i in range(c.natm)]
        m.basis, m.unit, m.cart, m.verbose = c._basis, "Bohr", c.cart, 0
        # only the basis matters here: any spin consistent with the electron count of the bare nuclei
        m.spin = int(sum(mgto.charge(c.atom_symbol(i)) for i in range(c.natm))) % 2
        return m.build(False, False)

    m0 = as_mol(cell)
    nb0 = m0.nbas
    for iR, Rv in enumerate(R):
        mR = as_mol(shifted(cell, Rv))
        mm = mgto.conc_mol(m0, mR)
        F = ft_aopair(mm, Gv, shls_slice=(0, nb0, nb0, 2 * nb0))            # (nQ, n(cell 0), n(cell R))
        F = np.asarray(F).transpose(0, 2, 1).astype(np.complex64)          # (nQ, n, m)
        for s_ in range(nspin):
            writer.F[:, iR, s_ * no:(s_ + 1) * no, s_ * no:(s_ + 1) * no] = F
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        c = cells.get(tuple(int(x) for x in Rv))
        if c is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T - c[1]).max()))
    return None, dS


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
            for sym, p, l, m in labels:
                b += 1
                f.write(f"{b}   {sym}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {m}   {spin}   "
                        f"{orbital_name(l, m)}\n")


# ------------------------------------------------------------------ export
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


def export(mf, outdir=".", name="pyscf", efermi=None, rmatrix=False, formfactor=None, ff_ecut=100.0,
           ff_spacing=0.2, yes=False, alias_tol=1e-5, ff_tol=1e-6, ff_method="analytic", fmt="text", ff_only=False,
           orbitals=False, orbitals_only=False):
    """Writes the files for a converged k-point SCF mf (see the module docstring). formfactor: the
    BSE k mesh (NGX, NGY, NGZ) or None. Returns {R: (H(R) - E0 S(R) in eV, S(R))}."""
    if ff_only:                 # only the *_ff.bin reaches outdir
        if formfactor is None:
            raise SystemExit("ff_only needs formfactor=(NGX, NGY, NGZ)")
        outdir, rmatrix, fmt = ff_only_dir(outdir), False, "binary"
    if orbitals_only:           # only the *_orb.npz reaches outdir
        outdir, orbitals, rmatrix, formfactor, fmt = ff_only_dir(outdir), True, False, None, "binary"
    cell = mf.cell
    kind = kind_of(mf)
    HR, SR_ft, N = real_space(mf, kind)
    nb = next(iter(HR.values())).shape[0]
    S_ex = exact_overlap(cell, list(HR), nb)
    alias = max(np.abs(SR_ft[R] - S_ex[R]).max() for R in HR)
    e0, why = energy_zero(mf, kind, efermi)
    cells = {R: (((HR[R] if kind == "SOC" else HR[R].real) - e0 * S_ex[R]) * HARTREE, S_ex[R]) for R in HR}
    lat = cell.lattice_vectors() * BOHR
    labels = basis_labels(cell)
    n = len(labels)
    print(f"pyscf2wtb: {kind}, {cell.natm} atoms, {n} orbitals{' x 2 spins' if kind != 'NP' else ''}, "
          f"k mesh {N[0]}x{N[1]}x{N[2]}, {len(cells)} R vectors; E0 = {e0 * HARTREE:.6f} eV ({why}); "
          f"file holds H - E0 S; max |S_FT(R) - S(R)| = {alias:.1e} (aliasing of the k mesh)")
    if alias > alias_tol:
        print(f"WARNING: the k mesh {N.tolist()} does not cover the range of the basis (aliasing "
              f"{alias:.1e}): H(R) is inexact; use a denser k mesh", file=sys.stderr)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    tb = out / f"{name}-{kind}.dat"
    tb, _layout = write_tb_file(tb, kind, lat, cells, fmt)
    write_basis(out / f"basis_set-{kind}", labels, (0,) if kind == "NP" else (1, -1))
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout}), {out / f'basis_set-{kind}'}")
    if orbitals:
        atom_of = np.repeat(np.arange(cell.natm), [p1 - p0 for _, _, p0, p1 in cell.aoslice_by_atom()])
        write_orbitals(out / f"{name}-{kind}_orb.npz", lat, kind, out / f"basis_set-{kind}",
                       atom_functions(cell, atom_of, np.arange(n), np.ones(n)))
    if rmatrix:
        X = position_matrix(cell, list(cells))
        trans = max(np.abs(X[R] - X[tuple(-x for x in R)].transpose(1, 0, 2)
                           - cells[R][1][:n, :n][:, :, None] * (np.array(R) @ lat)).max()
                    for R in X if tuple(-x for x in R) in X)
        rfile = out / f"{name}-{kind}_r.dat"
        write_rmatrix(rfile, X, 1 if kind == "NP" else 2, cell.atom if isinstance(cell.atom, str) else "cell")
        print(f"written: {rfile} (BSE_CENTER_FILE; analytic int1e_r); "
              f"max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {trans:.1e} A")
    if formfactor is not None:
        ffile = out / f"{name}-{kind}_ff.bin"
        if ff_method == "analytic":
            _, dS = formfactor_file_analytic(ffile, cell, cells, kind, tuple(formfactor), ff_ecut, yes)
            how = "analytic Fourier transform of Gaussian pairs"
        else:
            grid, dS = formfactor_file(ffile, cell, cells, kind, tuple(formfactor), ff_ecut, ff_spacing, yes, ff_tol)
            how = f"grid {grid.M[0]}x{grid.M[1]}x{grid.M[2]} per cell"
        print(f"written: {ffile} (BSE_FF_FILE; {how}); max |F(R;0) - S(R)| = {dS:.1e}")
    ff_only_finish()
    return cells


def from_chkfile(chk, xc, df):
    """a k-point SCF object rebuilt from a PySCF chkfile (cell, kpts, MOs, occupations); the Fock
    matrix is then built from the saved density"""
    from pyscf.pbc import dft, scf
    from pyscf.pbc.scf.chkfile import load_scf
    cell, rec = load_scf(chk)
    cell._ecpbas = np.reshape(cell._ecpbas, (-1, 8))         # PySCF loads the empty table of a cell without ECP as shape (0,)
    kpts = np.asarray(rec["kpts"])
    mo = rec["mo_coeff"]
    if isinstance(mo, list) and len(mo) == 2 and np.ndim(mo[0]) == 3:
        kind = "SP"
    elif np.asarray(mo[0]).shape[0] == 2 * cell.nao_nr():
        kind = "SOC"
    else:
        kind = "SP" if np.ndim(mo) == 4 else "NP"
    if xc.lower() in ("hf", "rhf", "uhf", "ghf"):
        mf = {"NP": scf.KRHF, "SP": scf.KUHF, "SOC": scf.KGHF}[kind](cell, kpts)
    else:
        mf = {"NP": dft.KRKS, "SP": dft.KUKS, "SOC": dft.KGKS}[kind](cell, kpts)
        mf.xc = xc
    if df == "gdf":
        mf = mf.density_fit()
    mf.mo_coeff, mf.mo_occ, mf.mo_energy = rec["mo_coeff"], rec["mo_occ"], rec["mo_energy"]
    return mf


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("chkfile", help="the chkfile of a converged pyscf.pbc k-point SCF")
    ap.add_argument("--xc", required=True, help="the functional of the run (pbe, lda, b3lyp, ...; hf for HF)")
    ap.add_argument("--df", default="gdf", choices=["gdf", "fftdf"], help="density fitting of the run [gdf]")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="pyscf", help="prefix of the TB file [pyscf]")
    ap.add_argument("--efermi", type=float, default=None, help="energy zero in eV [midgap, or the highest occupied]")
    ap.add_argument("--rmatrix", action="store_true", help="also write <name>-<TYPE>_r.dat (analytic)")
    ap.add_argument("--formfactor", action="store_true", help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis "
                         "(BSE_FF_FILE; needs --mesh)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"), help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0, help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=0.2, help="--formfactor --ff-method grid: grid spacing, A [0.2]")
    ap.add_argument("--ff-method", default="analytic", choices=["analytic", "grid"],
                    help="--formfactor: analytic Fourier transform of Gaussian pairs (exact, fast) or the real-space "
                         "grid of the other interfaces [analytic]")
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
    if a.ff_only:
        a.formfactor = True
    if a.formfactor and a.mesh is None:
        ap.error("--formfactor needs --mesh NGX NGY NGZ")
    mf = from_chkfile(a.chkfile, a.xc, a.df)
    export(mf, a.outdir, a.name, a.efermi, a.rmatrix, a.mesh if a.formfactor else None, a.ff_ecut,
           a.ff_spacing, a.yes, ff_method=a.ff_method, fmt=a.format, ff_only=a.ff_only,
           orbitals=a.orbitals, orbitals_only=a.orbitals_only)


if __name__ == "__main__":
    main()
