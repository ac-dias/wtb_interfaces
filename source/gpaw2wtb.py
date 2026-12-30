#!/usr/bin/env python3
"""GPAW (LCAO mode) H(R) and S(R) -> WanTiBEXOS tight-binding file and basis file.

Runs with the Python of GPAW (module gpaw-26.7: gpaw-python). Two ways:

  from a saved calculation:
      gpaw-python gpaw2wtb.py run.gpw [-o OUTDIR] [--name gpaw] [--efermi EV] [--rmatrix]
                  [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100] [--ff-spacing 0.15] [--yes]]

  in the user's script, after the SCF:
      import gpaw2wtb
      gpaw2wtb.export(calc, outdir=".", name="gpaw")

The run: mode='lcao', a Gamma-centred Monkhorst-Pack mesh (kpts={'size': (N1, N2, N3), 'gamma':
True}) and symmetry={'point_group': False} (time reversal is allowed), NP (spinpol False) or SP
(spinpol True). Writes

  <name>-<TYPE>.dat   H(R) - E_F S(R) and S(R) in the non-orthogonal WanTiBEXOS layout (as
                      siesta2wtb.py --format text, DFT= S), eV and Angstrom, Fermi level 0
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: <m,0|r|n,R> (Angstrom, absolute), bipolar quadrature of the
                      basis functions (as yaehmop2wtb.py/cp2k2wtb.py)
  <name>-<TYPE>_ff.bin with --formfactor: <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE), on a grid

The basis functions are the radial functions of the basis (phit_g, rc; GPAW uses them without
normalizing) times the real harmonics; both --rmatrix and --formfactor print their overlap against
S0, the part of GPAW's overlap without the PAW correction (GPAW's S = S0 + P^+ dO P).
--paw-correction (option of the user, off by default) adds to the position matrix the PAW correction
sum_a <Phi|p_a> [tau_a dO_a + D_a] <p_a|Phi> (D_a: dipoles of the all-electron minus pseudo partial
waves, setup.Delta_iiL); its overlap part is checked against S - S0. The form factors have no PAW
correction (option ignored there, with a note).

H(k) (eV) and S(k) come from gpaw.lcao.tools.get_lcao_hamiltonian on the irreducible k points;
the mesh is completed with H(-k) = H(k)^*, and H(R) = (1/N) sum_k exp(-2 pi i k.R) H(k), R
taken for each pair of atoms as the shortest image (Wigner-Seitz) in the supercell of the mesh
(H(k) = sum_R exp(2 pi i k.R) H(R), H_ij(R) = <i,0|H|j,R>). It is exact when the supercell covers
the range of the basis (the overlap of two orbitals vanishes beyond rc_a + rc_b): the script
prints the largest |S(R)| left on pairs farther apart than that, the aliasing of the mesh, and
warns when it is not negligible (then use a denser k mesh; bulk Si with dzp needs ~8x8x8).
gpaw.lcao.tightbinding.TightBinding is not used: it needs the old calculator API.

Orbitals: atom by atom; the basis functions of each atom in the order of its basis (dzp: s, p,
s', p', d) and m = -l..l in the convention of sisl (gpaw/sphere/spherical_harmonics.py: p y z x,
d xy yz 3z2-r2 zx x2-y2), so the names need no conversion. --soc (spin-unpolarized run): the spin-orbit
term of GPAW (gpaw.spinorbit: H^a_ss' from dVL_vii = <phi_i| dV/dr / r L |phi_j> in each PAW sphere, as
soc_eigenstates) on the LCAO basis, H_SOC(k) = sum_a P_a(k)^+ H^a P_a(k) with P_aMi = <p_ai|Phi_M>, added
to H(k) and transformed with it (spinor file, up block then down; P(-k) = P(k)^* for the time-reversed
points). Without --soc, no SOC (get_lcao_hamiltonian does not
handle spinors).

Needs gpaw (with numpy and scipy).
"""
import argparse
import itertools
import sys
from pathlib import Path

import struct
import os
import numpy as np

ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


def basis_labels(calc):
    """[(symbol, xyz A, l, m, rc A)] per LCAO basis function"""
    from ase.units import Bohr
    atoms = calc.get_atoms()
    out = []
    for a, setup in enumerate(calc.setups):
        for bf in setup.basis.bf_j:
            out += [(atoms[a].symbol, atoms.positions[a], bf.l, m, bf.rc * Bohr) for m in range(-bf.l, bf.l + 1)]
    return out


def soc_atomic(calc):
    """{a: H^a (2, 2, ni, ni) in eV}: the spin-orbit operator of GPAW inside the PAW sphere of each atom,
    from dVL_vii = <phi_i| dV/dr / r L |phi_j> (gpaw.spinorbit.soc, the matrices soc_eigenstates uses):
    H^a = [[V_z, V_x - i V_y], [V_x + i V_y, -V_z]] (WaveFunction.add_soc, spin along z)"""
    from gpaw.spinorbit import soc
    from ase.units import Ha
    try:
        setups, xc, D_asp = calc.wfs.setups, calc.hamiltonian.xc, calc.density.D_asp
    except AttributeError as e:
        raise SystemExit(f"--soc: this GPAW calculator does not give the setups, xc and densities ({e})")
    out = {}
    for a, D_sp in D_asp.items():
        V = soc(setups[a], xc, D_sp)
        out[a] = np.array([[V[2], V[0] - 1j * V[1]], [V[0] + 1j * V[1], -V[2]]]) * Ha
    return out


def real_space(calc, with_soc=False):
    """{R: (H(R) eV, S(R))} on the file's basis (SP: up block, then down block; with_soc: 2n spinor basis,
    up block then down, the spin-orbit term of the PAW spheres added to the scalar H), the mesh N and the
    aliasing (largest |S(R)| on pairs beyond rc_a + rc_b)"""
    from gpaw.lcao.tools import get_lcao_hamiltonian
    H_skMM, S_kMM = get_lcao_hamiltonian(calc)
    # the overlap of the basis functions alone, S0 = S - P^+ dO P (GPAW's S carries the PAW correction,
    # add_atomic_overlap_corrections in gpaw/new/lcao/builder.py): for the checks of --rmatrix/--formfactor
    S0_kMM = S_kMM.copy()
    P_kaMi = {}
    try:
        setups = calc.setups
        for wfs in calc.dft.ibzwfs:
            if wfs.spin != 0:
                continue
            P_kaMi[wfs.k] = {a: np.asarray(P_Mi) for a, P_Mi in wfs.P_aMi.items()}
            for a, P in P_kaMi[wfs.k].items():
                S0_kMM[wfs.k] -= P.conj() @ np.asarray(setups[a].dO_ii) @ P.T
    except AttributeError:
        S0_kMM, P_kaMi = None, {}
    ibz = np.asarray(calc.get_ibz_k_points())
    bz = np.asarray(calc.get_bz_k_points())
    N = np.array([len(np.unique(np.round(np.mod(bz[:, i], 1) * 1e6) % 1000000)) for i in range(3)])
    if len(bz) != np.prod(N) or np.abs(bz * N - np.round(bz * N)).max() > 1e-4:
        raise SystemExit("not a full Gamma-centred mesh: use kpts={'size': (N1, N2, N3), 'gamma': True}")
    nspin, n = H_skMM.shape[0], S_kMM.shape[-1]
    Hk, Sk, S0k = {}, {}, {}
    for k, kc in enumerate(ibz):
        for sgn, f in ((1, lambda x: x), (-1, np.conj)):
            key = tuple(int(x) for x in np.round(np.mod(sgn * kc * N, N)) % N)
            if key not in Hk:
                Hk[key] = np.array([f(H_skMM[s, k]) for s in range(nspin)])
                Sk[key] = f(S_kMM[k])
                S0k[key] = f(S0_kMM[k]) if S0_kMM is not None else f(S_kMM[k])
    if len(Hk) != np.prod(N):
        raise SystemExit(f"{len(Hk)} of {np.prod(N)} k points after time reversal: run with "
                         "symmetry={'point_group': False}")
    if with_soc:
        # H_SOC(k)[Ms, Ns'] = sum_a P_a(k)[M]^* H^a_ss' P_a(k)[N]^T, P_aMi = <p_ai|Phi_M> (GPAW's add_soc with
        # the basis functions in place of the Kohn-Sham states). For -k: P(-k) = P(k)^* (real basis functions)
        # and the same H^a (time reversal of a spinor is not the complex conjugate of its Hamiltonian)
        if nspin != 1:
            raise SystemExit("--soc takes a spin-unpolarized LCAO run (spinpol False)")
        if not P_kaMi:
            raise SystemExit("--soc: the projections P_aMi are not available (new GPAW API only)")
        Ha_a = soc_atomic(calc)
        for k, kc in enumerate(ibz):
            for sgn, f in ((1, lambda x: x), (-1, np.conj)):
                key = tuple(int(x) for x in np.round(np.mod(sgn * kc * N, N)) % N)
                if Hk[key].shape[-1] == 2 * n:
                    continue                                   # done (k = -k)
                Hso = np.zeros((2, 2, n, n), complex)
                for a, P in P_kaMi[k].items():
                    P = f(P)
                    for s1 in range(2):
                        for s2 in range(2):
                            Hso[s1, s2] += P.conj() @ Ha_a[a][s1, s2] @ P.T
                H0 = Hk[key][0]
                Hk[key] = (np.kron(np.eye(2), H0) + Hso.transpose(0, 2, 1, 3).reshape(2 * n, 2 * n))[None]
                Sk[key] = np.kron(np.eye(2), Sk[key])
        soc_n = n
    keys = list(Hk)
    kfrac = np.array(keys) / N
    Hs = np.array([Hk[k] for k in keys])                      # (nk, nspin, n, n)
    Ss = np.array([Sk[k] for k in keys])
    S0s = np.array([S0k[k] for k in keys])
    atoms = calc.get_atoms()
    pos, cell = atoms.positions, atoms.cell.array
    labels = basis_labels(calc)
    atom_of = np.repeat(np.arange(len(atoms)), [sum(2 * bf.l + 1 for bf in s.basis.bf_j) for s in calc.setups])
    if with_soc:                                   # the spinor basis: the orbitals up, then down
        atom_of = np.concatenate([atom_of, atom_of])
        n = 2 * n
    rc_atom = np.array([max(bf.rc for bf in s.basis.bf_j) for s in calc.setups]) * 0.529177210903
    nb = n * nspin
    n0 = n // 2 if with_soc else n                 # orbitals per spin (S0 and the checks)
    out, alias, S0R = {}, 0.0, {}
    for Rg in itertools.product(*[range(int(x)) for x in N]):
        Rg = np.array(Rg)
        ph = np.exp(-2j * np.pi * kfrac @ Rg)
        h = np.einsum("k,ksij->sij", ph, Hs) / len(keys)
        s = np.einsum("k,kij->ij", ph, Ss) / len(keys)
        s0 = np.einsum("k,kij->ij", ph, S0s) / len(keys)
        for a in range(len(atoms)):
            for b in range(len(atoms)):
                cands = [Rg + np.array(sh) * N for sh in itertools.product((-1, 0), repeat=3)]
                d = [np.linalg.norm(pos[b] + c @ cell - pos[a]) for c in cands]
                i = int(np.argmin(d))
                R = tuple(int(x) for x in cands[i])
                ma, mb = atom_of == a, atom_of == b
                blk_s = s[np.ix_(ma, mb)]
                if d[i] >= rc_atom[a] + rc_atom[b]:                # beyond the range: should vanish
                    alias = max(alias, float(np.abs(blk_s).max()))
                    continue
                if R not in out:
                    out[R] = (np.zeros((nb, nb), complex), np.zeros((nb, nb), complex))
                    S0R[R] = np.zeros((n0, n0), complex)
                S0R[R][np.ix_(ma[:n0], mb[:n0])] = s0[:n0, :n0][np.ix_(ma[:n0], mb[:n0])]
                H, S = out[R]
                for sp in range(nspin):
                    o = sp * n
                    H[np.ix_(o + np.nonzero(ma)[0], o + np.nonzero(mb)[0])] = h[sp][np.ix_(ma, mb)]
                    S[np.ix_(o + np.nonzero(ma)[0], o + np.nonzero(mb)[0])] = blk_s
    im = max(max(0.0 if with_soc else np.abs(H.imag).max(), np.abs(S.imag).max()) for H, S in out.values())
    if im > 1e-6:
        print(f"WARNING: H(R), S(R) have an imaginary part up to {im:.1e}", file=sys.stderr)
    cells = {R: ((H if with_soc else H.real), S.real)
             for R, (H, S) in sorted(out.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0]))}
    S0 = {R: v.real for R, v in S0R.items()}
    paw = dict(P_kaMi=P_kaMi, ibz=ibz, N=N) if P_kaMi else None
    return cells, N, alias, labels, S0, paw


# ------------------------------------------------------------------ basis functions (--rmatrix, --formfactor)
BOHR = 0.529177210903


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
    """the LCAO basis functions of one atom (Angstrom units): the radial functions of its basis
    (phit_g on the radial grid, used by GPAW as they are: not normalized) times the real harmonics
    m = -l..l; rc the largest cutoff"""

    def __init__(self, basis):
        from scipy.interpolate import CubicSpline
        r = basis.rgd.r_g
        self.parts = []
        for bf in basis.bf_j:
            n = len(bf.phit_g)
            self.parts.append((bf.l, bf.rc * BOHR, CubicSpline(r[:n] * BOHR, bf.phit_g * BOHR ** -1.5)))
        self.rc = max(rc for _, rc, _ in self.parts)
        self.norb = sum(2 * l + 1 for l, _, _ in self.parts)

    def values(self, v):
        d = np.linalg.norm(v, axis=1)
        u = v / np.maximum(d, 1e-12)[:, None]
        out = []
        for l, rc, sp in self.parts:
            R = np.where(d < rc, sp(np.minimum(d, rc)), 0.0)
            out.append(R[None, :] * ylm_real(l, u))
        return np.concatenate(out)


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


def position_matrix(atoms, sites, cells, h=1.0, n=10):
    """X[R] = <i,0| r |j,R> (A, absolute) and the overlap of the same quadrature, for the atom pairs
    whose block of GPAW's S(R) is non-zero"""
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    xyz, cell = atoms.positions, atoms.cell.array
    X, Sq = {}, {}
    for R, (_, S) in cells.items():
        Xr, Sr = np.zeros((no, no, 3)), np.zeros((no, no))
        for a, A in enumerate(xyz):
            ia = slice(first[a], first[a + 1])
            for b, B0 in enumerate(xyz):
                ib = slice(first[b], first[b + 1])
                if not np.any(S[ia, ib]):
                    continue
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


def paw_position_correction(calc, paw, cells, S0):
    """the PAW correction of <Phi_M,0| r |Phi_N,R>:  sum_a,T Q_aM(T)^* [tau_a(T) dO_a + D_a] Q_aN(T - R),
    Q_aM(T) = <p_a(T)|Phi_M(0)> from the projections P_aMi(k) of GPAW (mesh completed by time reversal,
    Fourier transformed, shortest image per projector-orbital pair), D_a,c = sqrt(4 pi/3) Delta_iiL
    (L = 1, 2, 3 for y, z, x: the dipole of the all-electron minus pseudo partial waves). The phase
    convention of the transform is the one for which the same sum with dO alone reproduces S - S0
    (GPAW's overlap correction); returns ({R: correction (n, n, 3)} in A, the largest |dS| error)"""
    import itertools as it
    atoms = calc.get_atoms()
    pos, cell = atoms.positions, atoms.cell.array
    N, ibz = paw["N"], paw["ibz"]
    Pk = {}
    for k, kc in enumerate(ibz):
        for sgn, f in ((1, lambda x: x), (-1, np.conj)):
            key = tuple(int(x) for x in np.round(np.mod(sgn * kc * N, N)) % N)
            Pk.setdefault(key, {a: f(P) for a, P in paw["P_kaMi"][k].items()})
    keys = list(Pk)
    kfrac = np.array(keys) / N
    setups = calc.setups
    natom = len(atoms)
    nb_atom = [sum(2 * bf.l + 1 for bf in s_.basis.bf_j) for s_ in setups]
    atom_of = np.repeat(np.arange(natom), nb_atom)
    n = len(atom_of)
    rc_orb = np.array([max(bf.rc for bf in s_.basis.bf_j) for s_ in setups]) * BOHR
    rc_prj = np.array([max(pt.get_cutoff() for pt in s_.pt_j) if hasattr(s_, "pt_j") else 1.2 * max(s_.rcut_j)
                       for s_ in setups]) * BOHR
    dO = [np.asarray(s_.dO_ii) for s_ in setups]
    Dip = []
    for s_ in setups:
        DL = np.asarray(s_.Delta_iiL)
        Dip.append(np.sqrt(4 * np.pi / 3) * np.stack([DL[:, :, 3], DL[:, :, 1], DL[:, :, 2]], axis=-1) * BOHR)
    best = None
    for sign in (-1, 1):
        Q = {}                                   # (a, T) -> (n, ni) = <p_a(T)|Phi_M(0)>
        for Tg in it.product(*[range(int(x)) for x in N]):
            Tg = np.array(Tg)
            ph = np.exp(sign * 2j * np.pi * kfrac @ Tg) / len(keys)
            for a in range(natom):
                q = sum(ph[i] * Pk[key][a] for i, key in enumerate(keys))      # (n, ni)
                for b in range(natom):           # orbitals of atom b: the shortest image of p_a relative to b
                    cands = [Tg + np.array(sh) * N for sh in it.product((-1, 0), repeat=3)]
                    d = [np.linalg.norm(pos[a] + c @ cell - pos[b]) for c in cands]
                    i = int(np.argmin(d))
                    if d[i] >= rc_orb[b] + rc_prj[a]:
                        continue
                    T = tuple(int(x) for x in cands[i])
                    Q.setdefault((a, T), np.zeros((n, q.shape[1]), complex))[atom_of == b] = q[atom_of == b]
        err = 0.0
        for R in cells:
            dS = np.zeros((n, n), complex)
            for (a, T), q in Q.items():
                q2 = Q.get((a, tuple(np.array(T) - np.array(R))))
                if q2 is not None:
                    dS += q.conj() @ dO[a] @ q2.T
            err = max(err, float(np.abs(dS.real - (cells[R][1][:n, :n] - S0[R])).max()))
        if best is None or err < best[0]:
            best = (err, sign, Q)
    err, sign, Q = best
    corr = {}
    for R in cells:
        C = np.zeros((n, n, 3), complex)
        for (a, T), q in Q.items():
            q2 = Q.get((a, tuple(np.array(T) - np.array(R))))
            if q2 is None:
                continue
            tau = pos[a] + np.array(T) @ cell
            for c in range(3):
                C[:, :, c] += q.conj() @ (tau[c] * dO[a] + Dip[a][:, :, c]) @ q2.T
        corr[R] = C.real
    return corr, err


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"gpaw2wtb.py: <m,0|r|n,R> (Angstrom) of the GPAW LCAO basis of {source}\n")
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
# Copied verbatim from the confined-orbital part of wtb_formfactor.py (as in siesta2wtb.py and the
# other interfaces; if the algorithm changes there, change it here too). F_mn(R; Q) = <m,0|
# exp(iQ.r) |n,R>, r from the origin of the lattice; Q: the BSE mesh (shortest images, as
# bse_q_images of WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= ff_ecut; a real-space grid over
# the intersection of the spheres of the two atoms (the radial functions vanish beyond rc). File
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


def formfactor_file(path, atoms, sites, cells, kind, mesh, ecut, spacing, yes):
    """Writes <name>-<TYPE>_ff.bin (the same F on both spin blocks for SP); returns the grid and the
    largest |F(R; 0) - S(GPAW)| over the R of both"""
    nspin = 1 if kind == "NP" else 2
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    cell, xyz = atoms.cell.array, atoms.positions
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
            for sym, p, l, m, _ in labels:
                b += 1
                f.write(f"{b}   {sym}   {p[0]:.8f}   {p[1]:.8f}   {p[2]:.8f}   {l}   {m}   {spin}   "
                        f"{orbital_name(l, m)}\n")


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


def export(calc, outdir=".", name="gpaw", efermi=None, alias_tol=1e-6, rmatrix=False, formfactor=None,
           ff_ecut=100.0, ff_spacing=0.15, yes=False, paw_correction=False, soc=False, fmt="text", ff_only=False,
           orbitals=False, orbitals_only=False):
    """Writes the files for a converged LCAO calculation (see the module docstring); returns
    {R: (H(R) - E_F S(R) in eV, S(R))}"""
    if ff_only:                 # only the *_ff.bin reaches outdir
        if formfactor is None:
            raise SystemExit("ff_only needs formfactor=(NGX, NGY, NGZ)")
        outdir, rmatrix, fmt = ff_only_dir(outdir), False, "binary"
    if orbitals_only:           # only the *_orb.npz reaches outdir
        outdir, orbitals, rmatrix, formfactor, fmt = ff_only_dir(outdir), True, False, None, "binary"
    from gpaw.mpi import world
    cells, N, alias, labels, S0, paw = real_space(calc, with_soc=soc)
    if world.rank != 0:
        return cells
    nspin = calc.get_number_of_spins()
    kind = "SOC" if soc else ("NP" if nspin == 1 else "SP")
    ef = efermi if efermi is not None else calc.get_fermi_level()
    cells = {R: (H - ef * S, S) for R, (H, S) in cells.items()}
    cell = calc.get_atoms().cell.array
    print(f"gpaw2wtb: {kind}, {len(calc.get_atoms())} atoms, {len(labels)} orbitals"
          f"{' x 2 spins' if kind != 'NP' else ''}{' (spin-orbit of the PAW spheres added)' if soc else ''}, k mesh {N[0]}x{N[1]}x{N[2]}, {len(cells)} R vectors; "
          f"E_F = {ef:.6f} eV; file holds H - E_F S; aliasing (|S| beyond rc_a + rc_b) = {alias:.1e}")
    if alias > alias_tol:
        print(f"WARNING: the k mesh {N.tolist()} does not cover the range of the basis (aliasing "
              f"{alias:.1e}): H(R) is inexact; use a denser k mesh", file=sys.stderr)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    tb = out / f"{name}-{kind}.dat"
    tb, _layout = write_tb_file(tb, kind, cell, cells, fmt)
    write_basis(out / f"basis_set-{kind}", labels, (0,) if kind == "NP" else (1, -1))
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {_layout}), {out / f'basis_set-{kind}'}")
    if rmatrix or orbitals or formfactor is not None:
        atoms = calc.get_atoms()
        sites = [Species(setup.basis) for setup in calc.setups]
        n = sum(s.norb for s in sites)
    if orbitals:
        write_orbitals(out / f"{name}-{kind}_orb.npz", cell, kind, out / f"basis_set-{kind}",
                       [(p, s.rc, s.values, s.norb) for p, s in zip(atoms.positions, sites)])
    if rmatrix:
        X, Sq = position_matrix(atoms, sites, cells)
        dS = max(np.abs(Sq[R] - S0[R]).max() for R in cells if R in Sq)
        what = "pseudo basis functions, no PAW correction"
        if paw_correction:
            if paw is None:
                raise SystemExit("--paw-correction: the projections P_aMi are not available (new GPAW API only)")
            if soc:
                raise SystemExit("--paw-correction is not implemented with --soc")
            corr, perr = paw_position_correction(calc, paw, cells, S0)
            X = {R: X[R] + corr[R] for R in X}
            what = f"with the PAW correction (its overlap part reproduces S - S0 to {perr:.1e})"
        rfile = out / f"{name}-{kind}_r.dat"
        write_rmatrix(rfile, X, 1 if kind == "NP" else 2, atoms.get_chemical_formula())
        print(f"written: {rfile} (BSE_CENTER_FILE; {what}); "
              f"max |S(quadrature) - S0(GPAW)| = {dS:.1e}")
    if formfactor is not None:
        ffile = out / f"{name}-{kind}_ff.bin"
        if paw_correction:
            print("note: --paw-correction applies to --rmatrix only; the form factors are those of the pseudo "
                  "basis functions", file=sys.stderr)
        cells0 = {R: (None, np.kron(np.eye(1 if kind == "NP" else 2), S0[R])) for R in cells}
        grid, dS = formfactor_file(ffile, atoms, sites, cells0, kind, tuple(formfactor), ff_ecut, ff_spacing, yes)
        print(f"written: {ffile} (BSE_FF_FILE; grid {grid.M[0]}x{grid.M[1]}x{grid.M[2]} per cell; pseudo basis "
              f"functions, no PAW correction); max |F(R;0) - S0(GPAW)| = {dS:.1e}")
    ff_only_finish()
    return cells


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gpw", help="the .gpw file of an LCAO run")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="gpaw", help="prefix of the TB file [gpaw]")
    ap.add_argument("--efermi", type=float, default=None, help="energy zero in eV [the Fermi level of the run]")
    ap.add_argument("--rmatrix", action="store_true", help="also write <name>-<TYPE>_r.dat (quadrature)")
    ap.add_argument("--formfactor", action="store_true", help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis "
                         "(BSE_FF_FILE, on a real-space grid; needs --mesh)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"), help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0, help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=0.15, help="--formfactor: grid spacing, A [0.15]")
    ap.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")
    ap.add_argument("--paw-correction", action="store_true",
                    help="--rmatrix: add the PAW correction (atomic dipoles and dO of each projector) to the "
                         "position matrix of the pseudo basis functions [off]")
    ap.add_argument("--soc", action="store_true",
                    help="add GPAW's spin-orbit coupling (the PAW-sphere term of gpaw.spinorbit, on the LCAO basis "
                         "through the projections) to the scalar H of a spin-unpolarized run and write a SOC file "
                         "(2n x 2n, spin up block first) [off]")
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
    from gpaw import GPAW
    calc = GPAW(a.gpw, txt=None)
    export(calc, a.outdir, a.name, a.efermi, rmatrix=a.rmatrix, formfactor=a.mesh if a.formfactor else None,
           ff_ecut=a.ff_ecut, ff_spacing=a.ff_spacing, yes=a.yes, paw_correction=a.paw_correction, soc=a.soc, fmt=a.format, ff_only=a.ff_only,
           orbitals=a.orbitals, orbitals_only=a.orbitals_only)


if __name__ == "__main__":
    main()
