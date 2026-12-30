#!/usr/bin/env python3
"""
paoflow2wtb.py: the PAOFLOW tight-binding Hamiltonian of a Quantum ESPRESSO
run, written as WanTiBEXOS input.

    python3 paoflow2wtb.py prefix.save [--configuration minimal] [--basispath DIR]
                           [--pthr 0.95] [--shift auto] [--shift-type 1]
                           [--efermi E] [--seedname paoflow] [--npool 1]
                           [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100]
                            [--ff-spacing A] [--ff-tail 1e-3] [--yes]]
    mpirun -np N python3 paoflow2wtb.py ...      (PAOFLOW's own MPI parallelism)

prefix.save is the save directory of a pw.x run on a Monkhorst-Pack grid.
PAOFLOW projects the Kohn-Sham states on its pseudo-atomic orbitals
(PAOFLOW.projections: --configuration, --basispath), keeps the states that
project well (PAOFLOW.projectability: --pthr, and --shift, the energy eta in
eV above the Fermi level from which the Hamiltonian is filtered, or auto)
and builds H(k) on the grid in the Loewdin-orthonormalised basis
(PAOFLOW.pao_hamiltonian: --shift-type). The script turns H(k) into H(R)
and writes the same model for both tight-binding readers of WanTiBEXOS, in
the current directory:

    DFT= "W"   <seedname>-NP.dat  WanTiBEXOS header + Wannier90 hr.dat
                                  (-SOC.dat for a fully relativistic run)
               <seedname>_r.dat   Wannier90 position matrix with the orbital
                                  centres (the atomic positions) on the R = 0
                                  diagonal and nothing else: BSE_CENTER_FILE
    DFT= "S"   tb-NP.dat          the layout of siesta2wtb.py, S(R) = 1
                                  (tb-SOC.dat)
               basis_set-NP       (basis_set-SOC) the orbitals: centre, species, l m in the
                                  convention of every interface, name
    <seedname>-info.txt           the orbitals and the checks below
    <seedname>_ff.bin             with --formfactor: the form factors
                                  <m,0|exp(iQ.r)|n,R> of the Loewdin orbitals
                                  (see compute below), for the direct
                                  term of the BSE on the k mesh --mesh and the
                                  exchange term up to --ff-ecut eV

The Loewdin orbitals are the real-space form of PAOFLOW's orthonormalised
atomic Bloch sums at the k-points of its grid (calc_atwfc_k, ortho_atwfc_k,
on the wavefunction cutoff of the pw.x run): |m,0> = N^-1/2 sum_k |m k>, one
FFT per orbital over the supercell of the grid, on enough points per cell
for the whole G sphere of a pair and the largest Q (--ff-spacing can refine
it). The radius of an orbital is where the Loewdin orbital itself has less
than --ff-tail of its norm outside, on the supercell where it is built: the
pairs closer than the sum of their radii make the lattice vectors of the
file, each integrated over the box around both spheres. The Loewdin orbitals
reach further than the pseudo-atomic orbitals they are made of (for the
box-state bases standard and extended, up to 11% of the norm lies outside
the radius of the pseudo-atomic orbital), so these give only a first, smaller
estimate of the file size, printed (and above 1 GB confirmed) before PAOFLOW
starts; the size from the Loewdin radii is printed, and above 1 GB confirmed
again when it grew, before the integrals. --yes skips both questions.

PAOFLOW's Bloch sums carry the structure factor exp(-i(k+G).tau_m) of QE's
atomic wavefunctions, so H_mn(k) = sum_R exp(+ik.R) H_mn(R) with
H_mn(R) = <m,0|H|n,R>, and H(R) = (1/N) sum_k exp(-ik.R) H(k) on the grid of
N k-points, modulo the grid's supercell (PAOFLOW's own HRs = ifftn(Hks) is H
at -R). Each H_mn(R) is put at the supercell images R + T with the shortest
|R + T + tau_n - tau_m|, split equally between ties, as Wannier90's
use_ws_distance does for each pair: H(k) on the grid does not change, and
between the grid points it is the minimal-image interpolation.

Energies are PAOFLOW's: eV, zero at the Fermi level of the DFT run. The
Fermi level written in the files is mid-gap on the grid for an insulator
and 0 otherwise (--efermi overrides it); the scissor line is 0.

Spin: unpolarized runs (NP) and fully relativistic runs (SOC: noncolin,
lspinorb and FR pseudopotentials; PAOFLOW reads dftSO from the XML).
Collinear spin-polarized runs (nspin = 2) are not supported. In a fully
relativistic run PAOFLOW's orbitals are the spinors |j, m_j> of the
pseudo-atomic wavefunctions of each (n, l, j) channel; the script rotates
H(k) to the real harmonics of QE times spin, all the orbitals spin up and
then the same orbitals spin down (s, p, d and f shells), with the matrix of
the spinors PAOFLOW actually builds (calc_ylmg_so; see j_to_lm below).
PAOFLOW's own j_to_lm_hamiltonian (3.0.0) is not used: its Clebsch-Gordan
signs differ from those spinors, and its "lm" orbitals mix the spin between
shells (the bands are the same, the spin character is not). The files
are then <seedname>-SOC.dat, tb-SOC.dat, basis_set-SOC (spin 1, then -1) and
basis_set-SOC-W (alternating spin, for <seedname>-SOC.dat);
tb-SOC.dat (DFT= "S") keeps the spin blocks, <seedname>-SOC.dat and
<seedname>_r.dat (DFT= "W") alternate the spin of each orbital (orbital 1
up, orbital 1 down, ...), the order of Wannier90's spinor models, which
wtb.x assumes for DFT= "W" in its spin operators. The info file prints
time-reversal checks of the spin blocks. With --formfactor the form
factors are those of the spinor orbitals (both components), 2n orbitals in
the order of tb-SOC.dat: use the file with tb-SOC.dat (DFT= "S"). PAOFLOW's projected model breaks
time reversal slightly (Kramers pairs split by some meV in MoS2): for a
non-magnetic run the script imposes it, H(R) -> (H + T H T^-1)/2 with
T = -i sigma_y K (real orbitals: H_uu <-> H_dd*, H_ud <-> -H_du*), and
prints the change (--no-tr-sym keeps H as it is; magnetic runs are never
symmetrized).

Non-orthogonal model (--nonortho): PAOFLOW's model lives in the Loewdin
orbitals |w> = |phi> S^-1/2 of its pseudo-atomic orbitals (PAO) |phi>, with
S_ij(k) = <phi_i k|phi_j k> (ortho_atwfc_k). With --nonortho the DFT= "S" file
tb-<TYPE> holds the model in the PAO themselves, H_PAO(k) = S^1/2 H(k) S^1/2,
and the overlap S(R) of the PAO (Fourier transform of S(k) from calc_atwfc_k
on the grid, minimal images as H; its real part, and for SOC its
spin-independent part Re (S_uu + S_dd)/2 (x) 1, H_PAO built with that same S).
On the grid the bands are PAOFLOW's; off the grid the PAO model interpolates
differently (in MoS2 the valence is closer to pw.x: 0.021 against 0.036 eV).
The DFT= "W" file stays orthogonal. --formfactor gives then the form
factors of the PAO (F(R; 0) = S(R) of the file; with SOC F_spatial (x) 1).

Tested with PAOFLOW 3.0.0 and Quantum ESPRESSO 7.4 and 7.6.
"""
import argparse
import os
import sys

import struct
import numpy as np

BOHR_A = 0.529177210903
TWO_PI = 2.0 * np.pi


def ws_fold(HRbox, nk, lat, tau, tol=1e-5):
    """Split every H_mn(R) over the minimal images of R + tau_n - tau_m.

    HRbox: (nawf, nawf, nk1, nk2, nk3), R in the box [0, nk); lat: rows a1,
    a2, a3 (A); tau: (nawf, 3) orbital centres (A). Returns the lattice
    vectors (nR, 3), H(R) (nR, nawf, nawf) and the image count of every
    (m, n, R) of the box.
    """
    nk = np.asarray(nk)
    nawf = HRbox.shape[0]
    rng = [range(-2, 3) if n > 1 else range(0, 1) for n in nk]
    T = np.array([(a, b, c) for a in rng[0] for b in rng[1] for c in rng[2]])
    dtau = tau[None, :, :] - tau[:, None, :]           # tau_n - tau_m, (m, n, 3)
    out = {}
    nimg = np.zeros((nawf, nawf) + tuple(nk), dtype=int)
    for r in np.ndindex(*nk):
        Rc = np.array(r)[None, :] + T * nk[None, :]    # candidate images
        vec = (Rc @ lat)[:, None, None, :] + dtau[None, :, :, :]
        d = np.linalg.norm(vec, axis=-1)               # (nT, m, n)
        ties = d <= d.min(axis=0)[None] + tol
        cnt = ties.sum(axis=0)
        nimg[(slice(None), slice(None)) + r] = cnt
        h = HRbox[(slice(None), slice(None)) + r]
        for it in np.nonzero(ties.any(axis=(1, 2)))[0]:
            key = tuple(int(v) for v in Rc[it])
            out.setdefault(key, np.zeros((nawf, nawf), dtype=complex))
            out[key] += ties[it] / cnt * h
    keys = sorted(out, key=lambda R: (abs(R[0]) + abs(R[1]) + abs(R[2]), R))
    return np.array(keys, dtype=int), np.array([out[k] for k in keys]), nimg


def hr_to_hk(R, HR, kcrys):
    """H(k) = sum_R exp(+2 pi i k.R) H(R) at crystal k-points, (nk, nawf, nawf)"""
    ph = np.exp(1j * TWO_PI * (np.asarray(kcrys) @ R.T))
    return np.einsum("kr,rmn->kmn", ph, HR)


def _lat_lines(lat):
    return "".join("{:16.10f} {:16.10f} {:16.10f}\n".format(*v) for v in lat)


def write_w90(path, R, HR, lat, efermi, header, kind="NP"):
    """DFT= "W": NP or SOC, scissor, Fermi level, a1-a3 (A), then a Wannier90
    hr.dat (row index fastest, as Wannier90 writes it), degeneracies 1"""
    nR, nawf = len(R), HR.shape[1]
    with open(path, "w") as f:
        f.write("{}\n{:.6f}\n{:.6f}\n".format(kind, 0.0, efermi))
        f.write(_lat_lines(lat))
        f.write(header + "\n")
        f.write("{:12d}\n{:12d}\n".format(nawf, nR))
        for i in range(0, nR, 15):
            f.write("".join("{:5d}".format(1) for _ in range(min(15, nR - i))) + "\n")
        for r, h in zip(R, HR):
            for n in range(nawf):
                for m in range(nawf):
                    f.write("{:5d}{:5d}{:5d}{:5d}{:5d}{:16.9f}{:16.9f}\n".format(
                        r[0], r[1], r[2], m + 1, n + 1, h[m, n].real, h[m, n].imag))


def write_rdat(path, tau, header):
    """Wannier90 position matrix: the R = 0 block, the centres (A) on the
    diagonal; WanTiBEXOS takes the centres from it"""
    nawf = len(tau)
    with open(path, "w") as f:
        f.write(header + "\n")
        f.write("{:12d}\n{:12d}\n".format(nawf, 1))
        for n in range(nawf):
            for m in range(nawf):
                x = tau[m] if m == n else (0.0, 0.0, 0.0)
                f.write("{:5d}{:5d}{:5d}{:5d}{:5d}".format(0, 0, 0, m + 1, n + 1) +
                        "".join("{:16.10f}{:16.10f}".format(v, 0.0) for v in x) + "\n")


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


def write_tbnp(path, R, HR, lat, efermi, kind="NP", SR=None):
    """DFT= "S": the tb-NP.dat (or tb-SOC.dat) of siesta2wtb.py (R Cartesian
    in A, row index fastest); S(R) = SR (real), or S = 1 at R = 0 when SR is None"""
    nR, nawf = len(R), HR.shape[1]
    if SR is None:
        SR = np.array([np.eye(nawf) if not np.any(r) else np.zeros((nawf, nawf)) for r in R])
    with open(path, "w") as f:
        f.write("{}\n{:.6f}\n{:.6f}\n".format(kind, 0.0, efermi))
        f.write(_lat_lines(lat))
        f.write("{}\n{}\n".format(nawf, nR))
        f.write("#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
        for r, rc, h, sr in zip(R, R @ lat, HR, SR):
            for n in range(nawf):
                for m in range(nawf):
                    s = sr[m, n].real
                    f.write("{:.10f}   {:.10f}   {:.10f}   {}   {}   {:.9f}   {:.9f}   {:.9f}\n".format(
                        rc[0], rc[1], rc[2], m + 1, n + 1, h[m, n].real, h[m, n].imag, s))


# (l, m) of the basis_set in the convention of every interface (sisl/SIESTA, m = -l..l).
# PAOFLOW numbers the real harmonics as Quantum ESPRESSO does (calc_ylmg, lm = l^2 + m - 1),
# m = 1..2l+1: p: pz, -px, -py; d: dz2, -dxz, -dyz, dx2-y2, dxy; f: fz3, -fxz2, -fyz2,
# fz(x2-y2), fxyz, -fx(x2-3y2), -fy(3x2-y2). The minus signs (odd |m|, no Condon-Shortley
# phase) are taken out (qe_sign) of H, S and the form factors: the orbitals of the files are
# those named in basis_set.
QE_TO_LM = {(0, 1): (0, 0),
            (1, 1): (1, 0), (1, 2): (1, 1), (1, 3): (1, -1),
            (2, 1): (2, 0), (2, 2): (2, 1), (2, 3): (2, -1), (2, 4): (2, 2), (2, 5): (2, -2),
            (3, 1): (3, 0), (3, 2): (3, 1), (3, 3): (3, -1), (3, 4): (3, 2), (3, 5): (3, -2),
            (3, 6): (3, 3), (3, 7): (3, -3)}
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def qe_sign(orbitals):
    """+1 or -1 of each orbital of PAOFLOW against its name in basis_set"""
    return np.array([(-1.0) ** QE_TO_LM.get((o["l"], o["m"]), (0, 0))[1] for o in orbitals])


def write_basis_set(path, orbitals, spins=(0,), alternate=False):
    """basis_set-NP/-SOC: index, species, centre (A), l, m (sisl convention), spin, orbital name;
    spins (1, -1) for SOC: all the orbitals spin up, then all spin down (the order of tb-SOC.dat), or with
    alternate each orbital up, down (the order of <seedname>-SOC.dat)"""
    rows = [(o, s) for o in orbitals for s in spins] if alternate else [(o, s) for s in spins for o in orbitals]
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        for i, (o, spin) in enumerate(rows):
            l, m = QE_TO_LM.get((o["l"], o["m"]), (o["l"], o["m"]))
            name = ORBITAL_NAME.get((l, m), "l{}m{}".format(o["l"], o["m"]))
            f.write("{}   {}   {:.10f}   {:.10f}   {:.10f}   {}   {}   {}   {}\n".format(
                i + 1, o["species"], o["tau"][0], o["tau"][1], o["tau"][2], l, m, spin, name))


###############################################################################
# --formfactor: form factors of the Loewdin orbitals (from wtb_formfactor.py,
# the part for orbitals known on one whole period of the grid, with tails)
#
#   F_mn(R; Q) = <m,0| exp(iQ.r) |n,R> = int w_m(r)^* exp(iQ.r) w_n(r - R) d^3r,
#
# r measured from the origin of the lattice (the frame of the orbital centres),
# so that the Bloch states of the model have the exact pair densities
# <c k|exp(iQ.r)|c' k'> = sum_mn c_m(k)^* c'_n(k') sum_R exp(ik'.R) F_mn(R; Q),
# Q = k - k' + G (F_mn(R; 0) is the overlap, delta_mn delta_R0). Two sets of Q:
#   * direct term: every mesh vector q = (i/N1, j/N2, l/N3) of the BSE mesh
#     (--mesh) as its shortest images q - G, as bse_q_images of WanTiBEXOS
#     chooses them (ties within 1e-4);
#   * exchange term (local fields): the G != 0 with hbar^2 G^2/2m <= --ff-ecut.
# The integrals are sums over a real-space grid aligned with the lattice
# vectors, where exp(iQ.r) separates in crystal coordinates (three successive
# one-dimensional sums per pair of atoms), over the box around both spheres, so
# that the tail of each orbital is kept where the other is large. R is kept
# when some pair of orbitals is closer than the sum of their radii; the file
# size is known from that before anything is computed.
#
# File <seedname>_ff.bin, little-endian stream (Fortran access='stream'):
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

    def box(self, centre, radius, maxwidth=None):
        """the index box (lo, shape) of grid points of the sphere around centre;
        maxwidth: at most that many points along a_i (one period of an
        orbital that is periodic along a_i), centred on the centre"""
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
    """the orbitals of one centre with one radius, on one whole period D of
    the grid (the supercell of the k grid): full (n, D1, D2, D3). They have
    tails beyond the radius: a pair is integrated over the box around both
    spheres (see compute)."""

    def __init__(self, index, centre, radius, full):
        self.index = list(index)
        self.centre = np.asarray(centre, float)
        self.radius = float(radius)
        self.full = full
        self.period = np.array(full.shape[1:])

    def on(self, lo, shape):
        """the values on the box (lo, shape), periodic"""
        ix = [(lo[i] + np.arange(shape[i])) % self.period[i] for i in range(3)]
        return self.full[:, ix[0][:, None, None], ix[1][None, :, None], ix[2][None, None, :]]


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


def compute(writer, grid, groups, R, Qsets, add=False):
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
                        if add:            # another spinor component of the same orbitals
                            writer.F[c0:c0 + f.shape[0], iR, Bg.index, m] += f
                        else:
                            writer.F[c0:c0 + f.shape[0], iR, Bg.index, m] = f
                npair += 1
    return npair

###############################################################################

def gsphere(kbohr, bg, ecut):
    """Miller indices (3, npw) of |k+G|^2 <= ecut (Ry, bohr), bg columns b_i"""
    nmax = int(np.ceil(np.sqrt(ecut) / np.min(np.linalg.norm(bg, axis=0)))) + 3
    r = np.arange(-nmax, nmax + 1)
    h = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1)
    kg = h.T @ bg.T + kbohr
    return h[:, np.sum(kg * kg, axis=1) <= ecut]


def basis_records(pf, a):
    """the basis records PAOFLOW.projections will build, without projecting"""
    from PAOFLOW.projection.do_atwfc_proj import build_aewfc_basis, build_pswfc_basis_all
    arry, attr = pf.data_controller.data_dicts()
    if a.configuration in (None, "minimal"):
        return build_pswfc_basis_all(pf.data_controller)[0]
    from PAOFLOW.inputs.basis_presets import resolve_configuration
    if a.basispath is not None:
        attr["basispath"] = os.path.join(a.basispath, "")
    arry["configuration"] = resolve_configuration(pf.data_controller, a.configuration)
    return build_aewfc_basis(pf.data_controller)[0]


def orbital_radius(rec, tail):
    """radius (A) outside which the radial function r R(r) of the record has
    less than tail of its norm"""
    r, w = np.asarray(rec["r"], float), np.asarray(rec["wfc"], float)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] ** 2 + w[:-1] ** 2) * np.diff(r))])
    return float(r[np.argmax(1.0 - cum / cum[-1] < tail)]) * BOHR_A


def loewdin_radii(full, grid, nk, centre, tail, width=0.01):
    if isinstance(full, (list, tuple)):              # spinor components: |w|^2 = sum of the components
        return _radii(full, grid, nk, centre, tail, width)
    return _radii([full], grid, nk, centre, tail, width)


def _radii(fulls, grid, nk, centre, tail, width):
    """radius (A) of each orbital of full (the orbitals of one centre on the
    supercell of the k grid, where they are periodic) outside which it has less
    than tail of its norm: |w|^2 against the distance to the centre, the minimum
    image in the supercell, in bins of width"""
    full = fulls[0]
    D = np.array(full.shape[1:])
    fc = np.asarray(centre, float) @ np.linalg.inv(grid.lat)       # crystal coordinates
    f = []
    for i in range(3):
        x = np.arange(D[i]) / grid.M[i] - fc[i]
        f.append(x - nk[i] * np.round(x / nk[i]))
    x23 = f[1][:, None, None] * grid.lat[1] + f[2][None, :, None] * grid.lat[2]
    nb = int(0.5 * float(np.sum(nk * np.linalg.norm(grid.lat, axis=1))) / width) + 2
    hist = np.zeros((full.shape[0], nb))
    for i1 in range(D[0]):
        d = np.linalg.norm(x23 + f[0][i1] * grid.lat[0], axis=-1).ravel()
        b = np.minimum((d / width).astype(int), nb - 1)
        for j in range(full.shape[0]):
            for fu in fulls:
                hist[j] += np.bincount(b, weights=np.abs(fu[j, i1]).ravel() ** 2, minlength=nb)
    out = np.cumsum(hist[:, ::-1], axis=1)[:, ::-1]        # the norm from each bin outwards
    rad = np.empty(full.shape[0])
    for j in range(full.shape[0]):
        small = out[j] < tail * out[j, 0]
        rad[j] = width * (np.argmax(small) if small.any() else nb)
    return rad


def formfactor_setup(pf, a):
    """rank 0: the sets of the form-factor file and a first estimate of its
    size, with the radii of the pseudo-atomic orbitals, before projecting"""
    arry, attr = pf.data_controller.data_dicts()
    lat = np.asarray(arry["a_vectors"]) * attr["alat"] * BOHR_A
    recs = basis_records(pf, a)
    tau = np.array([np.asarray(b["tau"], float) * BOHR_A for b in recs])
    rad = np.array([orbital_radius(b, a.ff_tail) for b in recs])
    # no lattice vectors along a direction PAOFLOW's grid does not sample
    nk = (int(attr["nk1"]), int(attr["nk2"]), int(attr["nk3"]))
    R = lattice_vectors(lat, tau, rad, periodic=[n > 1 for n in nk])
    Qd, Qe = direct_q(lat, a.mesh), exchange_g(lat, a.ff_ecut)
    name = a.seedname + "_ff.bin"
    if a.formfactor:
        confirm_size(name, len(recs), len(R), len(Qd) + len(Qe), a.yes, len(Qd), len(Qe),
                     hint=", or raise --ff-tail")
    return {"name": name, "lat": lat, "tau": tau, "rad": rad, "R": R, "Qd": Qd, "Qe": Qe}


def save_orbitals(path, lat, tau, M, nk, centres, ns, spatial):
    """<seedname>_wf.bin for plot_exciton.py --orbitals, in the layout of wannier2wtb.py --ff-save (save_functions; the
    32 bytes of its digest are zero here): the orbitals of tb-<TYPE> (spinors: all spin up, then all spin down) on the
    supercell of the k mesh. spatial: the same function for both spins"""
    where = {m: (c, j) for c in centres for j, m in enumerate(c["orbs"])}
    n, half = len(tau), len(tau) // 2
    zero = np.zeros(tuple(np.asarray(M) * nk), "<c8")
    with open(path, "wb") as f:
        f.write(b"WTBWF001")
        np.array([n, ns, *nk, *M], "<i4").tofile(f)
        f.write(bytes(32))
        for x in (lat, tau, np.ones(n)):
            np.asarray(x, "<f8").tofile(f)
        for m in range(n):
            c, j = where[m % half if spatial else m]
            for s_ in range(ns):
                if spatial:
                    w = c["full"][0][j] if s_ == m // half else zero
                else:
                    w = c["full"][s_][j]
                w.astype("<c8", copy=False).tofile(f)
        size = f.tell()
    print("written: {} (plot_exciton.py --orbitals; {:.2f} GB)".format(path, size / 1e9), flush=True)


def formfactors(pf, a, ff, model=None):
    """rank 0: the orbitals of the model in real space and their form factors.

    The orbitals are those of the tight-binding files: PAOFLOW's Loewdin orbitals (default), or with --nonortho the
    pseudo-atomic orbitals themselves. For a fully relativistic run they are spinors in the lm x spin basis of the
    files (all spin up, then all spin down: the order of tb-SOC.dat, DFT= S); exp(iQ.r) does not act on the spin, so
    F_mn(R; Q) = sum_s <w_m,s,0| exp(iQ.r) |w_n,s,R>, the two spinor components integrated one after the other.
    With --nonortho and SOC the files use S = S_spatial (x) 1: the form factors are F_spatial (x) 1, with the
    spatial part of each lm orbital the average of its up component (spin-up orbital) and its down component
    (spin-down orbital), so that F(R; 0) is the S(R) of the file to the same order."""
    from PAOFLOW.projection.do_atwfc_proj import calc_atwfc_k, ortho_atwfc_k
    arry, attr = pf.data_controller.data_dicts()
    basis = arry["basis"]
    soc = bool(attr.get("dftSO", False))
    lat, rad = ff["lat"], ff["rad"]
    if soc:
        U, orbs = j_to_lm(basis)
        n = len(orbs)
        t1 = np.array([o["tau"] for o in orbs])
        tau = np.concatenate([t1, t1])                    # the 2n orbitals of the file
        rad = np.concatenate([np.full(n, float(np.max(ff["rad"])))] * 2)
    else:
        tau = ff["tau"]
        n = len(tau)
    spatial = soc and a.nonortho                          # F_spatial (x) 1
    nfun = n if (spatial or not soc) else 2 * n           # functions integrated
    ncomp = 2 if (soc and not spatial) else 1             # spinor components of each
    ftau = tau[:nfun]
    frad = np.asarray(rad, float)[:nfun]
    nk = np.array([int(attr["nk1"]), int(attr["nk2"]), int(attr["nk3"])])
    bg = np.asarray(arry["b_vectors"]).T * 2.0 * np.pi / attr["alat"]      # columns b_i, 1/bohr
    ecut = float(attr["ecutwfc"])
    # enough points for the G spheres of both orbitals of a pair and the largest
    # Q (then the sums have no aliasing); --ff-spacing can only refine that
    hmax = np.abs(gsphere(np.zeros(3), bg, ecut)).max(axis=1) + 1
    qmax = np.ceil(np.abs(np.vstack([ff["Qd"], ff["Qe"]])).max(axis=0)).astype(int)
    grid = Grid.with_spacing(lat, a.ff_spacing or 1e9, minimum=2 * hmax + qmax + 1)
    D = grid.M * nk
    # the Bloch sums of every k-point in one array (orthonormalised unless --nonortho; spinors rotated to lm x spin),
    # so that it is freed in one piece before the integrals; spheres: where the G sphere of each k-point lies on the
    # grid of the supercell
    ks = list(np.ndindex(*nk))
    kbs = [(np.array(idx, float) / nk) @ bg.T for idx in ks]
    mills = [gsphere(kb, bg, ecut) for kb in kbs]
    chi = np.zeros((len(ks), nfun, ncomp, max(mill.shape[1] for mill in mills)), dtype=complex)
    spheres = []
    for ik, (idx, kb, mill) in enumerate(zip(ks, kbs, mills)):
        npw = mill.shape[1]
        gk = {"xk": kb, "igwx": npw, "mill": mill, "bg": bg, "gamma_only": False}
        atw = calc_atwfc_k(basis, gk, soc)
        if not a.nonortho:
            atw = ortho_atwfc_k(atw)
        if soc:
            # |phi_lm> = sum_J conj(U)_{lm,J} |chi_J> (H_lm = U H_J U^dagger), components up (first npw) and down
            A = (U.conj() @ atw).reshape(2 * n, 2, npw)
            if spatial:
                chi[ik, :, 0, :npw] = 0.5 * (A[:n, 0] + A[n:, 1])
            else:
                chi[ik, :, :, :npw] = A
        else:
            chi[ik, :, 0, :npw] = atw * qe_sign([{"l": int(b["l"]), "m": int(b["m"])} for b in basis])[:, None]
        spheres.append(tuple((np.array(idx)[:, None] + nk[:, None] * mill) % D[:, None]))
    del mills
    norm = float(np.prod(D)) / (float(np.prod(nk)) * np.sqrt(abs(np.linalg.det(lat))))
    # atoms: orbitals with one centre share a box
    centres = []
    for m, t in enumerate(ftau):
        for c in centres:
            if np.linalg.norm(c["tau"] - t) < 1e-6:
                c["orbs"].append(m)
                break
        else:
            centres.append({"tau": t, "orbs": [m]})
    # each orbital (each spinor component) on one whole period of the grid (the supercell of PAOFLOW's k grid): its
    # tail is kept wherever the other orbital of a pair is large
    for c in centres:
        c["full"] = [np.zeros((len(c["orbs"]),) + tuple(D), dtype=np.complex64) for _ in range(ncomp)]
    C = np.zeros(tuple(D), dtype=complex)
    for s_ in range(ncomp):
        for m in range(nfun):
            C[...] = 0
            for ik, K in enumerate(spheres):
                C[K] = chi[ik, m, s_, :len(K[0])]
            w = np.fft.ifftn(C)
            w *= norm
            for c in centres:
                if m in c["orbs"]:
                    c["full"][s_][c["orbs"].index(m)] = w
            del w
    # the integrals need only the orbitals: the coefficients and the work array
    # (2 GB for the box-state bases) are freed before them
    del chi, spheres, C
    if a.orbitals:
        save_orbitals(a.seedname + "_wf.bin", lat, tau, grid.M, nk, centres, 2 if soc else 1, spatial)
        if not a.formfactor:
            return "--orbitals: no form factors"
    # the radii of the orbitals themselves, and with them the lattice vectors, the boxes and the size of the file
    for c in centres:
        frad[c["orbs"]] = loewdin_radii(c["full"], grid, nk, c["tau"], a.ff_tail)
        c["rad"] = float(frad[c["orbs"]].max())
    R = lattice_vectors(lat, ftau, frad, periodic=[x > 1 for x in nk])
    print("form factors: radii of the {} {:.2f}-{:.2f} A (pseudo-atomic orbitals "
          "{:.2f}-{:.2f} A), {} lattice vectors (first estimate {})".format(
              "pseudo-atomic orbitals" if a.nonortho else "Loewdin orbitals", frad.min(), frad.max(),
              ff["rad"].min(), ff["rad"].max(), len(R), len(ff["R"])), flush=True)
    confirm_size(ff["name"], len(tau), len(R), len(ff["Qd"]) + len(ff["Qe"]),
                 a.yes or len(R) <= len(ff["R"]), len(ff["Qd"]), len(ff["Qe"]),
                 hint=", or raise --ff-tail")
    ff["R"] = R
    kept = np.zeros(nfun)
    for c in centres:
        lo, shape = grid.box(c["tau"], c["rad"], maxwidth=D)
        ix = np.ix_(*[(lo[i] + np.arange(shape[i])) % D[i] for i in range(3)])
        for j, m in enumerate(c["orbs"]):
            nrm = sum(float(np.sum(np.abs(fu[j][ix]) ** 2)) for fu in c["full"]) * grid.dV
            tot = sum(float(np.sum(np.abs(fu[j]) ** 2)) for fu in c["full"]) * grid.dV
            kept[m] = nrm / tot
    Qc = np.vstack([ff["Qd"], ff["Qe"]])
    wr = FFWriter(ff["name"], lat, tau, R, Qc, len(ff["Qd"]), a.mesh, a.ff_ecut)
    for s_ in range(ncomp):
        groups = [Group(c["orbs"], c["tau"], c["rad"], full=c["full"][s_]) for c in centres]
        compute(wr, grid, groups, R, [(ff["Qd"], 0), (ff["Qe"], len(ff["Qd"]))], add=s_ > 0)
    if spatial:                                           # F_spatial (x) 1: the spin-down block
        for iq in range(len(Qc)):
            wr.F[iq, :, n:, n:] = wr.F[iq, :, :n, :n]
    wr.close()
    # F(R; 0) is the overlap of the orbitals: delta for the Loewdin orbitals, the S(R) of the tb file for --nonortho
    F = read_ff(ff["name"])
    iq0 = int(np.argmin(np.abs(ff["Qd"]).sum(axis=1)))
    F0 = np.asarray(F["F"][iq0], dtype=complex)           # (nR, n, m) = F(m, n): transpose to [m, n]
    ref = {}
    if a.nonortho and model is not None:
        ref = {tuple(r): sr for r, sr in zip(model["R"], model["SR"])}
    dS = 0.0
    for iR, Rv in enumerate(ff["R"]):
        if a.nonortho:
            want = ref.get(tuple(Rv), np.zeros((len(tau), len(tau))))
        else:
            want = np.eye(len(tau)) if not np.any(Rv) else np.zeros((len(tau), len(tau)))
        dS = max(dS, float(np.abs(F0[iR].T - want).max()))
    return ("form factors: {} written (BSE_FF_FILE{}; grid {}x{}x{} per cell); norm within the radii "
            "{:.6f}-{:.6f}; max |F(R;0) - {}| {:.1e}").format(
                ff["name"], ", with tb-SOC.dat (DFT= S): spin blocks" if soc else "", *grid.M, kept.min(),
                kept.max(), "S(R) of the tb file" if a.nonortho else "delta", dS)


# Fully relativistic runs: PAOFLOW's orbitals are the spinors of calc_ylmg_so (do_atwfc_proj.py), for each
# (n, l) shell the j = l - 1/2 states and then the j = l + 1/2 states, m_j ascending (assign_jm),
#   |j = l + 1/2, m_j> = sqrt((l + m_j + 1/2)/(2l+1)) Y(l, m_j - 1/2) up + sqrt((l - m_j + 1/2)/(2l+1)) Y(l, m_j + 1/2) dn
#   |j = l - 1/2, m_j> = sqrt((l - m_j + 1/2)/(2l+1)) Y(l, m_j - 1/2) up - sqrt((l + m_j + 1/2)/(2l+1)) Y(l, m_j + 1/2) dn
# with PAOFLOW's complex harmonics (calc_ylmg_complex_0) in terms of QE's real ones r_1..r_{2l+1}:
#   Y(l, 0) = r_1, Y(l, m) = (r_{2m} + i r_{2m+1})/sqrt2, Y(l, -m) = (-1)^m (r_{2m} - i r_{2m+1})/sqrt2 (m > 0).
# |chi_J> = sum_a C[a, J] |r_a sigma> gives H_lm = C H_J C^dagger. PAOFLOW's own j_to_lm_hamiltonian (3.0.0)
# uses other Clebsch-Gordan signs: its bands are right, but its "lm" orbitals mix the spin between shells
# (hoppings of ~1.7 eV in the spin-flip blocks of MoS2, against <= 0.02 eV with C).

def _ylm_complex(l):
    """PAOFLOW's complex harmonics Y(l, m), m = -l..l, as vectors over QE's real harmonics (m = 1..2l+1)"""
    e = np.eye(2 * l + 1)
    Y = {0: e[0].astype(complex)}
    for m in range(1, l + 1):
        Y[m] = (e[2 * m - 1] + 1j * e[2 * m]) / np.sqrt(2.0)
        Y[-m] = (-1) ** m * (e[2 * m - 1] - 1j * e[2 * m]) / np.sqrt(2.0)
    return Y


def j_shell_matrix(l):
    """C (2(2l+1) x 2(2l+1)): rows QE real harmonics spin up, then spin down; columns PAOFLOW's |j, m_j>"""
    n = 2 * l + 1
    Y = _ylm_complex(l)
    C = np.zeros((2 * n, 2 * n), dtype=complex)
    if l == 0:
        C[n:, 0], C[:n, 1] = Y[0], Y[0]                   # m_j = -1/2 (down), +1/2 (up)
        return C
    c = 0
    for j2 in (2 * l - 1, 2 * l + 1):
        for mj2 in range(-j2, j2 + 1, 2):
            mj = 0.5 * mj2
            mu, md = int(round(mj - 0.5)), int(round(mj + 0.5))
            if j2 == 2 * l + 1:
                cu, cd = np.sqrt((l + mj + 0.5) / n), np.sqrt((l - mj + 0.5) / n)
            else:
                cu, cd = np.sqrt((l - mj + 0.5) / n), -np.sqrt((l + mj + 0.5) / n)
            if abs(mu) <= l:
                C[:n, c] += cu * Y[mu]
            if abs(md) <= l:
                C[n:, c] += cd * Y[md]
            c += 1
    return C


def j_to_lm(basis):
    """the unitary U (H_lm = U H_J U^dagger) from PAOFLOW's spinor basis records to real harmonics in spin blocks
    (all the orbitals spin up, then the same orbitals spin down; with the signs of basis_set), and the lm orbitals (one spin)"""
    blocks, orbs, i = [], [], 0
    while i < len(basis):
        b = basis[i]
        l = int(b["l"])
        if l > 3:
            raise SystemExit("paoflow2wtb.py: l > 3 in the spinor basis")
        blocks.append(j_shell_matrix(l))
        for m in range(1, 2 * l + 2):
            orbs.append({"species": b["atom"], "label": b["label"], "l": l, "m": m,
                         "tau": np.asarray(b["tau"], dtype=float) * BOHR_A})
        i += 2 * (2 * l + 1)                              # both j of the (n, l) shell (assign_jm)
    n = len(orbs)
    U = np.zeros((2 * n, 2 * n), dtype=complex)
    o = 0
    for C in blocks:
        k = C.shape[0] // 2
        cols = slice(2 * o, 2 * o + 2 * k)
        U[o:o + k, cols] = C[:k]                         # spin up rows
        U[n + o:n + o + k, cols] = C[k:]                 # spin down rows
        o += k
    if np.abs(U.conj().T @ U - np.eye(2 * n)).max() > 1e-12:
        raise SystemExit("paoflow2wtb.py: the J -> lm matrix is not unitary")
    U *= np.tile(qe_sign(orbs), 2)[:, None]
    return U, orbs


def convert(pf, a, kdft):
    """rank 0: H(k) of the PAOFLOW run -> H(R) -> the files; kdft: the k-points of the DFT
    eigenvalues (Cartesian, 2 pi/alat), saved before pao_hamiltonian, which replaces arry["kpnts"]
    with the full grid when the pw.x run used symmetry (the eigenvalues stay on the IBZ)"""
    arry, attr = pf.data_controller.data_dicts()
    soc = bool(attr.get("dftSO", False))
    if int(attr["nspin"]) != 1:
        raise SystemExit("paoflow2wtb.py: collinear spin-polarized runs (nspin = 2) are not supported; "
                         "unpolarized (NP) and fully relativistic (SOC) runs are")
    kind = "SOC" if soc else "NP"
    lat = np.asarray(arry["a_vectors"]) * attr["alat"] * BOHR_A
    nk = (int(attr["nk1"]), int(attr["nk2"]), int(attr["nk3"]))
    Hk = np.asarray(arry["Hks"])[..., 0]                  # (nawf, nawf, nk1, nk2, nk3)
    nawf = Hk.shape[0]
    if soc:
        U, orbs = j_to_lm(arry["basis"])
        if U.shape[0] != nawf:
            raise SystemExit("paoflow2wtb.py: {} spinor orbitals in the basis, {} in the Hamiltonian".format(
                U.shape[0], nawf))
        Hk = np.einsum("ai,ij...,bj->ab...", U, Hk, U.conj(), optimize=True)
    else:
        orbs = [{"species": b["atom"], "label": b["label"], "l": int(b["l"]), "m": int(b["m"]),
                 "tau": np.asarray(b["tau"], dtype=float) * BOHR_A} for b in arry["basis"]]
        sgn = qe_sign(orbs)
        Hk = Hk * np.outer(sgn, sgn)[:, :, None, None, None]
    tau = np.array([o["tau"] for o in orbs])
    if soc:
        tau = np.concatenate([tau, tau])                  # spin up block, then spin down
    box = np.fft.fftn(Hk, axes=(2, 3, 4)) / float(np.prod(nk))
    R, HR, nimg = ws_fold(box, nk, lat, tau)

    # checks: H(k) on the grid, and the bands at the k-points of the DFT run
    kg = np.array([np.array(i) / np.array(nk) for i in np.ndindex(*nk)])
    Hg = np.transpose(Hk, (2, 3, 4, 0, 1)).reshape(-1, nawf, nawf)
    dH = float(np.abs(hr_to_hk(R, HR, kg) - Hg).max())
    trsym = None
    if soc:
        tr0 = soc_checks(R, HR)
        if attr.get("dftMAG", False) or a.no_tr_sym:
            why = "magnetic run" if attr.get("dftMAG", False) else "--no-tr-sym"
            trsym = "time reversal not imposed ({})".format(why)
        else:
            HR, dT = tr_symmetrize(HR)
            trsym = ("time reversal imposed: H(R) -> (H + T H T^-1)/2, T = -i sigma_y K; max change {:.2e} eV "
                     "(PAOFLOW's model breaks it by this much)".format(dT))
    Eg = np.linalg.eigvalsh(Hg)
    no = nonortho_model(pf, a, Hk, R, nk, lat, soc, U if soc else None, trsym is not None and "imposed" in trsym,
                        Eg) if a.nonortho else None
    kq = np.asarray(kdft) @ np.linalg.inv(np.asarray(arry["b_vectors"]))
    Eq = np.linalg.eigvalsh(hr_to_hk(R, HR, kq))
    Edft = np.asarray(arry["my_eigsmat"])[:, :, 0].T[:, :nawf]
    eta = float(attr["shift"])
    nocc = int(round(float(attr["nelec"]))) // (1 if soc else 2)
    dE = float(np.abs(Eq[:, :nocc] - Edft[:, :nocc]).max()) if 0 < nocc <= nawf else float("nan")
    gap = None
    if 0 < nocc < nawf and Eg[:, nocc].min() > Eg[:, nocc - 1].max() + 1e-3:
        gap = (float(Eg[:, nocc - 1].max()), float(Eg[:, nocc].min()))
    if a.efermi is not None:
        ef = a.efermi
    else:
        ef = 0.5 * (gap[0] + gap[1]) if gap else 0.0

    try:
        from importlib.metadata import version
        pver = version("PAOFLOW")
    except Exception:
        pver = "?"
    head = ("paoflow2wtb.py: PAOFLOW {}, basis {}, pthr {}, shift {:.4f} eV, {}x{}x{} grid, "
            "minimal images{}").format(pver, a.configuration, attr["pthr"], eta, *nk,
                                       ", spin-orbit (J -> lm)" if soc else "")
    # DFT= "S" (tb-SOC, basis_set-SOC): spin blocks, all up then all down (j_to_lm); DFT= "W" (<seedname>-SOC.dat, _r.dat): the spin of each orbital alternating (orbital 1 up,
    # orbital 1 down, ...), the order of Wannier90's spinor models, which wtb.x assumes for its spin operators
    perm = np.arange(nawf)
    if soc:
        perm = np.ravel(np.column_stack([np.arange(nawf // 2), np.arange(nawf // 2, nawf)]))
    write_w90("{}-{}.dat".format(a.seedname, kind), R, HR[:, perm][:, :, perm], lat, ef, head, kind)
    write_rdat(a.seedname + "_r.dat", tau[perm], head)
    tbname = tb_name("tb-{}.dat".format(kind), a.format)
    HRs, SRs = (HR, None) if no is None else (no["HR"], no["SR"])
    if a.format == "binary":
        eye = np.eye(HR.shape[1])
        if SRs is None:
            SRs = [eye if not np.any(r) else 0 * eye for r in R]
        write_tb_binary(tbname, kind, lat, [(r @ lat, h, sr) for r, h, sr in zip(R, HRs, SRs)], fermi=ef)
    else:
        write_tbnp(tbname, R, HRs, lat, ef, kind, SRs)
    write_basis_set("basis_set-" + kind, orbs, (1, -1) if soc else (0,))
    if soc:
        write_basis_set("basis_set-SOC-W", orbs, (1, -1), alternate=True)
    lines = [head, "save directory: {}".format(os.path.abspath(a.savedir)),
             "orbitals {}, lattice vectors {}, pairs split between images {}".format(
                 nawf, len(R), int((nimg > 1).sum())),
             "bands below the shift (bnd) {}, occupied bands {}".format(int(attr["bnd"]), nocc),
             "max |H(k) - PAOFLOW H(k)| on the grid: {:.2e} eV".format(dH),
             "max |E - E_DFT| of the occupied bands at the {} DFT k-points: {:.4f} eV".format(len(kq), dE),
             ("grid VBM {:.4f} eV, CBM {:.4f} eV".format(*gap) if gap else "no gap on the grid")
             + ", Fermi level in the files {:.6f} eV".format(ef),
             "", "# index species shell l m x y z (A)"]
    if no is not None:
        lines[-2:-2] = no["lines"]
    if soc:
        lines[-2:] = ["before: " + l for l in tr0[:1]] + [trsym] + soc_checks(R, HR) + ["", "# index species shell l m x y z (A)  (the lm orbitals of PAOFLOW: "
                                                  "all spin up, then the same spin down)"]
    lines += ["{:4d} {:3s} {:4s} {} {:2d} {:14.8f} {:14.8f} {:14.8f}".format(
        i + 1, o["species"], o["label"], o["l"], o["m"], *o["tau"]) for i, o in enumerate(orbs)]
    open(a.seedname + "-info.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[:7] + (no["lines"] if no is not None else []) +
                    ([l for l in lines if "SOC check" in l or l.startswith("time reversal")] if soc else [])))
    print("wrote {0}-{2}.dat {0}_r.dat (DFT= \"W\"{4}), {1} basis_set-{2} (DFT= \"S\"{3}), "
          "{0}-info.txt".format(a.seedname, tbname, kind, ", non-orthogonal PAO basis" if no is not None else "",
                                ", basis_set-SOC-W" if soc else ""))
    return {"R": R, "SR": None if no is None else no["SR"]}


def pao_overlap_k(arry, attr, kcrys, soc):
    """S_ij(k) = <phi_i k|phi_j k> of PAOFLOW's (non-orthogonalised) atomic Bloch sums at crystal k-points, from
    calc_atwfc_k on the wavefunction cutoff of the pw.x run: the overlap ortho_atwfc_k uses for its Loewdin
    orbitals; (nk, nawf, nawf)"""
    from PAOFLOW.projection.do_atwfc_proj import calc_atwfc_k
    bg = np.asarray(arry["b_vectors"]).T * 2.0 * np.pi / attr["alat"]      # columns b_i, 1/bohr
    ecut = float(attr["ecutwfc"])
    out = []
    for k in np.atleast_2d(kcrys):
        kb = np.asarray(k, float) @ bg.T
        mill = gsphere(kb, bg, ecut)
        gk = {"xk": kb, "igwx": mill.shape[1], "mill": mill, "bg": bg, "gamma_only": False}
        atw = calc_atwfc_k(arry["basis"], gk, soc)
        out.append(atw.conj() @ atw.T)
    return np.array(out)


def _sqrtm_h(S):
    w, v = np.linalg.eigh(S)
    if w.min() <= 0:
        raise SystemExit("paoflow2wtb.py: the overlap of the atomic orbitals is not positive definite")
    return (v * np.sqrt(w)) @ v.conj().T


def nonortho_model(pf, a, Hk, R, nk, lat, soc, U, trsym, Eg):
    """--nonortho: H(R), S(R) in PAOFLOW's pseudo-atomic orbitals (PAO) themselves.

    PAOFLOW's Loewdin orbitals are |w> = |phi> S^-1/2 (ortho_atwfc_k), so the Hamiltonian in the PAO is
    H_PAO(k) = S(k)^1/2 H(k) S(k)^1/2. WanTiBEXOS reads a real S(R): S(R) is the Fourier transform of S(k) on the
    grid (minimal images, as H), its real part (NP), or for SOC its spin-independent real part
    Re (S_uu + S_dd)/2 (x) 1 (PAOFLOW gives one state of each j = l + 1/2 shell the radial function of j = l - 1/2:
    the spinor overlap has a small part outside that, printed). H_PAO is built with this same S, so that the pair
    (H_PAO, S) has exactly the bands of PAOFLOW's model on the grid."""
    arry, attr = pf.data_controller.data_dicts()
    nawf, N = Hk.shape[0], int(np.prod(nk))
    kg = np.array([np.array(i) / np.array(nk) for i in np.ndindex(*nk)])
    Sg = pao_overlap_k(arry, attr, kg, soc)                          # (nk, nawf, nawf), J basis for SOC
    if soc:
        Sg = np.einsum("ai,kij,bj->kab", U, Sg, U.conj())
    else:
        sgn = qe_sign([{"l": int(b["l"]), "m": int(b["m"])} for b in arry["basis"]])
        Sg = Sg * np.outer(sgn, sgn)
    box = np.moveaxis(Sg.reshape(tuple(nk) + (nawf, nawf)), (3, 4), (0, 1))
    RS, SR0, _ = ws_fold(np.fft.fftn(box, axes=(2, 3, 4)) / float(N), nk, lat, _tau_of(R, nawf, arry, soc))
    _same_R(R, RS)
    if soc:
        n = nawf // 2
        sp = 0.5 * (SR0[:, :n, :n] + SR0[:, n:, n:]).real
        SR = np.zeros_like(SR0, dtype=float)
        SR[:, :n, :n], SR[:, n:, n:] = sp, sp
    else:
        SR = SR0.real
    dS = float(np.abs(SR0 - SR).max())
    # H_PAO(k) on the grid with the model's S(k)
    Sm = hr_to_hk(R, SR, kg)
    Hg = np.transpose(Hk, (2, 3, 4, 0, 1)).reshape(-1, nawf, nawf)
    Hp = np.empty_like(Hg)
    for i in range(len(kg)):
        r = _sqrtm_h(0.5 * (Sm[i] + Sm[i].conj().T))
        Hp[i] = r @ Hg[i] @ r
    box = np.moveaxis(Hp.reshape(tuple(nk) + (nawf, nawf)), (3, 4), (0, 1))
    RH, HR, _ = ws_fold(np.fft.fftn(box, axes=(2, 3, 4)) / float(N), nk, lat, _tau_of(R, nawf, arry, soc))
    _same_R(R, RH)
    # checks: bands on the grid (generalized problem) = PAOFLOW's (before time reversal is imposed); S(k) off the
    # grid against the exact overlap
    Hm, Sm = hr_to_hk(R, HR, kg), hr_to_hk(R, SR, kg)
    Eng = np.array([_geig(h, s) for h, s in zip(Hm, Sm)])
    dEg = float(np.abs(Eng - Eg).max())
    dT = 0.0
    if soc and trsym:
        HR, dT = tr_symmetrize(HR)
    kr = np.random.RandomState(1).rand(4, 3) * (np.array(nk) > 1)
    Sx = pao_overlap_k(arry, attr, kr, soc)
    if soc:
        Sx = np.einsum("ai,kij,bj->kab", U, Sx, U.conj())
    else:
        Sx = Sx * np.outer(sgn, sgn)
    dSk = float(np.abs(hr_to_hk(R, SR, kr) - Sx).max())
    lines = ["non-orthogonal PAO model (--nonortho, tb file): max |E(H_PAO, S) - E(PAOFLOW)| on the grid {:.2e} eV".format(dEg),
             "non-orthogonal PAO model: S(R) from the grid, max |S(k) - exact S(k)| at 4 k-points off the grid {:.2e}; "
             "dropped part of S(R) (imaginary{}) {:.2e}".format(dSk, ", spin-dependent" if soc else "", dS),
             "non-orthogonal PAO model: {}S_ii(0) {:.4f}-{:.4f}{}".format(
                 "" if soc else "max |Im H_PAO(R)| {:.2e} eV, ".format(float(np.abs(HR.imag).max())),
                 float(np.diag(SR[_r0(R)]).min()), float(np.diag(SR[_r0(R)]).max()),
                 ", time reversal imposed (max change {:.2e} eV)".format(dT) if soc and trsym else "")]
    return {"HR": HR, "SR": SR, "lines": lines}


def _r0(R):
    return int(np.nonzero(~np.any(R, axis=1))[0][0])


def _geig(h, s):
    L = np.linalg.cholesky(0.5 * (s + s.conj().T))
    Li = np.linalg.inv(L)
    return np.linalg.eigvalsh(Li @ h @ Li.conj().T)


def _tau_of(R, nawf, arry, soc):
    """the orbital centres (A) of the model, as in convert"""
    if soc:
        _, orbs = j_to_lm(arry["basis"])
        t = np.array([o["tau"] for o in orbs])
        return np.concatenate([t, t])
    return np.array([np.asarray(b["tau"], float) * BOHR_A for b in arry["basis"]])


def _same_R(R, R2):
    if R.shape != R2.shape or np.any(R != R2):
        raise SystemExit("paoflow2wtb.py: the lattice vectors of S(R) differ from those of H(R)")


def tr_symmetrize(HR):
    """H -> (H + T H T^-1)/2 with T = -i sigma_y K on real orbitals in spin blocks (all up, then all down):
    (T H T^-1)_uu = H_dd*, _dd = H_uu*, _ud = -H_du*, _du = -H_ud*, at the same R; (H, max change)"""
    n = HR.shape[1] // 2
    T = np.empty_like(HR)
    T[:, :n, :n], T[:, n:, n:] = HR[:, n:, n:].conj(), HR[:, :n, :n].conj()
    T[:, :n, n:], T[:, n:, :n] = -HR[:, n:, :n].conj(), -HR[:, :n, n:].conj()
    Hs = 0.5 * (HR + T)
    return Hs, float(np.abs(Hs - HR).max())


def soc_checks(R, HR):
    """checks of the spin blocks of the SOC model (lm basis, all up then all down): time reversal
    H_dd(R) = H_uu(R)*, H_du(R) = -H_ud(R)* (real orbitals, T = -i sigma_y K) and hermiticity H(-R) = H(R)^dagger"""
    n = HR.shape[1] // 2
    idx = {tuple(r): i for i, r in enumerate(R)}
    uu, dd, ud, du = HR[:, :n, :n], HR[:, n:, n:], HR[:, :n, n:], HR[:, n:, :n]
    t1 = float(np.abs(dd - uu.conj()).max())
    t2 = float(np.abs(du + ud.conj()).max())
    herm = max(float(np.abs(HR[idx[tuple(-r)]] - HR[i].conj().T).max()) for i, r in enumerate(R) if tuple(-r) in idx)
    return ["SOC check, time reversal: max |H_dd(R) - H_uu(R)*| {:.2e} eV, max |H_du(R) + H_ud(R)*| {:.2e} eV".format(t1, t2),
            "SOC check, hermiticity: max |H(-R) - H(R)^dagger| {:.2e} eV".format(herm),
            "SOC check, size of the spin-flip blocks: max |H_ud| {:.4f} eV".format(float(np.abs(ud).max()))]


# --ff-only: the converter writes everything into a temporary folder and only the form factors are kept
_FF_ONLY = []


def ff_only_dir(dest):
    """a temporary folder inside dest for all the outputs; ff_only_finish() moves the *_ff.bin and *_wf.bin to dest and discards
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
            if f.endswith(("_ff.bin", "_wf.bin")):
                os.replace(os.path.join(tmp.name, f), os.path.join(dest, f))
                print("only {} was written".format(os.path.join(dest, f)))
        tmp.cleanup()
    del _FF_ONLY[:]


def main():
    ap = argparse.ArgumentParser(
        description="Quantum ESPRESSO + PAOFLOW -> WanTiBEXOS input: projects the pw.x run onto atomic orbitals "
                    "with PAOFLOW and writes the orthogonal (Loewdin) model <seedname>-NP.dat (DFT= \"W\"), the "
                    "non-orthogonal tb-NP.dat with S(R) (DFT= \"S\"), basis_set-NP, the position matrix "
                    "(-SOC instead of -NP for a fully relativistic run: noncolin + lspinorb), "
                    "<seedname>_r.dat and <seedname>-info.txt; optionally the form factors. Run with mpirun in the "
                    "environment of PAOFLOW (module paoflow-3.0.0).",
        epilog="Example: mpirun -np 8 python paoflow2wtb.py si.save --npool 8 --efermi 6.2")
    ap.add_argument("savedir", help="the pw.x save directory (prefix.save)")
    ap.add_argument("--configuration", default="minimal",
                    help="PAOFLOW basis: minimal (the wavefunctions of the UPF files), standard or extended (the BASIS "
                         "library of PAOFLOW) [minimal]")
    ap.add_argument("--basispath", default=None, help="PAOFLOW's BASIS folder, for --configuration standard/extended [PAOFLOW's default]")
    ap.add_argument("--pthr", type=float, default=0.95, help="projectability threshold of PAOFLOW: bands projected less than this are discarded [0.95]")
    ap.add_argument("--shift", default="auto", help="PAOFLOW's shift eta in eV (energy above which the projected bands are filtered), or auto [auto]")
    ap.add_argument("--shift-type", type=int, default=1, help="PAOFLOW's shift_type [1]")
    ap.add_argument("--efermi", type=float, default=None, help="Fermi level in eV written in the files [midgap on the k grid for an insulator, else 0; energies are relative to the Fermi level of the pw.x run]")
    ap.add_argument("--seedname", default="paoflow", help="prefix of the DFT= \"W\" files [paoflow]")
    ap.add_argument("--npool", type=int, default=1,
                    help="number of k-point pools of the PAOFLOW run (MPI parallelization over k) [1]")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <seedname>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the orbitals of the "
                         "tight-binding files: the Loewdin orbitals, or the pseudo-atomic orbitals with --nonortho; "
                         "spinors for a spin-orbit run, in the order of tb-SOC.dat (BSE_FF_FILE; needs --mesh)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0, help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=None,
                    help="--formfactor: real-space grid spacing, A [the FFT grid of the pw.x cutoff]")
    ap.add_argument("--ff-tail", type=float, default=1e-3,
                    help="--formfactor: norm left outside the radius of each orbital [1e-3] (the box-state bases: "
                         "1e-1 for standard, 3e-2 for extended, see README)")
    ap.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")
    ap.add_argument("--format", choices=("text", "binary"), default="text", help="DFT= S file tb-NP/tb-SOC: " + FORMAT_HELP)
    ap.add_argument("--nonortho", action="store_true",
                    help="write the DFT= S file tb-<TYPE> in PAOFLOW's pseudo-atomic orbitals themselves: "
                         "H_PAO(k) = S^1/2 H S^1/2 and the overlap S(R) of the atomic orbitals, instead of the "
                         "Loewdin orbitals with S = 1 (the DFT= W file stays orthogonal)")
    ap.add_argument("--no-tr-sym", action="store_true",
                    help="spin-orbit runs: keep PAOFLOW's H(R) as it is, without imposing time reversal (by default "
                         "H -> (H + T H T^-1)/2 for a non-magnetic run: PAOFLOW's projected model breaks the Kramers "
                         "degeneracy by some meV)")
    ap.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    ap.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    ap.add_argument("--orbitals", action="store_true",
                    help="also write <seedname>_wf.bin, the orbitals of the model on the grid of the pw.x cutoff over the "
                         "supercell of the k mesh, to plot excitons in real space (plot_exciton.py real --orbitals)")
    ap.add_argument("--orbitals-only", action="store_true",
                    help="write only the file of --orbitals: the other files in the output folder are not touched")
    a = ap.parse_args()
    if not a.ff_img_tol >= 0.0:
        ap.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = a.ff_img_tol
    if a.orbitals_only:
        if a.ff_only:
            ap.error("choose --ff-only or --orbitals-only")
        a.orbitals, a.formfactor = True, False
    if a.ff_only:
        a.formfactor = True
    if a.formfactor and a.mesh is None:
        ap.error("--formfactor needs --mesh NGX NGY NGZ, the k-point mesh of the BSE")

    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    if a.ff_only or a.orbitals_only:    # run inside a temporary folder next to <seedname>_ff.bin
        a.savedir = os.path.abspath(a.savedir)
        a.basispath = None if a.basispath is None else os.path.abspath(a.basispath)
        seeddir, a.seedname = os.path.split(os.path.abspath(a.seedname))
        a.format = "binary"
        os.chdir(comm.bcast(ff_only_dir(seeddir) if comm.Get_rank() == 0 else None, root=0))
    try:
        from PAOFLOW import PAOFLOW
        pf = PAOFLOW.PAOFLOW(savedir=a.savedir, outputdir="paoflow2wtb.out", npool=a.npool,
                             smearing=None, verbose=False)
        ff = None
        if a.formfactor or a.orbitals:
            a.mesh = a.mesh or [1, 1, 1]          # --orbitals alone needs no Q
            ok = 0
            if comm.Get_rank() == 0:
                ff = formfactor_setup(pf, a)
                ok = 1
            if not comm.bcast(ok, root=0):
                raise SystemExit(1)
        pf.projections(configuration=a.configuration,
                       basispath=None if a.basispath is None else os.path.join(a.basispath, ""))
        pf.projectability(pthr=a.pthr, shift=a.shift if a.shift == "auto" else float(a.shift))
        kdft = np.array(pf.data_controller.data_dicts()[0]["kpnts"]) if comm.Get_rank() == 0 else None
        pf.pao_hamiltonian(shift_type=a.shift_type)
        if comm.Get_rank() == 0:
            model = convert(pf, a, kdft)
            if ff is not None:
                print(formfactors(pf, a, ff, model), flush=True)
        comm.Barrier()
    except BaseException as e:
        # an exception on one rank would leave the others waiting forever
        if comm.Get_size() > 1:
            sys.stderr.write("paoflow2wtb.py: {}\n".format(e))
            comm.Abort(1)
        raise
    return 0


if __name__ == "__main__":
    status = main()
    ff_only_finish()
    sys.exit(status)
