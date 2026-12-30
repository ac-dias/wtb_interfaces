#!/usr/bin/env python3
"""
lowdin2wtb.py: the orthogonal (Loewdin) model of a non-orthogonal tight-binding
model of WanTiBEXOS. Reads a DFT= "S" model written by any of the interfaces
(H(R), S(R): tb-*.dat or .bin, NP, SP or SOC, and its basis_set-*) and writes
the equivalent model in the symmetrically orthogonalized basis, DFT= "W", which
is cheaper in the BSE of WanTiBEXOS (no S(k) in the eigenproblem). With the
position matrix (*_r.dat of --rmatrix) and the form factors (*_ff.bin of
--formfactor) of the original basis, it writes them exactly in the new basis.

Conventions (those of the interfaces and of wtb.x): orbitals phi_{i,R}(r) =
phi_i(r - R - tau_i); H_ij(R) = <i,0|H|j,R>, S_ij(R) = <i,0|j,R>; Bloch sums
without tau in the phase, H(k) = sum_R exp(ik.R) H(R).

  T(k) = S(k)^(-1/2),    |w_{i,k}> = sum_j |phi_{j,k}> T_ji(k),
  H'(k) = T(k) H(k) T(k),
  X'(k) = T(k) X(k) T(k) - Y(k)^+ S(k) T(k),   Y(k) = sum_R R T(R) exp(ik.R)
                                                       (= -i grad_k T(k)),
  F'(k; Q) = T(k+Q)^+ F(k; Q) T(k),

X_ij(R) = <i,0|r|j,R> (r absolute), F_ij(R; Q) = <i,0|exp(iQ.r)|j,R>; the
second term of X' comes from <i,R1|r|j,R2> = X_ij(R2-R1) + R1 S_ij(R2-R1).
Everything is computed on a k mesh (--mesh) and brought back to real space by
the inverse transform: H'(R), X'(R), F'(R; Q) are exact at the k points of the
mesh, and the mesh has to cover the reach of the Loewdin orbitals (it decays
the slower the closer S(k) is to singular). Every element (m, n) goes to the
minimal images of R + tau_n - tau_m in the supercell of the mesh, split equally
among the images of equal length (degeneracies written as 1), as wtb.x adds
the position matrix and the form factors without degeneracy weights. For the
form factors T(k+Q) has to be on the mesh: the mesh of the Loewdin model must
be a multiple of the mesh of the *_ff.bin (the default is that mesh).

The basis keeps its size, order and labels (the Loewdin orbital w_i is the
orthonormal function closest to phi_i and transforms like it); in SOC the
output alternates the spin (up, down of each orbital), as wtb.x assumes for
DFT= "W" (spin_z_matrix); SP is written as the two channels one after the
other. Without --rmatrix a position matrix with only the centres (the atomic
positions of basis_set-*) is written, the approximation of paoflow2wtb.py.

Checks printed: smallest eigenvalue of S(k); the size of T(R) and H'(R) at
the edge of the supercell (aliasing: raise --mesh when they are not small);
bands of H'(k) off the mesh against the generalized problem H c = E S c;
X'_ij(R) = X'_ji(-R)* (true for an orthonormal basis, it tests the connection
term); F'(R; 0) = delta; F'_ij(R; Q) = exp(iQ.R) F'_ji(-R; -Q)*.
"""
import argparse
import os
import struct
import sys

import numpy as np

TWO_PI = 2.0 * np.pi

# ------------------------------------------------------------------ the DFT= "S" tight-binding file, text or binary
# (reader copied from wtb_tbfile.py; if the layout changes there, change it here too)
TB_MAGIC = b'WTBTB001'
TB_VERSION = 1
TB_HEADER = 68


def _tb_is_binary(fname):
    with open(fname, 'rb') as f:
        return f.read(8) == TB_MAGIC


def _read_binary_header(f):
    head = f.read(TB_HEADER)
    if head[:8] != TB_MAGIC:
        raise ValueError('not a WanTiBEXOS binary tight-binding file (no WTBTB001 at the start)')
    version, nbasis, nvec, scissor, fermi = struct.unpack('<iiiff', head[8:28])
    if version != TB_VERSION:
        raise ValueError('binary tight-binding file of version %d, this reader knows version %d' % (version, TB_VERSION))
    lattice = np.frombuffer(head[32:68], dtype='<f4').reshape(3, 3).astype(np.float64)
    rvec = np.frombuffer(f.read(12 * nvec), dtype='<f4').reshape(3, nvec).T.astype(np.float64)
    return {'systype': head[28:32].decode('ascii').strip(), 'scissor': scissor, 'fermi': fermi, 'lattice': lattice,
            'nbasis': nbasis, 'nvec': nvec, 'rvec': rvec}


def _iter_binary(fname):
    f = open(fname, 'rb')
    hd = _read_binary_header(f)

    def images():
        for _ in range(hd['nvec']):
            n = struct.unpack('<q', f.read(8))[0]
            i = np.frombuffer(f.read(4 * n), dtype='<i4')
            j = np.frombuffer(f.read(4 * n), dtype='<i4')
            v = [np.frombuffer(f.read(4 * n), dtype='<f4') for _ in range(3)]
            yield i, j, v[0], v[1], v[2]
        f.close()
    return hd, images()


def _read_text_header(f):
    lines = [f.readline() for _ in range(9)]
    systype = lines[0].split()[0]
    return {'systype': systype, 'scissor': float(lines[1].split()[0]), 'fermi': float(lines[2].split()[0]),
            'lattice': np.array([[float(v) for v in lines[3 + i].split()[:3]] for i in range(3)]),
            'nbasis': int(lines[6].split()[0]), 'nvec': int(lines[7].split()[0])}


def _iter_text(fname, chunk=4000000):
    f = open(fname)
    hd = _read_text_header(f)
    n2 = hd['nbasis'] ** 2

    def images():
        for _ in range(hd['nvec']):
            parts = []
            left = n2
            while left:
                lines = [f.readline() for _ in range(min(chunk, left))]
                if not lines[-1]:
                    raise ValueError('%s: the file ends inside a lattice vector' % fname)
                parts.append(np.loadtxt(lines, ndmin=2))
                left -= len(lines)
            a = np.vstack(parts) if len(parts) > 1 else parts[0]
            yield a[:, 3].astype(np.int64), a[:, 4].astype(np.int64), a[:, 5], a[:, 6], a[:, 7], a[-1, :3]
        f.close()
    return hd, images()


def read_tb(fname):
    """systype, scissor, fermi, lattice (rows, A), nbasis, rvec (Cartesian, A), H (nvec, N, N), S (nvec, N, N)"""
    if _tb_is_binary(fname):
        hd, images = _iter_binary(fname)
        pairs = ((x + (None,)) for x in images)
    else:
        hd, images = _iter_text(fname)
        pairs = images
    n, nvec = hd['nbasis'], hd['nvec']
    H = np.zeros((nvec, n, n), dtype=np.complex128)
    S = np.zeros((nvec, n, n))
    rvec = np.zeros((nvec, 3))
    for iR, (i, j, re, im, s, r) in enumerate(pairs):
        H[iR, i - 1, j - 1] = re.astype(np.float64) + 1j * im
        S[iR, i - 1, j - 1] = s
        if r is not None:
            rvec[iR] = r
    if 'rvec' in hd:
        rvec = hd.pop('rvec')
    hd.update(H=H, S=S, rvec=rvec)
    return hd


# ------------------------------------------------------------------ form-factor file WTBFF001
# (FFWriter and read_ff copied from wtb_formfactor.py; if the layout changes there, change it here too)
FF_MAGIC = b"WTBFF001"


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


# ------------------------------------------------------------------ other inputs
def read_basis_set(path):
    """(header line, rows as token lists, centres (n, 3) in A)"""
    with open(path) as f:
        lines = [l for l in f if l.strip()]
    head = lines[0].rstrip("\n") if lines[0].lstrip().startswith("#") else None
    rows = [l.split() for l in (lines[1:] if head else lines)]
    tau = np.array([[float(v) for v in r[2:5]] for r in rows])
    return head, rows, tau


def read_rdat(path):
    """seedname_r.dat layout: (R (nR, 3) integers, X (nR, n, n, 3) complex), X[iR, m, n] = <m,0|r|n,R>"""
    with open(path) as f:
        f.readline()
        n = int(f.readline().split()[0])
        nR = int(f.readline().split()[0])
        a = np.loadtxt(f, ndmin=2)
    if len(a) != nR * n * n:
        raise SystemExit("{}: {} rows, the header says {} x {}^2".format(path, len(a), nR, n))
    Rl = a[:, :3].astype(int)
    keys, inv = np.unique(Rl, axis=0, return_inverse=True)
    inv = inv.ravel()
    X = np.zeros((len(keys), n, n, 3), complex)
    m = a[:, 3].astype(int) - 1
    nn = a[:, 4].astype(int) - 1
    X[inv, m, nn, :] = a[:, 5:11:2] + 1j * a[:, 6:12:2]
    return keys, X


def find_basis(tbfile, kind):
    d = os.path.dirname(os.path.abspath(tbfile))
    want = "basis_set-" + kind.lower()
    for name in sorted(os.listdir(d)):
        if name.lower() == want:
            return os.path.join(d, name)
    return None


# ------------------------------------------------------------------ the mesh and the supercell
def mesh_points(nk):
    """crystal coordinates of the mesh, in the order of np.fft over axes (N1, N2, N3)"""
    idx = np.indices(nk).reshape(3, -1).T
    return idx / np.asarray(nk, float)


def to_k(Rint, MR, kc):
    """M(k) = sum_R exp(2 pi i k.R) M(R) at crystal k: MR (nR, ...) -> (nk, ...)"""
    ph = np.exp(1j * TWO_PI * (kc @ Rint.T))
    return np.tensordot(ph, MR, axes=(1, 0))


class Supercell:
    """The minimal images of every element (m, n) of the box of lattice vectors [0, N): R + tau_n - tau_m shortest,
    ties within tol split equally. fold(box) turns box values (N1, N2, N3, n, n) into (R list, M(R)) on the union
    of the images, the same R list for every matrix of the model."""

    def __init__(self, nk, lat, tau, tol=1e-5):
        nk = np.asarray(nk)
        n = len(tau)
        self.nk, self.n = nk, n
        rng = [range(-2, 3) if m > 1 else range(0, 1) for m in nk]
        Tc = np.array([(a, b, c) for a in rng[0] for b in rng[1] for c in rng[2]])
        dtau = tau[None, :, :] - tau[:, None, :]                      # tau_n - tau_m, (m, n, 3)
        keys = {}
        entries = []                                                  # (box index, R index, weight (n, n))
        dist = np.zeros(tuple(nk) + (n, n))
        for ib, r in enumerate(np.ndindex(*nk)):
            Rc = np.array(r)[None, :] + Tc * nk[None, :]
            vec = (Rc @ lat)[:, None, None, :] + dtau[None]
            d = np.linalg.norm(vec, axis=-1)
            dmin = d.min(axis=0)
            dist[r] = dmin
            ties = d <= dmin[None] + tol
            cnt = ties.sum(axis=0)
            for it in np.nonzero(ties.any(axis=(1, 2)))[0]:
                key = tuple(int(v) for v in Rc[it])
                if key not in keys:
                    keys[key] = len(keys)
                entries.append((r, keys[key], ties[it] / cnt))
        order = sorted(keys, key=lambda R: (abs(R[0]) + abs(R[1]) + abs(R[2]), R))
        new = {keys[k]: i for i, k in enumerate(order)}
        self.R = np.array(order, dtype=int)
        self.entries = [(r, new[iR], w) for r, iR, w in entries]
        self.dist = dist
        # the edge: farther than half the shortest translation of the supercell
        per = [i for i in range(3) if nk[i] > 1]
        L = np.inf
        for c in np.ndindex(*(3,) * 3):
            v = np.array(c) - 1
            if not v.any() or any(v[i] and nk[i] == 1 for i in range(3)):
                continue
            L = min(L, np.linalg.norm((v * nk) @ lat))
        self.half = 0.5 * L if per else np.inf

    def fold(self, box):
        """box (N1, N2, N3, n, n, ...) -> M (nR, n, n, ...)"""
        out = np.zeros((len(self.R),) + box.shape[3:], dtype=box.dtype)
        for r, iR, w in self.entries:
            wb = w.reshape(w.shape + (1,) * (box.ndim - 5))
            out[iR] += wb * box[r]
        return out

    def edge_max(self, box):
        """the largest |M_mn| over the elements of the box farther than half the shortest supercell translation"""
        a = np.abs(box)
        if a.ndim > 5:
            a = a.max(axis=tuple(range(5, a.ndim)))
        mask = self.dist >= self.half
        return float(a[mask].max()) if mask.any() else 0.0


def k_to_box(Mk, nk):
    """M(R) on the box from M(k) on the mesh: (1/N) sum_k exp(-2 pi i k.R) M(k); Mk (Nk, n, n, ...)"""
    a = Mk.reshape(tuple(nk) + Mk.shape[1:])
    return np.fft.fftn(a, axes=(0, 1, 2)) / float(np.prod(nk))


# ------------------------------------------------------------------ output
def spin_order(kind, n):
    """permutation of the output: SOC alternates the spin (wtb.x, DFT= "W"), NP and SP keep the order"""
    if kind == "SOC":
        h = n // 2
        p = np.empty(n, dtype=int)
        p[0::2] = np.arange(h)
        p[1::2] = np.arange(h) + h
        return p
    return np.arange(n)


def _hr_block(f, R, HR, header):
    nR, n = len(R), HR.shape[1]
    f.write(header + "\n")
    f.write("{:12d}\n{:12d}\n".format(n, nR))
    for i in range(0, nR, 15):
        f.write("".join("{:5d}".format(1) for _ in range(min(15, nR - i))) + "\n")
    for r, h in zip(R, HR):
        for j in range(n):
            for i in range(n):
                f.write("{:5d}{:5d}{:5d}{:5d}{:5d}{:18.10f}{:18.10f}\n".format(
                    r[0], r[1], r[2], i + 1, j + 1, h[i, j].real, h[i, j].imag))


def write_w(path, kind, scissor, efermi, lat, R, HR, header):
    """DFT= "W": type, scissor, Fermi level, a1-a3 (A), then hr.dat (row index fastest, degeneracies 1); SP: the up
    block, then the down block, each as an hr.dat"""
    with open(path, "w") as f:
        f.write("{}\n{:.6f}\n{:.6f}\n".format(kind, scissor, efermi))
        f.write("".join("{:16.10f} {:16.10f} {:16.10f}\n".format(*v) for v in lat))
        if kind == "SP":
            h = HR.shape[1] // 2
            _hr_block(f, R, HR[:, :h, :h], header + " (spin up)")
            _hr_block(f, R, HR[:, h:, h:], header + " (spin down)")
        else:
            _hr_block(f, R, HR, header)


def write_rdat(path, R, XR, header):
    """seedname_r.dat layout: R, m, n, then Re, Im of x, y, z (A); XR (nR, n, n, 3)"""
    n = XR.shape[1]
    with open(path, "w") as f:
        f.write(header + "\n")
        f.write("{:12d}\n{:12d}\n".format(n, len(R)))
        for r, x in zip(R, XR):
            for j in range(n):
                for i in range(n):
                    v = x[i, j]
                    f.write("{:5d}{:5d}{:5d}{:5d}{:5d}".format(r[0], r[1], r[2], i + 1, j + 1)
                            + "".join("{:16.10f}{:16.10f}".format(c.real, c.imag) for c in v) + "\n")


def write_basis(path, head, rows, perm):
    with open(path, "w") as f:
        f.write((head or "#bindex aspecie ax ay az l m spin orbital") + "\n")
        for i, p in enumerate(perm):
            f.write("   ".join([str(i + 1)] + rows[p][1:]) + "\n")


# ------------------------------------------------------------------ the transformation
def loewdin(Sk, smin_warn):
    """T(k) = S(k)^(-1/2) at every k; returns T (Nk, n, n) and the smallest eigenvalue of every S(k)"""
    s, U = np.linalg.eigh(Sk)
    if s.min() <= 0:
        raise SystemExit("S(k) is not positive definite on the mesh (smallest eigenvalue {:.3e}): the overlap of "
                         "the input is not that of a basis".format(s.min()))
    T = np.einsum("kmi,ki,kni->kmn", U, s ** -0.5, U.conj())
    return T, s.min(axis=1)


def geig(h, s):
    L = np.linalg.cholesky(s)
    Li = np.linalg.inv(L)
    return np.linalg.eigvalsh(Li @ h @ Li.conj().T)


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
    ap = argparse.ArgumentParser(
        description="Non-orthogonal tight-binding model (DFT= \"S\", from any of the interfaces) -> orthogonal "
                    "(Loewdin) model (DFT= \"W\"): reads tb-<TYPE>.dat or .bin (H(R), S(R); NP, SP or SOC) and its "
                    "basis_set-<TYPE>, writes <prefix>-<TYPE>.dat (DFT= \"W\"), basis_set-<TYPE> (same labels; SOC "
                    "with the spin alternating), the position matrix <prefix>-<TYPE>_r.dat (exact from the *_r.dat "
                    "of the basis given with --rmatrix, else only the centres) and, with --formfactor, the form "
                    "factors <prefix>-<TYPE>_ff.bin, all in the Loewdin basis, in --outdir.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("tb", help="the DFT= \"S\" tight-binding file (text or binary, as the interfaces write it)")
    ap.add_argument("--basis", help="its basis_set file [basis_set-<TYPE> next to the tight-binding file, any case]")
    ap.add_argument("--rmatrix", metavar="R_DAT",
                    help="position matrix <m,0|r|n,R> of the basis (the *_r.dat of the interface's --rmatrix); "
                         "transformed exactly into the Loewdin basis")
    ap.add_argument("--formfactor", metavar="FF_BIN",
                    help="form factors of the basis (the *_ff.bin of the interface's --formfactor); transformed "
                         "exactly into the Loewdin basis, with the same Q vectors")
    ap.add_argument("--mesh", nargs=3, type=int, metavar=("N1", "N2", "N3"),
                    help="k mesh of the orthogonalization: must cover the reach of the Loewdin orbitals (see the "
                         "edge values printed) and, with --formfactor, be a multiple of the mesh of the *_ff.bin "
                         "[the mesh of the *_ff.bin; required without --formfactor]")
    ap.add_argument("-o", "--prefix", default="lowdin", help="prefix of the output files")
    ap.add_argument("--outdir", default="lowdin", help="output folder (must not hold the input basis_set)")
    ap.add_argument("--smin-warn", type=float, default=1e-3,
                    help="warn when the smallest eigenvalue of S(k) is below this (long Loewdin tails)")
    ap.add_argument("--check-k", type=int, default=20,
                    help="random k points off the mesh where the bands of the Loewdin model are compared with "
                         "H c = E S c (0: no check)")
    ap.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (needs --formfactor FF_BIN): the other "
             "files in the output folder are not touched")
    ap.add_argument("--orbitals", metavar="ORB_NPZ",
                    help="orbitals of the basis in real space (the *_orb.npz of the interface's --orbitals): also write "
                         "<prefix>-<TYPE>_orb.npz, the same with the Loewdin expansion, for plot_exciton.py --orbitals")
    ap.add_argument("--orbitals-only", action="store_true",
                    help="write only the file of --orbitals: the other files in the output folder are not touched")
    args = ap.parse_args()
    if args.orbitals_only:
        if args.ff_only or not args.orbitals:
            ap.error("--orbitals-only needs --orbitals ORB_NPZ, without --ff-only")
        args.formfactor, args.check_k = None, 0
    if args.ff_only:
        if not args.formfactor:
            ap.error("--ff-only needs --formfactor FF_BIN")
        args.rmatrix, args.check_k = None, 0

    tb = read_tb(args.tb)
    kind = tb["systype"].upper()
    if kind not in ("NP", "SP", "SOC"):
        raise SystemExit("unknown calculation type {} in {}".format(kind, args.tb))
    lat = np.asarray(tb["lattice"], float)
    n = tb["nbasis"]
    Rint_f = tb["rvec"] @ np.linalg.inv(lat)
    Rint = np.rint(Rint_f).astype(int)
    if np.abs(Rint_f - Rint).max() > 1e-3:
        raise SystemExit("the translations of {} are not lattice vectors".format(args.tb))
    H, S = tb["H"], tb["S"].astype(complex)
    print("{}: type {}, {} basis functions, {} lattice vectors".format(args.tb, kind, n, len(Rint)))

    bpath = args.basis or find_basis(args.tb, kind)
    if not bpath or not os.path.isfile(bpath):
        raise SystemExit("basis_set-{} not found next to {}: give it with --basis".format(kind, args.tb))
    bhead, brows, tau = read_basis_set(bpath)
    if len(brows) != n:
        raise SystemExit("{} has {} rows for {} basis functions".format(bpath, len(brows), n))

    ff = read_ff(args.formfactor) if args.formfactor else None
    if args.mesh:
        nk = np.array(args.mesh, int)
    elif ff is not None:
        nk = np.array(ff["mesh"], int)
    else:
        raise SystemExit("give the k mesh of the orthogonalization with --mesh N1 N2 N3")
    if ff is not None:
        if ff["F"].shape[2] != n:
            raise SystemExit("{}: {} orbitals for a model of {}".format(args.formfactor, ff["F"].shape[2], n))
        if np.any(nk % np.array(ff["mesh"])):
            raise SystemExit("--mesh {} {} {} is not a multiple of the mesh {} {} {} of {}: k+Q would fall off the "
                             "mesh".format(*nk, *ff["mesh"], args.formfactor))
    if args.rmatrix:
        RX, XR = read_rdat(args.rmatrix)
        if XR.shape[1] != n:
            raise SystemExit("{}: {} orbitals for a model of {}".format(args.rmatrix, XR.shape[1], n))

    if args.orbitals:
        with np.load(args.orbitals) as z:
            orb = {k: z[k] for k in z.files}
        if "T" in orb or len(orb["tau"]) != n or np.abs(orb["tau"] - tau).max() > 1e-3 or str(orb["kind"]) != kind:
            raise SystemExit("{}: not the orbitals of the basis of {}".format(args.orbitals, args.tb))

    outdir = os.path.abspath(args.outdir)
    if os.path.abspath(os.path.dirname(bpath)) == outdir:
        raise SystemExit("--outdir is the folder of the input basis_set: choose another one")
    os.makedirs(outdir, exist_ok=True)
    if args.ff_only or args.orbitals_only:
        outdir = ff_only_dir(outdir)
    stem = "{}-{}".format(args.prefix, kind)
    src = os.path.basename(args.tb)

    # --- T(k), H'(k)
    kc = mesh_points(nk)
    Nk = len(kc)
    print("Loewdin orthogonalization on the {} x {} x {} mesh ({} k points)".format(*nk, Nk))
    Sk = to_k(Rint, S, kc)
    Sk = 0.5 * (Sk + Sk.conj().transpose(0, 2, 1))
    Hk = to_k(Rint, H, kc)
    Hk = 0.5 * (Hk + Hk.conj().transpose(0, 2, 1))
    T, smin = loewdin(Sk, args.smin_warn)
    print("  smallest eigenvalue of S(k): {:.4e} (k = {:.4f} {:.4f} {:.4f})".format(smin.min(), *kc[smin.argmin()]))
    if smin.min() < args.smin_warn:
        print("  WARNING: S(k) is close to singular (below {:.1e}): the Loewdin orbitals have long tails, check the "
              "edge values and the bands off the mesh".format(args.smin_warn))
    Hw = T @ Hk @ T

    sc = Supercell(nk, lat, tau)
    Tbox = k_to_box(T, nk)
    Hbox = k_to_box(Hw, nk)
    TR = sc.fold(Tbox)
    HR = sc.fold(Hbox)
    HR[np.abs(HR) < 1e-14] = 0.0
    tmax = np.abs(Tbox).max()
    print("  {} lattice vectors in the supercell; at its edge (beyond {:.2f} A): max |T(R)| = {:.2e} "
          "(max {:.2e}), max |H'(R)| = {:.2e} eV".format(len(sc.R), sc.half, sc.edge_max(Tbox), tmax,
                                                       sc.edge_max(Hbox)))

    # --- bands off the mesh
    if args.check_k > 0:
        rng = np.random.default_rng(7)
        kr = rng.random((args.check_k, 3)) * (nk > 1)
        h0 = to_k(Rint, H, kr)
        s0 = to_k(Rint, S, kr)
        hw = to_k(sc.R, HR, kr)
        dev = 0.0
        for i in range(len(kr)):
            e0 = geig(0.5 * (h0[i] + h0[i].conj().T), 0.5 * (s0[i] + s0[i].conj().T))
            ew = np.linalg.eigvalsh(0.5 * (hw[i] + hw[i].conj().T))
            dev = max(dev, np.abs(e0 - ew).max())
        hk = to_k(sc.R, HR, kc[: min(Nk, 50)])
        dmesh = 0.0
        for i in range(len(hk)):
            dmesh = max(dmesh, np.abs(np.linalg.eigvalsh(0.5 * (hk[i] + hk[i].conj().T))
                                      - np.linalg.eigvalsh(Hw[i])).max())
        print("  bands of H'(k) - bands of H c = E S c: {:.2e} eV on the mesh, {:.2e} eV at {} random k off the "
              "mesh (all bands)".format(dmesh, dev, len(kr)))

    perm = spin_order(kind, n)
    P = np.ix_(np.arange(len(sc.R)), perm, perm)
    out_main = os.path.join(outdir, stem + ".dat")
    write_w(out_main, kind, tb["scissor"], tb["fermi"], lat, sc.R, HR[P],
            "lowdin2wtb.py: Loewdin model of {} ({} x {} x {} mesh)".format(src, *nk))
    write_basis(os.path.join(outdir, "basis_set-" + kind), bhead, brows, perm)
    print("wrote {} (DFT= \"W\", type {}{}) and basis_set-{}".format(
        out_main, kind, ", spin alternating" if kind == "SOC" else "", kind))

    # --- position matrix
    centres = tau
    out_r = os.path.join(outdir, stem + "_r.dat")
    if args.rmatrix:
        Xk = to_k(RX, XR, kc)                                       # (Nk, n, n, 3)
        Rcart = sc.R @ lat
        XW = np.zeros((Nk, n, n, 3), complex)
        for c in range(3):
            Yk = to_k(sc.R, TR * Rcart[:, c][:, None, None], kc)
            XW[..., c] = T @ Xk[..., c] @ T - Yk.conj().transpose(0, 2, 1) @ Sk @ T
        Xbox = k_to_box(XW, nk)
        XWR = sc.fold(Xbox)
        # checks: X'_ij(R) = X'_ji(-R)*, centres
        idx = {tuple(r): i for i, r in enumerate(sc.R)}
        herm = 0.0
        for i, r in enumerate(sc.R):
            j = idx.get(tuple(-r))
            if j is not None:
                herm = max(herm, np.abs(XWR[i] - XWR[j].conj().transpose(1, 0, 2)).max())
        i0 = idx[(0, 0, 0)]
        cen = centres = np.real(np.einsum("iic->ic", XWR[i0]))
        print("  position matrix: max |X'_ij(R) - X'_ji(-R)*| = {:.2e} A (connection term; zero for an exact "
              "Loewdin basis), centres - atoms: max {:.3e} A".format(herm, np.abs(cen - tau).max()))
        write_rdat(out_r, sc.R, XWR[:, perm][:, :, perm],
                   "lowdin2wtb.py: <m,0|r|n,R> (Angstrom) of the Loewdin basis of {}".format(src))
        print("wrote {} (exact, from {})".format(out_r, args.rmatrix))
    else:
        Xc = np.zeros((1, n, n, 3), complex)
        Xc[0, np.arange(n), np.arange(n)] = tau
        write_rdat(out_r, np.zeros((1, 3), int), Xc[:, perm][:, :, perm],
                   "lowdin2wtb.py: centres only (atomic positions of {})".format(os.path.basename(bpath)))
        print("wrote {} (only the centres, the atomic positions; give --rmatrix for the exact matrix)".format(out_r))

    # --- orbitals in real space
    if args.orbitals:
        out_o = os.path.join(outdir, stem + "_orb.npz")
        np.savez(out_o, **orb, T_R=sc.R, T=TR[:, :, perm].astype(np.complex64), centres=centres[perm],
                            atoms=tau[perm])
        print("wrote {} (plot_exciton.py --orbitals)".format(out_o))

    # --- form factors
    if ff is not None:
        out_ff = os.path.join(outdir, stem + "_ff.bin")
        Qc = ff["Qc"]
        nQ = len(Qc)
        RF = ff["R"]
        kidx = np.rint(kc * nk).astype(int)
        lin = lambda a: np.ravel_multi_index(tuple((a % nk).T), tuple(nk))
        w = FFWriter(out_ff, ff["lat"], tau[perm], sc.R, Qc, ff["ndir"], ff["mesh"], ff["ecut"])
        f0dev = 0.0
        for iq in range(nQ):
            Fq = np.asarray(ff["F"][iq], dtype=complex).transpose(0, 2, 1)     # (nR, m, n)
            Fk = to_k(RF, Fq, kc)
            sh = Qc[iq] * nk
            if np.abs(sh - np.rint(sh)).max() > 1e-6:
                raise SystemExit("Q = {} is not on the mesh".format(Qc[iq]))
            ikq = lin(kidx + np.rint(sh).astype(int))
            Fw = T[ikq].conj().transpose(0, 2, 1) @ Fk @ T
            FR = sc.fold(k_to_box(Fw, nk))
            if np.abs(Qc[iq]).max() < 1e-12:
                d = FR.copy()
                i0 = int(np.nonzero((sc.R == 0).all(axis=1))[0][0])
                d[i0] -= np.eye(n)
                f0dev = np.abs(d).max()
            w.F[iq] = FR[:, perm][:, :, perm].transpose(0, 2, 1)
        w.close()
        # symmetry F'_ij(R; Q) = exp(iQ.R) F'_ji(-R; -Q)* over the pairs Q, -Q of the file
        chk = read_ff(out_ff)
        qkey = {tuple(np.round(q, 8)): i for i, q in enumerate(chk["Qc"])}
        ridx = {tuple(r): i for i, r in enumerate(chk["R"])}
        sym = 0.0
        for iq, q in enumerate(chk["Qc"][: min(nQ, 40)]):
            jq = qkey.get(tuple(np.round(-q, 8)))
            if jq is None:
                continue
            A = np.asarray(chk["F"][iq], complex)
            B = np.asarray(chk["F"][jq], complex)
            for i, r in enumerate(chk["R"]):
                j = ridx.get(tuple(-r))
                if j is not None:
                    sym = max(sym, np.abs(A[i] - np.exp(TWO_PI * 1j * q @ r) * B[j].conj().T).max())
        print("  form factors: max |F'(R; 0) - delta| = {:.2e}, max |F'_ij(R; Q) - exp(iQ.R) F'_ji(-R; -Q)*| = "
              "{:.2e}".format(f0dev, sym))
        print("wrote {} ({} orbitals, {} lattice vectors, {} Q: {} direct, {} exchange)".format(
            out_ff, n, len(sc.R), nQ, ff["ndir"], nQ - ff["ndir"]))


if __name__ == "__main__":
    main()
    ff_only_finish()
