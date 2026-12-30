#!/usr/bin/env python3
"""SIESTA HSX file -> WanTiBEXOS tight-binding file, basis file, position matrix and form factors, without sisl.

    python siesta2wtb-hsx.py RUN.HSX [-o OUTDIR] [--name siesta] [--efermi EV] [--xv RUN.XV] [--eig RUN.EIG]
                             [--format text|binary] [--rmatrix] [--formfactor --mesh NGX NGY NGZ
                             [--ff-ecut 100] [--ff-spacing 0.15] [--yes]] [--ion-dir DIR]

Reads the HSX file that SIESTA writes with `SaveHS true` (H(R), S(R) of the converged run, the same file
siesta2wtb.py reads through sisl) and writes

  <name>-<TYPE>.dat   H(R) - E_F S(R) and S(R) in the non-orthogonal WanTiBEXOS layout (DFT= S), eV and
                      Angstrom, Fermi level 0 (TYPE: NP, SP (up block, then down) or SOC (spin-orbit and
                      non-collinear runs: 2n x 2n, up block first)); <name>-<TYPE>.bin with --format binary
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: <m,0|r|n,R> (Angstrom; BSE_CENTER_FILE), by quadrature of the orbitals
  <name>-<TYPE>_ff.bin with --formfactor: <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE), on a real-space grid

The numbers are those of siesta2wtb.py (the same H(R), S(R), basis, position matrix and form factors, with the
same algorithms), without sisl. --rmatrix and --formfactor need the basis functions: the <label>.ion.xml files
SIESTA writes next to the run (SIESTA 4 and 5; --ion-dir for another folder), and scipy.

HSX versions (detected from the first record):
  * 2 (SIESTA >= 5.3) and 1 (SIESTA 5.0-5.2): complete: cell, E_F, positions, species, orbitals (n, l, zeta),
    supercell index of every column, H and S (single or double precision);
  * 0 (SIESTA <= 4.1): H, S and the vectors xij between the orbitals, in single precision, but no cell,
    positions or E_F: they come from the .XV file of the run (--xv; default: <HSX name>.XV) and from the first
    line of the .EIG file (--eig; default <HSX name>.EIG) or --efermi. The lattice vector of each element is
    R = xij - (x_j - x_i).

Conventions (those of sisl, which siesta2wtb.py uses): H in Ry -> eV; the matrix SIESTA stores is transposed in
the orbitals, H_ij(R) = <i,0|H|j,R> = stored(row j, column i at -R); spin components: NP H; SP H_up, H_dn;
non-collinear (4): H11, H22, Re H12, -Im H12 (SIESTA's H12 = D2 - i D3); spin-orbit (8): H11 = D0 + i D4,
H22 = D1 + i D5, H12 = D2 + i D3 (sign of D3 changed as above), H21 = D6 + i D7. E_F is subtracted from the
spin-diagonal blocks (H - E_F S). Orbitals: atom by atom, the (n, l, zeta) of the species with m = -l..l (the
order of sisl, the one of every interface). SIESTA's real harmonics are (-1)^m times the functions named in
basis_set-* (-px, -py, -dxz, -dyz, ...): the sign is taken out of H, S, the position matrix and the form factors.

Fixed total spin (FixSpin/Spin.Fix): SIESTA has one Fermi level per spin. SIESTA 5: the down block of the HSX file
(and so of the model) differs from the down bands of SIESTA's .bands/.EIG by Fermi_up - Fermi_dn (a constant); the
zero is the E_F of the HSX file (Fermi_up). SIESTA 4 writes E_F = 0 in the .EIG file: the model is then written
with absolute energies unless --efermi is given. siesta2wtb.py (sisl) gives the same matrices.

Needs numpy (and scipy for --rmatrix / --formfactor).
"""
import argparse
import os
import struct
import sys
from pathlib import Path

import numpy as np

RY = 13.605693122994          # eV
BOHR = 0.529177210903         # Angstrom
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def orbital_name(l, m):
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


# ------------------------------------------------------------------ the HSX file
class Records:
    """sequential reader of a Fortran unformatted file (4-byte record markers, little endian)"""

    def __init__(self, path):
        self.b = open(path, "rb").read()
        self.p = 0
        self.path = path

    def next(self):
        if self.p + 4 > len(self.b):
            raise SystemExit(f"{self.path}: unexpected end of file")
        n = struct.unpack("<i", self.b[self.p:self.p + 4])[0]
        if n < 0 or self.p + 8 + n > len(self.b) or struct.unpack("<i", self.b[self.p + 4 + n:self.p + 8 + n])[0] != n:
            raise SystemExit(f"{self.path}: not a Fortran unformatted file (bad record marker at byte {self.p})")
        r = self.b[self.p + 4:self.p + 4 + n]
        self.p += n + 8
        return r

    def peek_len(self):
        return struct.unpack("<i", self.b[self.p:self.p + 4])[0]

    def ints(self):
        return np.frombuffer(self.next(), "<i4")

    def reals(self, count=None):
        """a record of reals, single or double precision (from its length when count is given)"""
        r = self.next()
        if count is not None and len(r) == 4 * count:
            return np.frombuffer(r, "<f4").astype(float)
        return np.frombuffer(r, "<f8")


def species_records(rec, nspecies, per_orbital):
    """[(label, zval, [(n, l, zeta)])]: one record with (label*20, zval, no) of every species, then the
    (n, l, zeta) of the orbitals (version 0: one record per orbital; 1, 2: one record per species)"""
    raw = rec.next()
    out = []
    for i in range(nspecies):
        chunk = raw[32 * i:32 * (i + 1)]
        label = chunk[:20].decode("ascii", "replace").strip()
        zval = struct.unpack("<d", chunk[20:28])[0]
        no = struct.unpack("<i", chunk[28:32])[0]
        out.append([label, zval, no, []])
    for sp in out:
        if per_orbital:
            sp[3] = [tuple(rec.ints()[:3]) for _ in range(sp[2])]
        else:
            v = rec.ints()
            sp[3] = [tuple(v[3 * k:3 * k + 3]) for k in range(sp[2])]
    return out


def read_sparse(rec, no_u, nspin):
    """numh, listh (0-based), H (nnz, nspin) Ry, S (nnz)"""
    numh = rec.ints()[:no_u].astype(int)
    listh = np.concatenate([rec.ints() for _ in range(no_u)]).astype(int) - 1
    H = np.empty((len(listh), nspin))
    ptr = np.r_[0, np.cumsum(numh)]
    for s in range(nspin):
        for i in range(no_u):
            H[ptr[i]:ptr[i + 1], s] = rec.reals(numh[i])
    S = np.concatenate([rec.reals(numh[i]) for i in range(no_u)])
    return numh, listh, H, S, ptr


def read_hsx(path, xv=None, eig=None, efermi=None):
    """dict: version, cell (3, 3) A, xa (na, 3) A, labels [(species label, atom index)], orbitals
    [(atom, l, m)], nspin, rows (nnz), cols (unit orbital), R (nnz, 3) integers, H (nnz, nspin) eV, S, Ef eV"""
    rec = Records(path)
    first = rec.peek_len()
    out = {}
    if first == 4:                                      # versions 1, 2
        version = int(rec.ints()[0])
        if version not in (1, 2):
            raise SystemExit(f"{path}: HSX version {version} is not supported")
        rec.next()                                      # is_dp
        na, no_u, nspin, nspecies, *nsc = rec.ints()[:7]
        r = np.frombuffer(rec.next(), "<f8")
        cell, Ef = r[:9].reshape(3, 3) * BOHR, r[9] * RY
        nsc_tot = int(np.prod(nsc))
        raw = rec.next()
        isc = np.frombuffer(raw[:12 * nsc_tot], "<i4").reshape(nsc_tot, 3)
        xa = np.frombuffer(raw[12 * nsc_tot:12 * nsc_tot + 24 * na], "<f8").reshape(na, 3) * BOHR
        isa = np.frombuffer(raw[12 * nsc_tot + 24 * na:12 * nsc_tot + 28 * na], "<i4").astype(int) - 1
        species = species_records(rec, nspecies, per_orbital=False)
        if version == 2:
            rec.next()                                  # k mesh of the run
        numh, listh, H, S, ptr = read_sparse(rec, no_u, nspin)
        Rcol = isc[listh // no_u]
        cols = listh % no_u
        Ef = Ef if efermi is None else efermi
    elif first == 16:                                   # version 0 (SIESTA <= 4.1)
        version = 0
        no_u, no_s, nspin, maxnh = rec.ints()[:4]
        gamma = struct.unpack("<i", rec.next()[:4])[0] != 0
        if gamma:
            raise SystemExit(f"{path}: a Gamma-only run (no k points): there are no lattice vectors to resolve")
        indxuo = rec.ints().astype(int) - 1
        numh, listh, H, S, ptr = read_sparse(rec, no_u, nspin)
        rec.next()                                      # Qtot, temp
        xij = np.concatenate([rec.reals(3 * numh[i]) for i in range(no_u)]).reshape(-1, 3) * BOHR
        nspecies = int(rec.ints()[0])
        species = species_records(rec, nspecies, per_orbital=True)
        na = int(rec.ints()[0])
        isa = rec.ints()[:na].astype(int) - 1
        cols = indxuo[listh]
        base = os.path.splitext(path)[0]
        xv = xv or base + ".XV"
        if not os.path.exists(xv):
            raise SystemExit(f"{path} is an HSX file of SIESTA <= 4.1 (version 0), without the cell and the positions: "
                             f"give the .XV file of the run (--xv; {xv} not found)")
        lines = open(xv).read().split("\n")
        cell = np.array([[float(x) for x in lines[i].split()[:3]] for i in range(3)]) * BOHR
        nat = int(lines[3].split()[0])
        xa = np.array([[float(x) for x in lines[4 + i].split()[2:5]] for i in range(nat)]) * BOHR
        if nat != na:
            raise SystemExit(f"{xv}: {nat} atoms, the HSX file {na}")
        if efermi is None:
            eig = eig or base + ".EIG"
            if not os.path.exists(eig):
                raise SystemExit(f"{path} (SIESTA <= 4.1) has no Fermi level: give --efermi or the .EIG file (--eig)")
            Ef = float(open(eig).readline().split()[0])
        else:
            Ef = efermi
    else:
        raise SystemExit(f"{path}: not an HSX file (first record of {first} bytes)")
    norb = [sp[2] for sp in species]
    atom_of = np.repeat(np.arange(na), [norb[s] for s in isa])
    if len(atom_of) != no_u:
        raise SystemExit(f"{path}: the species give {len(atom_of)} orbitals, the matrices {no_u}")
    rows = np.repeat(np.arange(no_u), numh)
    if version == 0:
        d = xij - (xa[atom_of[cols]] - xa[atom_of[rows]])
        f = d @ np.linalg.inv(cell)
        Rcol = np.rint(f).astype(int)
        err = np.abs(f - Rcol).max()
        if err > 1e-3:
            raise SystemExit(f"{path}: the vectors xij do not match the positions of {xv} (deviation {err:.1e} of a lattice "
                             "vector): not the same run?")
    orbitals = []
    for ia in range(na):
        prev, m = None, 0
        for n, l, z in species[isa[ia]][3]:
            if prev != (n, l, z) or m > l:
                prev, m = (n, l, z), -l
            orbitals.append((ia, int(l), int(m)))
            m += 1
    out.update(version=version, cell=cell, xa=xa, species=[species[s][0] for s in isa], orbitals=orbitals,
               nspin=int(nspin), rows=rows, cols=cols, R=Rcol, H=H * RY, S=S, Ef=Ef, no=int(no_u))
    return out


def matrices(d):
    """{R: (H(R) - E_F S(R), S(R))} in the WanTiBEXOS basis (NP: n; SP and SOC: 2n, spin up block first) and the type"""
    no, nspin = d["no"], d["nspin"]
    # SIESTA's real harmonics are (-1)^m times those named in basis_set-* (-px, -py, -dxz, -dyz, ...)
    sgn = np.array([(-1.0) ** m for _, _, m in d["orbitals"]])
    ss = sgn[d["rows"]] * sgn[d["cols"]]
    D = d["H"] * ss[:, None]
    dS = d["S"] * ss
    if nspin in (4, 8):
        D[:, 3] = -D[:, 3]                              # SIESTA's H12 = D2 - i D3 -> D2 + i D3 (sisl)
    for s in range(min(nspin, 2)):                      # E_F on the spin-diagonal components
        D[:, s] -= d["Ef"] * dS
    kind = {1: "NP", 2: "SP", 4: "SOC", 8: "SOC"}.get(nspin)
    if kind is None:
        raise SystemExit(f"nspin = {nspin} is not supported")
    nb = no if nspin == 1 else 2 * no
    # transpose in the orbitals: H_ij(R) = stored(row j, column i at -R)
    i_, j_ = d["cols"], d["rows"]
    R = -d["R"]
    keys, inv = np.unique(R, axis=0, return_inverse=True)
    inv = inv.ravel()
    cells = {}
    for k, Rk in enumerate(keys):
        sel = inv == k
        a, b, v, s = i_[sel], j_[sel], D[sel], dS[sel]
        H = np.zeros((nb, nb), complex)
        S = np.zeros((nb, nb))
        S[a, b] = s
        if nspin == 1:
            H[a, b] = v[:, 0]
        else:
            S[a + no, b + no] = s
            if nspin == 2:
                H[a, b], H[a + no, b + no] = v[:, 0], v[:, 1]
            elif nspin == 4:
                H[a, b], H[a + no, b + no] = v[:, 0], v[:, 1]
                H[a, b + no] = v[:, 2] + 1j * v[:, 3]
                H[a + no, b] = v[:, 2] - 1j * v[:, 3]
            else:
                H[a, b], H[a + no, b + no] = v[:, 0] + 1j * v[:, 4], v[:, 1] + 1j * v[:, 5]
                H[a, b + no] = v[:, 2] + 1j * v[:, 3]
                H[a + no, b] = v[:, 6] + 1j * v[:, 7]
        cells[tuple(int(x) for x in Rk)] = (H if kind == "SOC" else H.real, S)
    cells = dict(sorted(cells.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0])))
    return cells, kind


def write_basis(path, d, spins):
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for ia, l, m in d["orbitals"]:
                b += 1
                x = d["xa"][ia]
                f.write(f"{b}   {d['species'][ia]}   {x[0]:.8f}   {x[1]:.8f}   {x[2]:.8f}   {l}   {m}   {spin}   "
                        f"{orbital_name(l, m)}\n")


# ------------------------------------------------------------------ tight-binding file: text or binary (--format)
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




###############################################################################
# --rmatrix: position matrix of the SIESTA basis
#
# X_ij(R) = <phi_i,0| r |phi_j,R> (Angstrom, absolute coordinates, the frame
# of basis_set-*), with phi_i,0 orbital i of the home cell and phi_j,R
# orbital j of the cell R, written as <name>-<TYPE>_r.dat in the layout of Wannier90's
# seedname_r.dat (which WanTiBEXOS' rmn_read parses). It is the matrix of
# the non-orthogonal SIESTA basis, not of orthonormal Wannier functions, so
# WanTiBEXOS reads it as BSE_CENTER_FILE with DFT=S for the part of the
# optical dipole that H(R), S(R) and the orbital centres miss, the dipoles
# <phi_i|r - (r_i + r_j)/2|phi_j> between basis orbitals (the kernel takes
# the orbital centres of basis_set-*).
# It needs the basis functions, here the ones siesta2wtb-hsx.py reads from the
# *.ion.xml files next to the HSX file (no sisl).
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



# ------------------------------------------------------------------ basis functions (--rmatrix, --formfactor)
# The orbitals of the *.ion.xml files SIESTA writes next to the run (SIESTA 4 and 5), built as sisl builds them
# (siesta2wtb.py uses sisl): the radial table holds R(r)/r^l on r = i*delta (bohr); phi(r) = f(|r|) Y_lm(r) with
# f(r) = table(r) r^l (bohr^-3/2 -> A^-3/2), a cubic spline through the points (scipy UnivariateSpline, k=3, s=0),
# zero beyond the cutoff radius of the file; Y_lm the real harmonics of SIESTA (sisl's _rspherical_harm) times (-1)^m, m = -l..l
# for each (n, l, zeta), in the order of the file.
def _ylm_factor(l, m):
    from math import factorial, pi, sqrt
    if m == 0:
        return sqrt((2 * l + 1) / (4 * pi))
    if m < 0:
        return -sqrt(2 * (2 * l + 1) / (4 * pi) * factorial(l - m) / factorial(l + m)) * (-1) ** m
    return sqrt(2 * (2 * l + 1) / (4 * pi) * factorial(l - m) / factorial(l + m))


class Orbital:
    """one basis function: l, m, cutoff R (A), psi(vectors from the centre, A)"""

    def __init__(self, n, l, m, zeta, r, f, R):
        from scipy.interpolate import UnivariateSpline
        self.n, self.l, self.m, self.zeta, self.R = n, l, m, zeta, R
        self.spline = UnivariateSpline(r, f, k=3, s=0, ext=1, check_finite=False)
        self.fac = _ylm_factor(l, m) * (-1) ** m      # the sign of basis_set-*, as in matrices()

    def psi(self, v):
        from scipy.special import lpmv
        v = np.asarray(v, float)
        shape = v.shape[:-1]
        v = v.reshape(-1, 3)
        r = np.sqrt((v * v).sum(1))
        out = np.zeros(len(v))
        idx = np.nonzero(r <= self.R)[0]
        if len(idx):
            rr = r[idx]
            cphi = np.where(rr > 0, v[idx, 2] / np.where(rr > 0, rr, 1), 1.0)
            y = self.fac * lpmv(self.m, self.l, cphi)
            if self.m != 0:
                th = np.arctan2(v[idx, 1], v[idx, 0])
                y = y * (np.sin(self.m * th) if self.m < 0 else np.cos(self.m * th))
            out[idx] = self.spline(rr) * y
        return out.reshape(shape)


def read_ion_xml(path):
    """[Orbital] of a <label>.ion.xml file, m = -l..l for each (n, l, zeta)"""
    import xml.etree.ElementTree as ET
    root = ET.parse(path).getroot()
    out = []
    for orb in root.find("paos"):
        n, l, z = int(orb.get("n")), int(orb.get("l")), int(orb.get("z"))
        rad = orb.find("radfunc")
        npts, delta = int(rad.find("npts").text), float(rad.find("delta").text)
        dat = np.array(rad.find("data").text.split(), float)
        r = np.arange(npts) * delta
        f = dat[1::2] * r ** l / BOHR ** 1.5
        cut = rad.find("cutoff")
        R = float(cut.text) * BOHR if cut is not None else r[np.nonzero(np.abs(f) > 0)[0][-1]] * BOHR
        for m in range(-l, l + 1):
            out.append(Orbital(n, l, m, z, r * BOHR, f, R))
    return out


def basis_functions(d, hsx, ion_dir=None):
    """[Orbital] of every orbital of the model (unit cell) from the *.ion.xml files of the species"""
    folder = ion_dir or os.path.dirname(os.path.abspath(hsx))
    cache, out = {}, []
    for ia, sp in enumerate(d["species"]):
        if sp not in cache:
            p = os.path.join(folder, sp + ".ion.xml")
            if not os.path.exists(p):
                raise SystemExit(f"--rmatrix/--formfactor need the basis functions: {p} not found (SIESTA writes "
                                 "<label>.ion.xml next to the run; --ion-dir points to another folder)")
            cache[sp] = read_ion_xml(p)
        out += cache[sp]
    got = [(o.l, o.m) for o in out]
    want = [(l, m) for _, l, m in d["orbitals"]]
    if got != want:
        raise SystemExit("the *.ion.xml files do not give the orbitals of the HSX file (different basis?)")
    return out


def position_matrix(d, orbs, Rs, n=24):
    """{R: X (no, no, 3)} = <phi_i,0| r |phi_j,R> (A, r from the origin) and {R: S} of the same quadrature
    (siesta2wtb.py's position_matrix, on the lattice vectors Rs of the model)"""
    xa, cell, atoms = d["xa"], d["cell"], np.array([ia for ia, _, _ in d["orbitals"]])
    no = len(orbs)
    X, Sq = {}, {}
    for R in Rs:
        Rc = np.array(R) @ cell
        Xr, Sr = np.zeros((no, no, 3)), np.zeros((no, no))
        for a in range(len(xa)):
            oa = np.nonzero(atoms == a)[0]
            for b in range(len(xa)):
                ob = np.nonzero(atoms == b)[0]
                A, B = xa[a], xa[b] + Rc
                q = _pair_quadrature(A, B, [orbs[i].R for i in oa], [orbs[j].R for j in ob], n)
                if q is None:
                    continue
                pts, w = q
                fa = np.array([orbs[i].psi(pts - A) for i in oa]) * w
                fb = np.array([orbs[j].psi(pts - B) for j in ob])
                Sr[np.ix_(oa, ob)] = fa @ fb.T
                for c in range(3):
                    Xr[oa[:, None], ob, c] = (fa * pts[:, c]) @ fb.T
        X[R], Sq[R] = Xr, Sr
    return X, Sq


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"siesta2wtb-hsx.py: <m,0|r|n,R> (Angstrom) of the SIESTA basis of {source}\n")
        f.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s else zero
                            f.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s * no + n_ + 1)
                                    + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


def formfactor_file(path, d, orbs, SR, nspin, mesh, ecut, spacing, yes):
    """<name>-<TYPE>_ff.bin on a grid (siesta2wtb.py's code); returns the grid and max |F(R;0) - S(R)|"""
    lat, no = d["cell"], len(orbs)
    atoms = np.array([ia for ia, _, _ in d["orbitals"]])
    tau = d["xa"][atoms]
    rad = np.array([o.R for o in orbs])
    periodic = [any(R[i] != 0 for R in SR) for i in range(3)]
    R = lattice_vectors(lat, tau, rad, periodic=periodic)
    Qd, Qe = direct_q(lat, mesh), exchange_g(lat, ecut)
    confirm_size(path, nspin * no, len(R), len(Qd) + len(Qe), yes, len(Qd), len(Qe))
    grid = Grid.with_spacing(lat, spacing)
    groups = []
    for a in range(len(d["xa"])):
        oa = np.nonzero(atoms == a)[0]
        A = d["xa"][a]
        rmax = max(orbs[i].R for i in oa)
        lo, shape = grid.box(A, rmax)
        pts = grid.points(lo, shape).reshape(-1, 3) - A
        values = np.array([orbs[i].psi(pts) for i in oa], dtype=np.float32)
        groups.append(Group(oa, A, rmax, lo, values.reshape((len(oa),) + tuple(shape))))
    writer = FFWriter(path, lat, np.vstack([tau] * nspin), R, np.vstack([Qd, Qe]), len(Qd), mesh, ecut)
    compute(writer, grid, groups, R, [(Qd, 0), (Qe, len(Qd))], offsets=[s * no for s in range(nspin)])
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        S = SR.get(tuple(int(v) for v in Rv), 0.0)
        dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR, :no, :no]).T - S).max()))
    return grid, dS


# ------------------------------------------------------------------ main
def convert(hsx, outdir=".", name="siesta", efermi=None, xv=None, eig=None, fmt="text", rmatrix=False,
            formfactor=None, ff_ecut=100.0, ff_spacing=0.15, yes=False, ion_dir=None, orbitals=False):
    d = read_hsx(str(hsx), xv, eig, efermi)
    cells, kind = matrices(d)
    print(f"siesta2wtb-hsx: HSX version {d['version']}, {kind}{' (non-collinear)' if d['nspin'] == 4 else ''}, "
          f"{len(d['xa'])} atoms, {d['no']} orbitals, {len(cells)} R vectors, E_F = {d['Ef']:.6f} eV "
          f"({'--efermi' if efermi is not None else ('HSX file' if d['version'] else 'EIG file')}); file holds H - E_F S")
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    tb, layout = write_tb_file(out / f"{name}-{kind}.dat", kind, d["cell"], cells, fmt)
    write_basis(out / f"basis_set-{kind}", d, (0,) if kind == "NP" else (1, -1))
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {layout}), {out / f'basis_set-{kind}'}")
    if rmatrix or orbitals or formfactor is not None:
        orbs = basis_functions(d, str(hsx), ion_dir)
        no = d["no"]
        SR = {R: S[:no, :no] for R, (_, S) in cells.items()}
        nspin = 1 if kind == "NP" else 2
    if orbitals:
        of = [[o for o, (ia, _, _) in zip(orbs, d["orbitals"]) if ia == a] for a in range(len(d["xa"]))]
        write_orbitals(out / f"{name}-{kind}_orb.npz", d["cell"], kind, out / f"basis_set-{kind}",
                       [(x, max(o.R for o in oa), lambda v, oa=oa: np.array([o.psi(v) for o in oa]), len(oa))
                        for x, oa in zip(d["xa"], of)])
    if rmatrix:
        X, Sq = position_matrix(d, orbs, list(cells))
        dS = max(np.abs(Sq[R] - SR[R]).max() for R in SR)
        rfile = out / f"{name}-{kind}_r.dat"
        write_rmatrix(rfile, X, nspin, os.path.abspath(str(hsx)))
        print(f"written: {rfile} (BSE_CENTER_FILE); max |S(quadrature) - S(SIESTA)| = {dS:.1e}")
    if formfactor is not None:
        ffile = out / f"{name}-{kind}_ff.bin"
        grid, dS = formfactor_file(ffile, d, orbs, SR, nspin, tuple(formfactor), ff_ecut, ff_spacing, yes)
        print(f"written: {ffile} (BSE_FF_FILE; grid {grid.M[0]}x{grid.M[1]}x{grid.M[2]} per cell); "
              f"max |F(R;0) - S(SIESTA)| = {dS:.1e}")
    return cells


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
    ap.add_argument("hsx", help="the HSX file of the run (SaveHS true)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="siesta", help="prefix of the TB file [siesta]")
    ap.add_argument("--efermi", type=float, default=None,
                    help="energy zero in eV [the Fermi level of the HSX file; SIESTA <= 4.1: first line of the .EIG file]")
    ap.add_argument("--xv", default=None,
                    help="HSX files of SIESTA <= 4.1 only: the .XV file of the run, for the cell and the positions "
                         "[<HSX name>.XV]")
    ap.add_argument("--eig", default=None,
                    help="HSX files of SIESTA <= 4.1 only: the .EIG file of the run, for the Fermi level [<HSX name>.EIG]")
    ap.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    ap.add_argument("--rmatrix", action="store_true",
                    help="also write <name>-<TYPE>_r.dat, the position matrix <i,0|r|j,R> of the basis (BSE_CENTER_FILE), "
                         "by real-space quadrature of the orbitals of the *.ion.xml files")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <name>-<TYPE>_ff.bin, the form factors <i,0|exp(iQ.r)|j,R> of the basis (BSE_FF_FILE) "
                         "for the direct term of the BSE on the --mesh k mesh and the exchange term up to --ff-ecut")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0,
                    help="--formfactor: exchange-term G vectors up to this energy, eV [100]")
    ap.add_argument("--ff-spacing", type=float, default=0.15, help="--formfactor: real-space grid spacing, Angstrom [0.15]")
    ap.add_argument("--yes", action="store_true",
                    help="--formfactor: do not ask before writing a form factor file larger than 1 GB")
    ap.add_argument("--ion-dir", default=None,
                    help="--rmatrix/--formfactor: folder of the <label>.ion.xml files [the folder of the HSX file]")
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
    convert(a.hsx, a.outdir, a.name, a.efermi, a.xv, a.eig, a.format, a.rmatrix, a.mesh if a.formfactor else None,
            a.ff_ecut, a.ff_spacing, a.yes, a.ion_dir, a.orbitals)


if __name__ == "__main__":
    main()
    ff_only_finish()
