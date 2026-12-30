#!/usr/bin/env python3
"""Turbomole (riper, periodic Kohn-Sham with Gaussians) -> WanTiBEXOS tight-binding file and basis file.

    python turbomole2wtb.py RUNDIR [-o OUTDIR] [--name turbomole] [--efermi EV] [--format text|binary]
                            [--rmatrix] [--formfactor --mesh NGX NGY NGZ [--ff-ecut 100] [--yes]]

RUNDIR is the folder of a converged riper run with a uniform k mesh ($kpoints nkpoints N1 [N2 [N3]]):
control, coord and the band files riper writes, RIPER.BANDS(.ENERGIES) and riper_bands.txt (NP: closed
shells; SP: $uhf) or 2C.RIPER.BANDS(.ENERGIES) and 2c_riper_bands.txt (SOC: two-component run, $riper
lghf on + $soghf, with a spin-orbit ECP). Writes

  <name>-<TYPE>.dat   H(R) - E_F S(R) and S(R) in the non-orthogonal WanTiBEXOS layout (DFT= S), eV and
                      Angstrom, Fermi level 0 (TYPE: NP, SP or SOC; SP: up block then down; SOC: 2n x 2n,
                      spin up block first); <name>-<TYPE>.bin with --format binary
  basis_set-<TYPE>    bindex species x y z l m spin orbital
  <name>-<TYPE>_r.dat with --rmatrix: <m,0|r|n,R> (Angstrom, absolute; analytic, PySCF)
  <name>-<TYPE>_ff.bin with --formfactor: <m,0|exp(iQ.r)|n,R> (BSE_FF_FILE; analytic, PySCF)

riper prints neither the Kohn-Sham nor the overlap matrix, but it keeps the converged orbitals of all
bands of every k point. The interface rebuilds the overlap S(k) from the basis set of the control file
(PySCF), checks C(k)^+ S(k) C(k) = 1 (this fixes the order and signs of the basis functions) and gets
H(k) = S(k) C(k) eps(k) C(k)^+ S(k), exact when C is square (all bands). H(R) = (1/N) sum_k e^{-ik.R} H(k)
on the mesh, R taken for each pair of atoms as the shortest image in the supercell of the mesh (exact
when the supercell covers the range of the basis; the script compares its eigenvalues with riper's at
the k points riper adds off the mesh, Gamma for even meshes). S(R) is computed exactly in real space.

Conventions found against the band files (Turbomole 7.8):
  * RIPER.BANDS: Fortran unformatted, little endian; record 1 = 8 int32 (nk 0 nbf 0 nbf*nbands 0 nspin 0);
    then, per k point, a record with Re C and one with Im C, (nbf, nbands, nspin) in column order.
    2C.RIPER.BANDS: the same with nbands = 2 nbf and the two spin components of each spinor as the last
    index (spin up rows, then spin down). *.ENERGIES:
    record 2 = the band energies (Hartree), (nbands, nk, nspin). k points (fractional) in riper_bands.txt.
  * k mesh: Monkhorst-Pack, shifted by half a step for even N (not Gamma-centred), only the k points
    distinct under time reversal in NP/SP (H(-k) = H(k)^*), all of them in the two-component run; riper
    adds Gamma for even meshes (used only for the check).
  * Bloch sums e^{+ik.T} over the atoms at the positions of coord; basis functions atom by atom (coord
    order), shells in the order of the basis set, real spherical functions p: x y z; d: z2 xz yz xy x2-y2;
    f: z3 xz2 yz2 xyz z(x2-y2) x(x2-3y2) and -y(3x2-y2) (sign opposite to PySCF's): the interface changes
    the sign of that function in H, S (and r, F), so the names of the basis file are exact.
  * Lattice: $cell (|a| [|b| gamma] or a b c alpha beta gamma, a along x and b in the xy plane) or
    $lattice, bohr or angs; the non-periodic directions get a vacuum vector (extent of the atoms + 20 A)
    in the files.

Energy zero: the Fermi level riper prints (midgap for insulators), or --efermi.
Needs numpy, scipy and PySCF (pyscf.pbc).
"""
import argparse
import itertools
import os
import re
import struct
import sys
from pathlib import Path

import numpy as np

HARTREE = 27.211386245988
BOHR = 0.529177210903
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}
# Turbomole's order of the spherical components: (m, sign) of each function, m = -l..l as in sisl
# (PySCF: p x y z, l >= 2 m = -l..l)
TM_LM = {0: [(0, 1)],
         1: [(1, 1), (-1, 1), (0, 1)],
         2: [(0, 1), (1, 1), (-1, 1), (-2, 1), (2, 1)],
         3: [(0, 1), (1, 1), (-1, 1), (-2, 1), (2, 1), (3, 1), (-3, -1)]}
LMAP = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4}


def orbital_name(l, m):
    return ORBITAL_NAME.get((int(l), int(m)), "l%dm%d" % (int(l), int(m)))


# ------------------------------------------------------------------ the riper run
def control_section(rundir, key, text=None):
    """lines of the data group $key (after the $key line, which is returned first), following file=..."""
    text = text if text is not None else open(os.path.join(rundir, "control")).read()
    lines = text.splitlines()
    for i, l in enumerate(lines):
        if re.match(r"^\$" + re.escape(key) + r"(\s|$)", l):
            m = re.search(r"file=(\S+)", l)
            if m:
                return control_section(rundir, key, open(os.path.join(rundir, m.group(1))).read())
            body = []
            for l2 in lines[i + 1:]:
                if l2.startswith("$"):
                    break
                body.append(l2)
            return [l] + body
    return None


def read_basis(rundir):
    """{element: [(l, [(exponent, coefficient)])]} from $basis (shells in the order of the file)"""
    lines = [l for l in control_section(rundir, "basis")[1:] if l.strip() and not l.strip().startswith("#")]
    basis, i = {}, 0
    while i < len(lines):
        if lines[i].strip() == "*":
            i += 1
            continue
        el = lines[i].split()[0].lower()
        i += 1
        if lines[i].strip() == "*":
            i += 1
        shells = []
        while i < len(lines) and lines[i].strip() != "*":
            if lines[i].lstrip().startswith("->"):
                raise SystemExit(f"$basis: '->' references are not supported (let define expand the basis)")
            n, l = lines[i].split()[:2]
            prim = [tuple(float(x) for x in lines[i + 1 + j].replace("D", "E").split()[:2]) for j in range(int(n))]
            shells.append((LMAP[l.lower()], prim))
            i += 1 + int(n)
        basis[el] = shells
        i += 1
    return basis


def read_geometry(rundir):
    """atoms [(element, xyz bohr)], lattice (3, 3) bohr, periodic flags"""
    atoms = []
    for l in control_section(rundir, "coord")[1:]:
        p = l.split()
        if len(p) >= 4:
            atoms.append((re.sub(r"[^a-z]", "", p[3].lower()), np.array([float(x) for x in p[:3]])))
    sec = control_section(rundir, "periodic")
    dim = int(sec[0].split()[1]) if sec else 0
    if dim == 0:
        raise SystemExit("not a periodic run ($periodic missing)")
    lat = np.zeros((3, 3))
    cell = control_section(rundir, "cell")
    if cell is not None:
        unit = 1 / BOHR if re.search(r"\bang", cell[0]) else 1.0
        v = [float(x) for x in " ".join(cell[1:]).split()]
        if dim == 1:
            lat[0, 0] = v[0] * unit
        elif dim == 2:
            a, b, g = v[0] * unit, v[1] * unit, np.radians(v[2])
            lat[0] = [a, 0, 0]
            lat[1] = [b * np.cos(g), b * np.sin(g), 0]
        else:
            a, b, c = (x * unit for x in v[:3])
            al, be, g = np.radians(v[3:6])
            lat[0] = [a, 0, 0]
            lat[1] = [b * np.cos(g), b * np.sin(g), 0]
            cx = c * np.cos(be)
            cy = c * (np.cos(al) - np.cos(be) * np.cos(g)) / np.sin(g)
            lat[2] = [cx, cy, np.sqrt(c * c - cx * cx - cy * cy)]
    else:
        sec = control_section(rundir, "lattice")
        if sec is None:
            raise SystemExit("no $cell or $lattice in control")
        unit = 1 / BOHR if re.search(r"\bang", sec[0]) else 1.0
        rows = [[float(x) for x in l.split()] for l in sec[1:] if l.strip()]
        for i in range(dim):
            lat[i, :dim] = np.array(rows[i][:dim]) * unit
    xyz = np.array([p for _, p in atoms])
    for i in range(dim, 3):            # vacuum vectors for the non-periodic directions
        lat[i, i] = np.ptp(xyz[:, i]) + 20.0 / BOHR
    return atoms, lat, [i < dim for i in range(3)]


def kmesh(rundir, dim):
    sec = control_section(rundir, "kpoints")
    for l in (sec or [])[1:]:
        p = l.split()
        if p and p[0] == "nkpoints":
            N = [int(x) for x in p[1:1 + dim]]
            return np.array(N + [1] * (3 - dim))
    raise SystemExit("$kpoints nkpoints N1 [N2 [N3]] not found: a uniform k mesh is needed")


def fortran_records(path):
    b = open(path, "rb").read()
    p, out = 0, []
    while p < len(b):
        n = struct.unpack("<i", b[p:p + 4])[0]
        if p + 8 + n > len(b) or struct.unpack("<i", b[p + 4 + n:p + 8 + n])[0] != n:
            raise SystemExit(f"{path}: not a Fortran unformatted file (bad record marker at byte {p})")
        out.append(b[p + 4:p + 4 + n])
        p += n + 8
    return out


def read_bands(rundir, two_c):
    """C (nspin, nk, nrow, nbands) complex, eps (nspin, nk, nbands) Hartree, kfrac (nk, 3)"""
    pre = "2C." if two_c else ""
    recs = fortran_records(os.path.join(rundir, pre + "RIPER.BANDS"))
    nk, _, nbf, _, nn, _, ns, _ = struct.unpack("<8i", recs[0])
    if two_c:
        nrow = nb = 2 * nbf
        nspin = 1
    else:
        nrow, nb, nspin = nbf, nn // nbf, ns
    C = np.empty((nspin, nk, nrow, nb), complex)
    for ik in range(nk):
        x = np.frombuffer(recs[1 + 2 * ik], "<f8") + 1j * np.frombuffer(recs[2 + 2 * ik], "<f8")
        x = x.reshape(ns, nb, nbf).transpose(0, 2, 1)      # Fortran (nbf, nbands, nspin)
        C[:, ik] = np.vstack(list(x)) if two_c else x      # spinors: spin up rows, then spin down
    eps = np.frombuffer(fortran_records(os.path.join(rundir, pre + "RIPER.BANDS.ENERGIES"))[1], "<f8")
    eps = eps.reshape(nspin, nk, nb)                       # Fortran (nbands, nk, nspin)
    txt = os.path.join(rundir, ("2c_" if two_c else "") + "riper_bands.txt")
    kfrac = np.array([[float(x) for x in l.split()[1:4]] for l in open(txt) if l.startswith("k-point")])
    if len(kfrac) != nk:
        raise SystemExit(f"{txt}: {len(kfrac)} k points, the band file {nk}")
    return C, eps, kfrac, nbf


def fermi_level(rundir):
    """the last 'Fermi level' riper prints (Hartree), or None"""
    ef = None
    try:
        for l in open(os.path.join(rundir, "riper.out"), errors="replace"):
            m = re.match(r"\s*Fermi level\s*=\s*(\S+)", l)
            if m:
                ef = float(m.group(1))
    except OSError:
        pass
    return ef


# ------------------------------------------------------------------ basis (PySCF)
def build_cell(atoms, lat, periodic, basis):
    """PySCF Cell of the atoms and basis (no ECP: only the basis functions matter), idx and sign
    (Turbomole function i = sign[i] * PySCF function idx[i]) and labels [(element, xyz bohr, l, m)]"""
    from pyscf.pbc import gto
    missing = sorted({el for el, _ in atoms if el not in basis})
    if missing:
        raise SystemExit(f"no basis set for {', '.join(missing)} in $basis")
    names = [(f"{el.capitalize()}{i}", p) for i, (el, p) in enumerate(atoms)]
    bas = {f"{el.capitalize()}{i}": [[l] + [list(q) for q in prim] for l, prim in basis[el]]
           for i, (el, _) in enumerate(atoms)}
    cell = gto.Cell()
    cell.unit = "B"
    cell.atom = names
    cell.basis = bas
    cell.a = lat
    cell.dimension = 3          # only a container of the basis and lattice (vacuum vectors in the other directions)
    from pyscf.gto import charge
    cell.spin = int(sum(charge(el.capitalize()) for el, _ in atoms)) % 2
    cell.precision = 1e-12
    cell.verbose = 0
    cell.build(False, False)
    idx, sign, labels, off = [], [], [], 0
    for ia, (el, p) in enumerate(atoms):
        for l, _ in basis[el]:
            if l not in TM_LM:
                raise SystemExit(f"shells with l = {l} are not supported")
            pys = [1, -1, 0] if l == 1 else list(range(-l, l + 1))       # PySCF's m order
            for m, s in TM_LM[l]:
                idx.append(off + pys.index(m))
                sign.append(s)
                labels.append((el, p, l, m))
            off += 2 * l + 1
    if off != cell.nao_nr():
        raise SystemExit(f"basis: {off} functions here, PySCF {cell.nao_nr()}")
    return cell, np.array(idx), np.array(sign, float), labels


def overlap_k(cell, idx, sign, kfrac, periodic, tol=1e-12):
    """S(k) = sum_R e^{2 pi i k.R} S(R) over the R (periodic directions) where some pair of shells overlaps
    (PySCF's cutoff radii at precision tol); real-space sums, so any dimension works"""
    lat = cell.lattice_vectors()
    rads = [atom_radius(cell, a, tol) / BOHR for a in range(cell.natm)]
    Rs = [tuple(int(x) for x in R) for R in lattice_vectors(lat, cell.atom_coords(), rads, periodic)]
    SR = overlap_R(cell, idx, sign, Rs)
    return np.array([sum(np.exp(2j * np.pi * np.dot(k, R)) * SR[R] for R in Rs) for k in kfrac])


def shifted_mol(cell, R):
    """the atoms of the cell translated by the lattice vector R (integers), as a molecule"""
    from pyscf import gto as mgto
    A = cell.lattice_vectors()
    m = mgto.Mole()
    m.atom = [(cell.atom_symbol(i), cell.atom_coord(i) + np.asarray(R) @ A) for i in range(cell.natm)]
    m.basis, m.unit, m.cart, m.verbose = cell._basis, "Bohr", False, 0
    m.spin = cell.spin
    return m.build(False, False)


def overlap_R(cell, idx, sign, Rs):
    from pyscf import gto as mgto
    m0 = shifted_mol(cell, (0, 0, 0))
    ss = np.outer(sign, sign)
    return {R: mgto.intor_cross("int1e_ovlp", m0, shifted_mol(cell, R))[np.ix_(idx, idx)] * ss for R in Rs}


# ------------------------------------------------------------------ H(k) -> H(R)
def hamiltonian_k(C, eps, Sk, two_c):
    """H(k) = S C eps C^+ S per spin and k (spinors: S = 1_2 x S); returns H (nspin, nk, n, n) and the largest
    |C^+ S C - 1|"""
    nspin, nk = C.shape[:2]
    S = np.array([np.kron(np.eye(2), s) for s in Sk]) if two_c else Sk
    H = np.empty((nspin, nk) + S.shape[1:], complex)
    err = 0.0
    for s in range(nspin):
        for i in range(nk):
            SC = S[i] @ C[s, i]
            err = max(err, float(abs(C[s, i].conj().T @ SC - np.eye(C.shape[3])).max()))
            H[s, i] = (SC * eps[s, i]) @ SC.conj().T
    return H, err


def on_mesh(kf, N):
    shift = 0.5 * (N % 2 == 0)
    x = kf * N + shift
    return bool(np.all(np.abs(x - np.round(x)) < 1e-6))


def unfold(H, kfrac, N, two_c):
    """{mesh index tuple: H (nspin, n, n)} on the full mesh: H(-k) = H(k)^* (NP/SP) or Theta H(k)^* Theta^+
    (spinors, Theta = i sigma_y)"""
    n = H.shape[-1]
    U = np.kron(np.array([[0, 1], [-1, 0]]), np.eye(n // 2)) if two_c else None
    shift = 0.5 * (N % 2 == 0)
    out = {}
    for ik, kf in enumerate(kfrac):
        if not on_mesh(kf, N):
            continue
        for sgn in (1, -1):
            key = tuple(int(x) % int(m) for x, m in zip(np.round(sgn * kf * N + shift), N))
            if key in out:
                continue
            h = H[:, ik] if sgn == 1 else (np.array([U @ x.conj() @ U.T for x in H[:, ik]]) if two_c
                                           else H[:, ik].conj())
            out[key] = h
    if len(out) != int(np.prod(N)):
        raise SystemExit(f"{len(out)} of {int(np.prod(N))} k points of the mesh {N.tolist()} after time reversal")
    return out


def real_space(Hmesh, N, lat, periodic, atom_of, xyz):
    """{R: H(R) (nspin, n, n)} with R the shortest image of each pair of atoms in the supercell of the mesh
    (equivalent images share the element); evaluated at R itself (h(R + N) = -h(R) on a shifted mesh)"""
    shift = 0.5 * (N % 2 == 0)
    keys = np.array(list(Hmesh))
    kf = (keys - shift) / N
    kf = (kf + 0.5) % 1 - 0.5
    Hs = np.array([Hmesh[tuple(k)] for k in keys])            # (nk, nspin, n, n)
    nat = len(xyz)
    n = Hs.shape[-1]
    natom_of = np.asarray(atom_of)
    shifts = [s for s in itertools.product(*[(-1, 0) if p else (0,) for p in periodic])]
    out = {}
    for Rg in itertools.product(*[range(int(x)) for x in N]):
        for a in range(nat):
            for b in range(nat):
                cands = [np.array(Rg) + np.array(s) * N for s in shifts]
                d = [np.linalg.norm(xyz[b] + c @ lat - xyz[a]) for c in cands]
                best = min(d)
                ties = [c for c, x in zip(cands, d) if x - best < 1e-6]
                ma, mb = natom_of == a, natom_of == b
                blk = Hs[:, :, ma][:, :, :, mb]
                for R in ties:
                    ph = np.exp(-2j * np.pi * kf @ R)
                    h = np.einsum("k,ksij->sij", ph, blk) / len(keys) / len(ties)
                    R = tuple(int(x) for x in R)
                    out.setdefault(R, np.zeros(Hs.shape[1:], complex))[:, np.ix_(ma, mb)[0], np.ix_(ma, mb)[1]] += h
    return dict(sorted(out.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0])))


def bands_at(cells, SR, kf, two_c):
    from scipy.linalg import eigh
    out = []
    nspin = next(iter(cells.values())).shape[0]
    for s in range(nspin):
        H = sum(np.exp(2j * np.pi * np.dot(kf, R)) * h[s] for R, h in cells.items())
        S = sum(np.exp(2j * np.pi * np.dot(kf, R)) * SR[R] for R in cells)
        if two_c:
            S = np.kron(np.eye(2), S)
        out.append(eigh(H, S, eigvals_only=True))
    return np.array(out)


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


def write_basis(path, labels, spins):
    with open(path, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for el, p, l, m in labels:
                b += 1
                x = p * BOHR
                f.write(f"{b}   {el.capitalize()}   {x[0]:.8f}   {x[1]:.8f}   {x[2]:.8f}   {l}   {m}   {spin}   "
                        f"{orbital_name(l, m)}\n")


# ------------------------------------------------------------------ position matrix (--rmatrix)
def position_matrix(cell, Rs, idx, sign):
    """{R: X (n, n, 3)} in A, X_ij(R) = <i,0| r |j,R>, r from the origin (int1e_r, analytic), and the analytic
    overlap {R: S} of the same functions"""
    from pyscf import gto as mgto
    m0 = shifted_mol(cell, (0, 0, 0))
    ss = np.outer(sign, sign)
    out, Sa = {}, {}
    with m0.with_common_orig((0.0, 0.0, 0.0)):
        for R in Rs:
            m2 = shifted_mol(cell, R)
            X = np.moveaxis(mgto.intor_cross("int1e_r", m0, m2), 0, -1)
            out[R] = X[np.ix_(idx, idx)] * ss[:, :, None] * BOHR
            Sa[R] = mgto.intor_cross("int1e_ovlp", m0, m2)[np.ix_(idx, idx)] * ss
    return out, Sa


def r_checks(X, Sa, tau, lat):
    """max |<i|r|i> - tau_i| and max |X_ij(R) - X_ji(-R) - R S_ij(R)| (analytic S): A"""
    dd = np.abs(np.einsum("iic->ic", X[(0, 0, 0)]) - tau).max()
    dt = max(np.abs(X[R] - np.transpose(X[tuple(-x for x in R)], (1, 0, 2))
                    - Sa[R][:, :, None] * (np.array(R) @ lat)).max() for R in X if tuple(-x for x in R) in X)
    return dd, dt


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as f:
        f.write(f"turbomole2wtb.py: <m,0|r|n,R> (Angstrom) of the basis of {source}\n")
        f.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s else zero
                            f.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s * no + n_ + 1)
                                    + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


# ------------------------------------------------------------------ form factors (--formfactor)
# The Q sets, lattice vectors and the file writer are copied verbatim from wtb_formfactor.py (via
# crystal2wtb.py/pyscf2wtb.py; if they change there, change them here too). F_mn(R; Q) = <m,0| exp(iQ.r) |n,R>,
# r from the origin of the lattice; Q: the vectors of the BSE mesh (shortest images, as bse_q_images of
# WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= ff_ecut, computed analytically (PySCF ft_aopair); only the
# periodic directions are kept (G and R). File <name>-<TYPE>_ff.bin: 'WTBFF001'; norb, nR, nQ, ndir, nexc,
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


def atom_radius(cell, a, precision=1e-8):
    """the largest cutoff radius (A) of the shells of atom a (pyscf.pbc.gto.cell.bas_rcut)"""
    from pyscf.pbc.gto.cell import bas_rcut
    return max(bas_rcut(cell, ib, precision) for ib in range(cell.nbas) if cell.bas_atom(ib) == a) * BOHR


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


def formfactor_file(path, cell, idx, sign, atom_of, SR, nspin, mesh, ecut, yes, periodic, tol=1e-8):
    """<name>-<TYPE>_ff.bin by PySCF's analytic Fourier transform of Gaussian pairs (ft_aopair, as
    crystal2wtb.py): F_mn(R; Q) for a molecule made of the cell and the cell shifted by R, G = -Q; the same F on
    both spin blocks for SP and SOC. Returns the largest |F(R; 0) - S(R)|."""
    from pyscf import gto as mgto
    from pyscf.gto.ft_ao import ft_aopair
    lat = cell.lattice_vectors() * BOHR
    xyz = cell.atom_coords() * BOHR
    no = len(idx)
    rads = [atom_radius(cell, a, tol) for a in range(cell.natm)]
    tau = xyz[atom_of]
    R = lattice_vectors(lat, tau, np.array(rads)[atom_of], periodic=periodic)
    Qd, Qe = direct_q(lat, mesh), exchange_g(lat, ecut)
    Qe = Qe[np.all((Qe == 0) | np.array(periodic)[None, :], axis=1)]
    Qc = np.vstack([Qd, Qe])
    confirm_size(path, nspin * no, len(R), len(Qc), yes, len(Qd), len(Qe))
    Gv = -(Qc @ recip(lat)) * BOHR                           # 1/bohr, G = -Q
    writer = FFWriter(path, lat, np.vstack([tau] * nspin), R, Qc, len(Qd), mesh, ecut)
    m0 = shifted_mol(cell, (0, 0, 0))
    nb0 = m0.nbas
    ss = np.outer(sign, sign)
    for iR, Rv in enumerate(R):
        mm = mgto.conc_mol(m0, shifted_mol(cell, Rv))
        F = np.asarray(ft_aopair(mm, Gv, shls_slice=(0, nb0, nb0, 2 * nb0)))      # (nQ, n(cell 0), n(cell R))
        F = (F[:, idx][:, :, idx] * ss[None]).transpose(0, 2, 1).astype(np.complex64)   # (nQ, n, m)
        for s_ in range(nspin):
            writer.F[:, iR, s_ * no:(s_ + 1) * no, s_ * no:(s_ + 1) * no] = F
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        S = SR.get(tuple(int(x) for x in Rv))
        if S is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T[:no, :no] - S).max()))
    return dS, len(Qd), len(Qe)


# ------------------------------------------------------------------ main
def convert(rundir, outdir=".", name="turbomole", efermi=None, fmt="text", rmatrix=False, formfactor=None,
            ff_ecut=100.0, yes=False, orbitals=False):
    rundir = str(rundir)
    two_c = os.path.exists(os.path.join(rundir, "2C.RIPER.BANDS"))
    if not two_c and not os.path.exists(os.path.join(rundir, "RIPER.BANDS")):
        raise SystemExit(f"{rundir}: no RIPER.BANDS or 2C.RIPER.BANDS (a converged riper run with k points)")
    atoms, lat, periodic = read_geometry(rundir)
    N = kmesh(rundir, sum(periodic))
    basis = read_basis(rundir)
    cell, idx, sign, labels = build_cell(atoms, lat, periodic, basis)
    C, eps, kfrac, nbf = read_bands(rundir, two_c)
    if nbf != len(idx):
        raise SystemExit(f"the band file has {nbf} basis functions, the basis set of control {len(idx)}")
    # Turbomole's -y(3x2-y2) has the sign opposite to the real harmonic: change the sign of that function (a gauge
    # change, C -> D C) so that the matrices are in the functions the basis file names
    C = C * (np.tile(sign, 2) if two_c else sign)[None, None, :, None]
    sign = np.ones_like(sign)
    nspin = C.shape[0]
    kind = "SOC" if two_c else ("SP" if nspin == 2 else "NP")
    Sk = overlap_k(cell, idx, sign, kfrac, periodic)
    H, err = hamiltonian_k(C, eps, Sk, two_c)
    print(f"turbomole2wtb: {kind}, {len(atoms)} atoms, {nbf} basis functions, k mesh {'x'.join(map(str, N))}, "
          f"{len(kfrac)} k points in the band file; max |C^+ S C - 1| = {err:.1e}")
    if err > 1e-3:
        raise SystemExit("the basis set of control does not reproduce the orbitals of the band file (C^+ S C != 1): "
                         "different basis, atom order or an unsupported convention")
    if err > 1e-5:   # the right convention but an ill-conditioned overlap (nearly linearly dependent basis)
        print(f"WARNING: |C^+ S C - 1| = {err:.1e}: the overlap is ill-conditioned (nearly dependent basis functions); "
              "see the eigenvalue check below", file=sys.stderr)
    Hmesh = unfold(H, kfrac, N, two_c)
    atom_of = [i for i, (el, _) in enumerate(atoms) for l, _ in basis[el] for _ in range(2 * l + 1)]
    xyz = np.array([p for _, p in atoms])
    nn = H.shape[-1]
    ao = np.array(atom_of + atom_of) if two_c else np.array(atom_of)
    cellsH = real_space(Hmesh, N, lat, periodic, ao, xyz)
    SR = overlap_R(cell, idx, sign, list(cellsH))
    ef_h = efermi / HARTREE if efermi is not None else fermi_level(rundir)
    if ef_h is None:
        raise SystemExit("no 'Fermi level' in riper.out: give --efermi")
    # check: eigenvalues of H(R), S(R) at riper's k points (the ones off the mesh test the interpolation)
    devs_on, devs_off = [0.0], [0.0]
    for ik, kf in enumerate(kfrac):
        e = bands_at(cellsH, SR, kf, two_c)
        sel = eps[:, ik] < ef_h + 10.0 / HARTREE
        d = float(np.abs(e - eps[:, ik])[sel].max()) * HARTREE
        (devs_on if on_mesh(kf, N) else devs_off).append(d)
    im = max(abs(h.imag).max() for h in cellsH.values())
    print(f"   E_F = {ef_h * HARTREE:.6f} eV ({'--efermi' if efermi is not None else 'riper.out'}); {len(cellsH)} R vectors; "
          f"max |Im H(R)| = {im:.1e} eV" + ("" if two_c else " (dropped)"))
    print(f"   eigenvalues of H(R), S(R) x riper (bands up to E_F + 10 eV): on the mesh {max(devs_on):.1e} eV"
          + (f", off the mesh {max(devs_off):.1e} eV" if len(devs_off) > 1 else ""))
    if max(devs_off) > 1e-2:
        print("WARNING: the k mesh is too coarse for the range of the basis (eigenvalues off the mesh differ by "
              f"{max(devs_off):.1e} eV): use a denser mesh", file=sys.stderr)
    cells = {}
    for R, h in cellsH.items():
        S = np.kron(np.eye(2), SR[R]) if two_c else SR[R]
        if nspin == 2:
            Hb = np.zeros((2 * nn, 2 * nn), complex)
            Hb[:nn, :nn], Hb[nn:, nn:] = h[0], h[1]
            S = np.kron(np.eye(2), S)
        else:
            Hb = h[0]
        Hb = (Hb - ef_h * S) * HARTREE
        cells[R] = (Hb if two_c else Hb.real, S)
    latA = lat * BOHR
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    tb, layout = write_tb_file(out / f"{name}-{kind}.dat", kind, latA, cells, fmt)
    write_basis(out / f"basis_set-{kind}", labels, (0,) if kind == "NP" else (1, -1))
    print(f"written: {tb} (PARAMS_FILE, DFT= S; {layout}), {out / f'basis_set-{kind}'}")
    ns_blocks = 1 if kind == "NP" else 2
    if orbitals:
        write_orbitals(out / f"{name}-{kind}_orb.npz", latA, kind, out / f"basis_set-{kind}",
                       atom_functions(cell, atom_of, idx, sign))
    if rmatrix:
        X, Sa = position_matrix(cell, list(cellsH), idx, sign)
        dd, dt = r_checks(X, Sa, xyz[np.array(atom_of)] * BOHR, latA)
        rfile = out / f"{name}-{kind}_r.dat"
        write_rmatrix(rfile, X, ns_blocks, os.path.abspath(rundir))
        print(f"written: {rfile} (BSE_CENTER_FILE; analytic); max |<i|r|i> - tau_i| = {dd:.1e} A, "
              f"max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {dt:.1e} A")
    if formfactor is not None:
        ffile = out / f"{name}-{kind}_ff.bin"
        dF, nd, ne = formfactor_file(ffile, cell, idx, sign, np.array(atom_of), SR, ns_blocks, tuple(formfactor),
                                     ff_ecut, yes, periodic)
        print(f"written: {ffile} (BSE_FF_FILE; analytic, {nd} direct + {ne} exchange Q); max |F(R;0) - S(R)| = {dF:.1e}")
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
    ap.add_argument("rundir", help="folder of the converged riper run (control, coord, RIPER.BANDS* or 2C.RIPER.BANDS*, "
                                   "riper_bands.txt, riper.out)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder [.]")
    ap.add_argument("--name", default="turbomole", help="prefix of the TB file [turbomole]")
    ap.add_argument("--efermi", type=float, default=None,
                    help="energy zero in eV [the Fermi level printed in riper.out: midgap for insulators]")
    ap.add_argument("--format", choices=("text", "binary"), default="text", help=FORMAT_HELP)
    ap.add_argument("--rmatrix", action="store_true",
                    help="also write <name>-<TYPE>_r.dat, <m,0|r|n,R> of the basis (analytic, PySCF)")
    ap.add_argument("--formfactor", action="store_true",
                    help="also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis for the BSE "
                         "(analytic, PySCF; needs --mesh)")
    ap.add_argument("--mesh", type=int, nargs=3, default=None, metavar=("NGX", "NGY", "NGZ"),
                    help="--formfactor: the k-point mesh of the BSE (required)")
    ap.add_argument("--ff-ecut", type=float, default=100.0,
                    help="--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV (periodic directions only) [100]")
    ap.add_argument("--yes", action="store_true", help="--formfactor: write the file even when it exceeds 1 GB")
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
    convert(a.rundir, a.outdir, a.name, a.efermi, a.format, a.rmatrix, a.mesh if a.formfactor else None,
            a.ff_ecut, a.yes, a.orbitals)


if __name__ == "__main__":
    main()
    ff_only_finish()
