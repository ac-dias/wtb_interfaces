#Version
__version__ = "1.2.0"

# Import Library

import struct
import numpy as np
import os
import re
from glob import glob
from itertools import product
from tabulate import tabulate
import argparse
import sys

def print_header():
    print(fr"""
====================================================================
      WANTIBEXOS INTERFACES  |  MODULE: fhi2wtb
--------------------------------------------------------------------
   ↪ Version     : {__version__}
   ↪ Purpose     : Convert FHI-aims outputs into real-space H(R)
                   and prepare data for tight-binding models.
--------------------------------------------------------------------
   ->  Ready to Fourier your way through the Brillouin zone?
   ->  Let’s discretize, transform, and export like pros.
====================================================================
""")

def print_footer():
    print(r"""
====================================================================
   ✅  fhi2wtb completed all tasks successfully
--------------------------------------------------------------------
   ->   Output file: fhi_tb.ham
   ->   Use this in Wantibexos code.
--------------------------------------------------------------------
       Thanks for using Wantibexos Tools!
       Stay symmetric. Stay localized.
====================================================================
""")

def print_footer_kp():
    print(r"""
====================================================================
--------------------------------------------------------------------
   ->   Output file: k-points_for_FHI.dat
   ->   Use k-points in control.in in FHI code.
   ->   Active the flags in FHI:
            output hamiltonian_matrix
            output overlap_matrix
--------------------------------------------------------------------
       Thanks for using Wantibexos Tools!
       Stay symmetric. Stay localized.
====================================================================
""")




def write_fhi_static_kpoints(kpoints_reduced,mesh_k,filename="k-points_for_FHI.dat"):
    with open(filename, 'w') as f:
        f.write("# Monkhorst-Pack grid as individual k-points for FHI-aims\n")
        f.write("# Each path is a single k-point (start == end), no interpolation\n\n")
        f.write(f"Mesh_k: {mesh_k[0]}  {mesh_k[1]}  {mesh_k[2]}\n\n")
        f.write("Kpoint_fractional:\n")
        for k in kpoints_reduced:
            f.write(
                f"output band  {k[0]: .8f} {k[1]: .8f} {k[2]: .8f}   {k[0]: .8f} {k[1]: .8f} {k[2]: .8f}   2\n")
        f.write("End_Kpoint_fractional\n\n")
        f.write("!!!!!!!! Remember!!!!!!!!!\n")
        f.write("1- Copy and paste the points in control.in in FHI-aims\n")        
        f.write("2- Active the flags: \n    output hamiltonian_matrix\n    output overlap_matrix\n")
        f.write("!!!!!!!!!!!!!!!!!!!!!!!!!!\n\n")
        f.write("# End of file")



def read_lattice_vectors_from_geometry(filename="geometry.in"):
    """
    Read lattice vectors a1, a2, a3 from FHI-aims geometry.in file.

    Returns:
        a1, a2, a3: numpy arrays (shape = (3,))
    """
    lattice_vectors = []
    with open(filename, 'r') as f:
        for line in f:
            if line.strip().startswith('lattice_vector'):
                parts = line.strip().split()
                if len(parts) != 4:
                    raise ValueError(f"Invalid lattice_vector line: {line}")
                vec = [float(x) for x in parts[1:]]
                lattice_vectors.append(vec)
    if len(lattice_vectors) != 3:
        raise ValueError("Expected exactly 3 lattice_vector entries in geometry.in")
    a1, a2, a3 = map(np.array, lattice_vectors)
    return a1, a2, a3

def generate_monkhorst_pack_grid(nk,shift=False):
    """
    Create the Monkhorst-Pack a grid for k.
    """
    #verify if nk is odd
    k_mesh=[]
    icont=1
    for n in nk:
        if n % 2 == 0:
            k_mesh.append(n+1)
            print(f"\n[INFO] Adjust N{icont} to correct grid in Fourier Transform.")
            icont=icont+1
        else:
            k_mesh.append(n)
    if icont!= 1:
        print(f"\n[INFO] New grid: {k_mesh}\n")
    mesh = []
    for n in k_mesh:
        if shift==False:
            ks = (np.arange(n) + 0.5) / n - 0.5
        else:
            ks = np.arange(n) / n - 0.5
        mesh.append(ks)
    grid = np.meshgrid(*mesh, indexing='ij')
    h = np.stack([g.ravel() for g in grid], axis=-1)
    return h,k_mesh

def generate_R_vectors(nk, a1, a2, a3):
    """
    Generate the symmetric vectors R reduced Li and cartesianas R = L1*a1 + L2*a2 + L3*a3.
    """
    freq_lists = [np.fft.fftfreq(n, d=1) * n for n in nk]
    freq_lists = [freq.astype(int) for freq in freq_lists]
    R_red = list(product(*freq_lists))
    R_cart = [L[0]*a1 + L[1]*a2 + L[2]*a3 for L in R_red]
    return R_red, R_cart

def check_R_symmetry(R_list,k_list):
    R_set = {tuple(np.round(R, 8)) for R in R_list}
    for R in R_list:
        neg_R = tuple(np.round(-R, 8))
        if neg_R not in R_set:
            print(f"\n[FAIL] R = {R} does not have a corresponding -R!")
            return False
    print("\n[OK] All R vectors are symmetric with respect to the origin.")
    
    k_set = {tuple(np.round(k, 8)) for k in k_list}
    for k in k_list:
        neg_k = tuple(np.round(-k, 8))
        if neg_k not in k_set:
            print(f"\n[FAIL] k = {k} does not have a corresponding -k!")
            return False
    print("\n[OK] All R vectors are symmetric with respect to the origin.")
    return

def print_correspondence(kpoints_red, R_red, R_cart):
    """
    Sort and Print the R and correspondente k point
    """
    R_norm = [np.linalg.norm(R) for R in R_cart]
    data = list(zip(R_norm, R_red, kpoints_red))
    data.sort()
    print("\nIndex |   R (int)    |   |R|  ||     k (reduced)")
    print("-------------------------------------------------------------")
    for i, (rnorm, R, k) in enumerate(data):
        R_str = f"({R[0]:2d}, {R[1]:2d}, {R[2]:2d})"
        k_str = f"({k[0]: .6f}, {k[1]: .6f}, {k[2]: .6f})"
        print(f"{i:5d} | {R_str} | {rnorm:6.3f} || {k_str}")
    print(f"\nTotal points: {len(kpoints_red)}")
    return

def positons_define(directory,k_grid,shift=False):
    """
    calculate the Li and R from discretization of the k grid N1xN2xN3: 
    Li=Ni/2 --> even  Li=(Ni-1)/2 --> impar and R=L1xa1+L2xa2+L3xa3
    Returns:
       L1,L2,L3: numpy arrays (shape=3) and R1,R2, R3: numpy array (shape=3)
    """
    print(f"\n[INFO] Generating Monkhorst-Pack and R-points for nk = {k_grid}")
    
    a1,a2,a3=read_lattice_vectors_from_geometry(filename=directory+"/geometry.in")
    # Gerar malha k em coordenadas reduzidas
    kpoints_red,k_grid = generate_monkhorst_pack_grid(k_grid,shift)
    # Gerar malha R correspondente
    R_red, R_cart = generate_R_vectors(k_grid, a1, a2, a3)

    # Verificar correspondência 1-1
    if len(kpoints_red) != len(R_red):
        raise ValueError(f"[FAIL] k and R numbers don't have correspondence dim(k)={len(kpoints_red)} and dim(R)={len(R_red)}!")
    # Imprimir
    print_correspondence(kpoints_red, R_red, R_cart)
    check_R_symmetry(np.array(R_red),np.array(kpoints_red))
    return R_cart,R_red,k_grid




def reciprocal_lattice_from_direct():
    """
    Return the reciprocal lattice from direct lattice
    """
    a1,a2,a3=read_lattice_vectors_from_geometry()
    volume = np.dot(a1, np.cross(a2, a3))
    b1 = 2 * np.pi * np.cross(a2, a3) / volume
    b2 = 2 * np.pi * np.cross(a3, a1) / volume
    b3 = 2 * np.pi * np.cross(a1, a2) / volume
    return b1, b2, b3

def kpoints_reduced_to_cartesian_from_lattice(kpoints_reduced):
    """
    Convert k-points reduced in lattice cartesian
    """
    b1, b2, b3 = reciprocal_lattice_from_direct()
    B = np.vstack([b1, b2, b3])
    kpoints_reduced = np.array(kpoints_reduced)
    ckp= kpoints_reduced @ B
    return tuple(round(x, 8) for x in ckp)

def parse_k_point_from_header(line):
    """
    Extract k-point from the header comment line.
    Example line:
    # k-point 1 : at relative reciprocal-space coordinates : 0.00000000 0.00000000 0.00000000
    """
    match = re.search(r"coordinates\s*:\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)", line)
    if match:
        kx, ky, kz = map(float, match.groups())
        return (kx, ky, kz)
    else:
        raise ValueError("Failed to extract k-point from line: " + line)

def _parse_matrix_block(lines, start_idx):
    """
    Helper function to safely parse a matrix block until a new section or EOF is reached.
    """
    data = []
    for line in lines[start_idx:]:
        stripped = line.strip()
        if stripped == "":
            continue
        # Break if we hit a new comment block (e.g., spin channel 2)
        if stripped.startswith("#"):
            break
        values = list(map(float, stripped.split()))
        if len(values) % 2 != 0:
            raise ValueError(f"Unexpected number of columns in line: {line}")
        # Combine real and imaginary parts
        row = [complex(values[i], values[i+1]) for i in range(0, len(values), 2)]
        data.append(row)
    return np.array(data, dtype=complex)

def read_complex_hk_matrix(filename, is_spin=False):
    with open(filename, 'r') as f:
        lines = f.readlines()
        
    # Find k-point from first comment line
    for line in lines:
        if line.strip().startswith("#") and "coordinates" in line:
            k_point = parse_k_point_from_header(line)
            break
    else:
        raise ValueError(f"No k-point line found in {filename}")
        
    # Locate the start of the matrix for Spin 1
    try:
        spin1_start = lines.index("# spin channel        1\n")
    except ValueError:
        raise ValueError(f"'spin channel 1' section not found in {filename}")
        
    H_up = _parse_matrix_block(lines, spin1_start + 1)
    
    # If spin-polarized, attempt to read Spin 2 and construct block diagonal
    if is_spin:
        try:
            spin2_start = lines.index("# spin channel        2\n")
        except ValueError:
            raise ValueError(f"'spin channel 2' section not found in {filename}. Are you sure it's a spin-polarized run?")
        
        H_dn = _parse_matrix_block(lines, spin2_start + 1)
        dim = H_up.shape[0]
        zeros = np.zeros((dim, dim), dtype=complex)
        matrix = np.block([[H_up, zeros], [zeros, H_dn]])
    else:
        matrix = H_up
        
    return k_point, matrix

def read_complex_ok_matrix(filename, is_spin=False):
    with open(filename, 'r') as f:
        lines = f.readlines()
        
    # Find k-point from first comment line
    for line in lines:
        if line.strip().startswith("#") and "coordinates" in line:
            k_point = parse_k_point_from_header(line)
            break
    else:
        raise ValueError(f"No k-point line found in {filename}")
        
    # Locate the start of the matrix
    try:
        start_idx = lines.index("# spin channel        1\n")
    except ValueError:
        try:
            start_idx = lines.index("#\n")
        except ValueError:
            raise ValueError(f"Start of matrix section not found in {filename}")
            
    S_up = _parse_matrix_block(lines, start_idx + 1)
    
    # If spin-polarized, check if Spin 2 exists for overlap.
    # Collinear calculations often have spin-independent overlap matrices, 
    # so we reuse S_up for S_dn if spin 2 is missing.
    if is_spin:
        has_spin_2 = False
        try:
            spin2_start = lines.index("# spin channel        2\n")
            has_spin_2 = True
        except ValueError:
            pass
            
        if has_spin_2:
            S_dn = _parse_matrix_block(lines, spin2_start + 1)
        else:
            S_dn = S_up 
            
        dim = S_up.shape[0]
        zeros = np.zeros((dim, dim), dtype=complex)
        matrix = np.block([[S_up, zeros], [zeros, S_dn]])
    else:
        matrix = S_up
        
    return k_point, matrix

def read_all_hk_matrices(name, directory=".", is_spin=False):
    """
    Reads all *_matrix.* files in the directory and returns a dict:
    { (kx, ky, kz): matrix }
    """
    k_matrices = {}
    for filepath in glob(os.path.join(directory, name)):
        try:
            k, mat = read_complex_hk_matrix(filepath, is_spin)
            k_matrices[k] = mat
            print(f"[OK] Read matrix for k = {k} from {os.path.basename(filepath)}")
        except Exception as e:
            print(f"[ERROR] Skipping {filepath}: {e}")
    return k_matrices

def read_all_ok_matrices(name, directory=".", is_spin=False):
    """
    Reads all *_matrix.* files in the directory and returns a dict:
    { (kx, ky, kz): matrix }
    """
    k_matrices = {}
    for filepath in glob(os.path.join(directory, name)):
        try:
            k, mat = read_complex_ok_matrix(filepath, is_spin)
            k_matrices[k] = mat
            print(f"[OK] Read matrix for k = {k} from {os.path.basename(filepath)}")
        except Exception as e:
            print(f"[ERROR] Skipping {filepath}: {e}")
    return k_matrices



def fourier_transform_hamiltonian_fast(tp,Hk_dict, n_points,directory,force_h=False, imag_threshold=None,simmetrization=False):
    """
    Fast version of Fourier transform from H(k) to H(R) using numpy vectorization.
    Args:
        Hk_dict: dict where keys are (kx, ky, kz) and values are complex matrices H(k)
        n_points: list of R integer vectors (n1, n2, n3)
        imag_threshold: threshold to remove small imaginary parts
    Returns:
        HR_dict: dict where keys are R integer tuples and values are complex matrices H(R)
    """
    Hartree= 27.211386245988 #Convert hartree to eV.
    k_list = np.array(list(Hk_dict.keys()))   # (Nk, 3)
    Hk_list = np.array(list(Hk_dict.values())) # (Nk, dim, dim)
    n_list = np.array(n_points)                # (Nr, 3)
    Nk = len(k_list)
    Nr = len(n_list)
    dim = Hk_list.shape[1]
    # Phase Matrix: (Nr, Nk)
    phases = np.exp(-2j * np.pi * np.dot(n_list, k_list.T))  # (Nr, Nk)
    # Apply Fourier Transform: (Nr, dim, dim)
    HR_array = np.einsum('rk,kij->rij', phases, Hk_list) / Nk
    # Force Hermicity
    if force_h==True:
        HR_array = 0.5 * (HR_array + HR_array.conj().transpose(0,2,1))  # (rij) -> (rij)*
        print(f"\n[OK] Forced the Hermitian {'Hamiltonian' if tp=='ham' else 'Overlap'} matrix")
    # Clear numerical residus
    if imag_threshold!=None:
        HR_array.imag[np.abs(HR_array.imag) < imag_threshold] = 0.0
        print(f"\n[OK] Removed imaginary values < {imag_threshold} in  {'Hamiltonian' if tp=='ham' else 'Overlap'} matrix")
    # Calculate the lattice vectors    
    a1,a2,a3=read_lattice_vectors_from_geometry(filename=directory+"/geometry.in")
    list_r=[]
    for n in n_list:
        list_r.append(np.dot(n,[a1,a2,a3]))
    # Convert to dictionary
    if tp=='ham':
        HR_dict = {tuple(n): HR*Hartree for n, HR in zip(list_r, HR_array)}
    if tp=='ove':
        HR_dict = {tuple(n): HR for n, HR in zip(list_r, HR_array)}

    # Simetrization
    if simmetrization==True:
        for R in HR_dict.keys():
            HR = HR_dict[R]
            HR_minus = HR_dict.get(tuple(-np.array(R)), np.zeros_like(HR))
            HR_sym = 0.5 * (HR + HR_minus.conj().T)
            HR_dict[R] = HR_sym
        print(f"\n[OK] Symmetrize the {'Hamiltonian' if tp=='ham' else 'Overlap'} matrix")

    return HR_dict


def fourier_transform_hamiltonian(tp,Hk_dict,n_points,directory,force_h=False, imag_threshold=None,simmetrization=False):
    """
    Performs a discrete Fourier transform from H(k) to H(R),
    and sets small imaginary parts (abs < imag_threshold) to zero.

    Args:
        Hk_dict: dict where keys are (kx, ky, kz) and values are complex matrices H(k)
        rposition: list of R vectors (tuples or arrays)
        imag_threshold: threshold below which imaginary parts are discarded

    Returns:
        HR_dict: dict where keys are R (as tuple) and values are complex matrices H(R)
    """
    Hartree= 27.211386245988 #Convert hartree to eV.
    HR_dict = {}
    k_points = np.array(list(Hk_dict.keys()))
    Hk_matrices = list(Hk_dict.values())
    for R in n_points:
        R = np.array(R)
        HR = np.zeros_like(Hk_matrices[0], dtype=complex)
        for k, Hk in zip(k_points, Hk_matrices):
            phase = np.exp(-2j * np.pi * np.dot(k, R))
            HR += phase * Hk
        HR /= len(k_points)
        #force Hermicity
        if force_h==True:
            HR = 0.5 * (HR + HR.conj().T)  # (rij) -> (rij)*
            print(f"\n[OK] Forced the Hermitian {'Hamiltonian' if tp=='ham' else 'Overlap'} matrix")
        # Clear numerical residus
        if imag_threshold!=None:
            HR.imag[np.abs(HR.imag) < imag_threshold] = 0.0
            print(f"\n[OK] Removed imaginary values < {imag_threshold} in  {'Hamiltonian' if tp=='ham' else 'Overlap'} matrix")
        # Calculate the lattice vectors and cartesian R points  
        a1,a2,a3=read_lattice_vectors_from_geometry(filename=directory+"/geometry.in")
        cart=np.dot(R,[a1,a2,a3])
        if tp=='ham':
            HR_dict[tuple(cart)] = HR*Hartree
        if tp=='ove':
            HR_dict[tuple(cart)] = HR
    # simetrization
    if simmetrization==True:
        for R in HR_dict.keys():
            HR = HR_dict[R]
            HR_minus = HR_dict.get(tuple(-np.array(R)), np.zeros_like(HR))
            HR_sym = 0.5 * (HR + HR_minus.conj().T)
            HR_dict[R] = HR_sym
        print(f"\n[OK] Symmetrize the {'Hamiltonian' if tp=='ham' else 'Overlap'} matrix")
    return HR_dict

def check_if_hamiltonians_are_real(HR_dict, tol=1e-10):
    """
    Verrify if all matrix are reals (do not have imaginary part)
    """
    all_real = True
    for R, H in HR_dict.items():
        if np.any(np.abs(H.imag) > tol):
            print(f"\n[WARNING] H(R) at R = {R} has non-negligible imaginary components.")
            all_real = False
    if all_real:
        print("\n[OK] All matrices are real (within tolerance).")
    return all_real

# basis_set-NP / basis_set-SP: the basis functions of FHI-aims in the order of its matrices,
#   bindex aspecie ax ay az l m spin orbital
# from control.in (the radial functions of each species) and geometry.in (the atoms), with the
# order of FHI-aims (shrink_fixed_basis_phi_thresh.f90): atom by atom as in geometry.in; for each
# atom l = 0, 1, 2, ...; for each l the radial functions of that l (minimal basis, confined,
# ionic, hydro, gaussian; aims sorts them by cutoff radius inside the l shell, which changes
# which radial function is where but not l and m); for each radial function m = -l..l.
# The real harmonics of aims (increment_ylm) have m = -l..l in the order of sisl/SIESTA, the
# convention of every interface: p: py, pz, px; d: dxy, dyz, dz2, dxz, dx2-y2.
# SP: the matrices are [[H_up, 0], [0, H_dn]]: all orbitals spin up (1), then spin down (-1).

L_LETTER = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4, "h": 5, "i": 6}
ORBITAL_NAME = {(0, 0): "s",
                (1, -1): "py", (1, 0): "pz", (1, 1): "px",
                (2, -2): "dxy", (2, -1): "dyz", (2, 0): "dz2", (2, 1): "dxz", (2, 2): "dx2-y2",
                (3, -3): "fy(3x2-y2)", (3, -2): "fxyz", (3, -1): "fyz2", (3, 0): "fz3",
                (3, 1): "fxz2", (3, 2): "fz(x2-y2)", (3, 3): "fx(x2-3y2)"}


def _l_value(token):
    return L_LETTER[token.lower()] if token.lower() in L_LETTER else int(token)


def read_species_radial_l(filename="control.in"):
    """{species: [l of each radial basis function]} from the species blocks of control.in:
    the minimal basis (each 'valence n l' gives the shells n' = l+1..n of that l, core included,
    unless include_min_basis .false.), and the ionic, hydro, confined, sto and gaussian lines;
    for_aux lines (auxiliary basis) and ion_occ are not basis functions"""
    species, cur, minimal, skip = {}, None, {}, 0
    for raw in open(filename):
        words = raw.split("#")[0].split()
        if skip:                                    # primitives of a contracted gaussian
            skip -= 1
            continue
        if not words:
            continue
        key = words[0].lower()
        if key == "species":
            cur = words[1]
            species[cur], minimal[cur] = [], []
        elif cur is None:
            continue
        elif key == "include_min_basis" and words[1].lower().startswith(".f"):
            minimal[cur] = None
        elif key == "valence" and minimal[cur] is not None:
            n, l = int(words[1]), _l_value(words[2])
            minimal[cur] += [l] * (n - l)
        elif key in ("ionic", "hydro", "confined", "sto"):
            species[cur].append(_l_value(words[2]))
        elif key == "gaussian":
            species[cur].append(int(words[1]))
            nprim = int(words[2])
            skip = nprim if nprim > 1 else 0
    return {s: (minimal[s] or []) + species[s] for s in species}


def read_atoms_from_geometry(filename="geometry.in"):
    """[(species, Cartesian position (A))] of the atom, atom_frac and empty lines of geometry.in"""
    lat = None
    try:
        lat = np.array(read_lattice_vectors_from_geometry(filename))
    except ValueError:
        pass
    atoms = []
    for raw in open(filename):
        w = raw.split("#")[0].split()
        if w and w[0] in ("atom", "empty"):
            atoms.append((w[4], np.array([float(x) for x in w[1:4]])))
        elif w and w[0] == "atom_frac":
            atoms.append((w[4], np.array([float(x) for x in w[1:4]]) @ lat))
    return atoms


def basis_rows(directory, nbasis):
    """[(species, position, l, m)] of the nbasis functions per spin of the aims run in directory; None (and why)
    when the basis of control.in does not give them"""
    radial = read_species_radial_l(os.path.join(directory, "control.in"))
    atoms = read_atoms_from_geometry(os.path.join(directory, "geometry.in"))
    missing = sorted({s for s, _ in atoms if s not in radial})
    if missing:
        return None, "species {} not in control.in".format(", ".join(missing))
    rows = []
    for sp, pos in atoms:
        for l in sorted(set(radial[sp])):
            for _ in range(radial[sp].count(l)):
                rows += [(sp, pos, l, m) for m in range(-l, l + 1)]
    if len(rows) != nbasis:
        return None, ("control.in gives {} basis functions, the matrices have {} (aims removed "
                      "nearly dependent functions?)".format(len(rows), nbasis))
    return rows, None


def aims_sign(ms):
    """FHI-aims's real harmonics carry the Condon-Shortley phase: (-1)^m for m > 0 (px, dxz, fxz2, fx(x2-3y2)
    come with the opposite sign; found on the overlap of MoS2)"""
    ms = np.asarray(ms)
    return np.where((ms > 0) & (ms % 2 == 1), -1.0, 1.0)


def write_basis_set(directory, nbasis, pol_flag):
    """basis_set-<NP|SP|SOC> of the aims run in directory; None (and why) as in basis_rows"""
    rows, why = basis_rows(directory, nbasis)
    if rows is None:
        return None, why
    name = "basis_set-" + pol_flag
    spins = (0,) if pol_flag == "NP" else (1, -1)          # SP and SOC: up block, then down block
    with open(name, "w") as f:
        f.write("#bindex aspecie ax ay az l m spin orbital\n")
        b = 0
        for spin in spins:
            for sp, pos, l, m in rows:
                b += 1
                f.write("{}   {}   {:.10f}   {:.10f}   {:.10f}   {}   {}   {}   {}\n".format(
                    b, sp, pos[0], pos[1], pos[2], l, m, spin, ORBITAL_NAME.get((l, m), "l{}m{}".format(l, m))))
    return name, "{} functions per spin".format(nbasis)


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


def write_wantibexos(h_real,s_real,scisor,directory, pol_flag, fmt="text"):
    lattice=read_lattice_vectors_from_geometry(directory+"/geometry.in")
    if fmt == "binary":
        how = write_tb_binary("fhi_tb.bin", pol_flag, lattice, [(np.array(k, float), h_real[k], s_real[k]) for k in h_real],
                              scissor=float(scisor))
        print(f"[INFO] fhi_tb.bin written ({how})")
        return
    outfile = open("fhi_tb.ham", "w")
    outfile.write(f"{pol_flag}\n")
    outfile.write(f"{scisor}\n")
    outfile.write(f"0.000000\n")
    for i in range(3):
        outfile.write(f"{lattice[i][0]:.8f} {lattice[i][1]:.8f} {lattice[i][2]:.8f}\n")
    fk= next(iter(h_real))
    outfile.write(f"{len(h_real[fk][0])}\n")
    outfile.write(f"{len(h_real)}\n")
    outfile.write(f"#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
    for k in h_real.keys():
        h_matrix=h_real[k]
        s_matrix=s_real[k]
        nb = h_matrix.shape[0]
        for j in range(nb):                 # row index i fastest: the order wtb.x reads (it skips the i j columns)
            for i in range(nb):
                el, s_el = h_matrix[i, j], s_matrix[i, j]
                outfile.write(f"{k[0]:.8f}  {k[1]:.8f}  {k[2]:.8f} {i+1}  {j+1}  {el.real:.8f}  {el.imag:.8f}  {s_el.real:.8f}\n")
    outfile.close()
    return

def is_hermitian(H, tol=1e-10):
    """
    Verifica se uma matriz é hermitiana: H == H†

    Args:
        H: matriz complexa
        tol: tolerância para comparar (default: 1e-10)

    Returns:
        True se H for hermitiana, False caso contrário
    """
    return np.allclose(H, H.conj().T, atol=tol)

def check_number_matrix_and_grid(matrix,matrix2,nr):
    if len(matrix)==len(nr) and len(matrix2)==len(nr):
        print("\n[OK] Check: The number of matrix is the same of k-points and R-points")
    else:
        print("\n[FAIL] The number of matrix is different of k-points and R-points!")
        raise ValueError("Verify the grid of k-points")


def analyze_matrices(matrix_dict):
    """
    Analyze a dictionary of matrices: check hermiticity and nullity.
    Also compute distance from origin and sort accordingly.

    Args:
        matrix_dict (dict): Keys are 3D positions (tuples), values are 2D numpy arrays (matrices).

    Prints:
        A formatted table with position, distance, Hermitian check, and null check.
    """
    results = []

    for pos, mat in matrix_dict.items():
        mat = np.array(mat)
        is_hermitian = np.allclose(mat, mat.conj().T)
        is_null = np.allclose(mat, 0)

        # Distance from origin
        distance = np.linalg.norm(pos)
        
        # Formata a posição x, y, z com 3 casas decimais
        pos_str = f"({pos[0]:.3f}, {pos[1]:.3f}, {pos[2]:.3f})"

        results.append([
            pos_str,
            distance,
            "yes" if is_hermitian else "no",
            "yes" if is_null else "no"
        ])

    # Sort by distance
    results.sort(key=lambda x: x[1])

    # Print table
    print(tabulate(
        results,
        headers=["Position", "Distance", "Hermitian", "Null"],
        tablefmt="github",
        floatfmt=".3f"
    ))
    return


def main_generator_kpoints(nk,shift=False):
    print_header()
    print(f"\n[INFO] Monkhorst-Pack mesh: {nk[0]} x {nk[1]} x {nk[2]}")
    print(f"\n[INFO] Shifted grid: {'Yes' if shift else 'No (centered at 0)'}\n")
    print("[INFO] Generating Monkhorst-Pack k-points...")
    kpoints_reduced,mesh_k = generate_monkhorst_pack_grid(nk,shift)
    print(f"[OK]   Total k-points generated: {len(kpoints_reduced)}\n")
    print(f"[INFO] Writing k-points to FHI-aims file: k-points_for_FHI.dat")
    write_fhi_static_kpoints(kpoints_reduced,mesh_k)
    print("\n[OK]   Output written successfully.")
    print("\n[DONE] All tasks completed.")
    print_footer_kp()
    return

def main_generator_hamiltonian(nk,directory,shift=False,method='vec',force_h=False, imag_threshold=None,simmetrization=False, polarization='np', fmt='text'):
    print_header()
    
    is_spin = (polarization == 'sp')
    
    # Determine R points
    print(f"[INFO] Monkhorst-Pack mesh: {nk[0]} x {nk[1]} x {nk[2]}")
    print(f"[INFO] Shifted grid: {'Yes' if shift else 'No (centered at 0)'}\n")
    print(f"[INFO] Spin-polarized mode: {'Yes' if is_spin else 'No'}\n")
    rposition,n_points,k_grid=positons_define(directory,nk,shift)
    
    #extract the hamiltonian H(k) and k points
    Hk_dict = read_all_hk_matrices("KS_hamiltonian_matrix.*.kpt_1.out", directory, is_spin)
    print(f"[INFO] Total Hamiltian matrix and k-points read: {len(Hk_dict)}")
    
    #extract the overlap S(k) and k points
    Sk_dict = read_all_ok_matrices("KS_overlap_matrix.*.kpt_1.out", directory, is_spin)
    print(f"[INFO] Total Overlap matrix and k-points read: {len(Sk_dict)}")
    
    #Check the numer of matrix is the same of kpoints and R.
    check_number_matrix_and_grid(Hk_dict,Sk_dict,n_points)
    
    #Make the Fourier Transform
    if method=="vec":
        HR_dict = fourier_transform_hamiltonian_fast('ham',Hk_dict, n_points,directory,force_h, imag_threshold,simmetrization)
        SR_dict = fourier_transform_hamiltonian_fast('ove',Sk_dict, n_points,directory,force_h, imag_threshold,simmetrization)
    if method=="std":
        HR_dict = fourier_transform_hamiltonian('ham',Hk_dict, n_points,directory,force_h, imag_threshold,simmetrization)
        SR_dict = fourier_transform_hamiltonian('ove',Sk_dict, n_points,directory,force_h, imag_threshold,simmetrization)
        
    print("\n[INFO] Check if the Hamiltonian matrix are real...")
    check=check_if_hamiltonians_are_real(HR_dict)
    print("\n[INFO] Check if the Overlap matrix are real...")
    check=check_if_hamiltonians_are_real(SR_dict)
    print("\n[INFO] Hamiltonian Matrix in Real Space:")
    check=analyze_matrices(HR_dict)
    print("\n[INFO] Overlap Matrix in Real Space:")
    check=analyze_matrices(SR_dict)
    print("\n[INFO] Write in Wantibexos format...")
    dim = next(iter(HR_dict.values())).shape[0]
    rows, why = basis_rows(directory, dim // 2 if is_spin else dim)
    if rows is None:
        print("[WARNING] {}: H and S keep the signs of FHI-aims (-px, -dxz, ...)".format(why))
    else:
        sgn = np.tile(aims_sign([m for _, _, _, m in rows]), 2 if is_spin else 1)
        HR_dict = {k: h * np.outer(sgn, sgn) for k, h in HR_dict.items()}
        SR_dict = {k: s * np.outer(sgn, sgn) for k, s in SR_dict.items()}
    write_wantibexos(HR_dict,SR_dict,scisor,directory, polarization.upper(), fmt)
    print("\n[INFO] Complete. Created a file {} !".format("fhi_tb.bin" if fmt == "binary" else "fhi_tb.ham"))
    bname, why = write_basis_set(directory, dim // 2 if is_spin else dim, polarization.upper())
    print("[INFO] {} ({})".format("Created " + bname if bname else "basis_set not written", why))
    print("\n[DONE] All tasks completed.\n")
    print_footer()
    return

# ------------------------------------------------------------------ real space (patch realspace_hs_soc)
HARTREE_EV = 27.211386245988
BOHR_A = 0.529177210903


def aims_wrap_shift(atoms_xyz, lat):
    """n_a (integers per atom) with FHI-aims's internal position r'_a = r_a - n_a.lat: the fractional
    coordinates taken to (-1/2, 1/2] (n = ceil(f - 1/2)), to which the cells of its real-space matrices
    refer (found on the overlap of MoS2: the S at f_z = 0.587 is moved by one cell, the Mo at exactly
    f_z = 0.5 is not)"""
    f = np.asarray(atoms_xyz) @ np.linalg.inv(lat)
    return np.ceil(f - 0.5 - 1e-8).astype(int)


def read_realspace_hs_soc(filename, atom_of=None, nshift=None):
    """the file realspace-hs-soc.out of the patched FHI-aims (output realspace_hs_soc): n_basis, n_spin,
    lattice (A), {R: (H (n_spin, n, n) Hartree, S (n, n), Pi (3, n, n))} with the full matrices: the file
    has the packed upper triangle i <= j of each cell, the rest follows from X_ji(-R) = X_ij(R) (H, S) and
    Pi_ji(-R) = -Pi_ij(R) (Pi real antisymmetric).
    FHI-aims's cells refer to the atoms wrapped into [-1/2, 1/2) (aims_wrap_shift): with atom_of (atom of
    each basis function) and nshift (n_a per atom) the element of cell R between functions of atoms a, b
    is moved to R + n_a - n_b, the cell of the positions of geometry.in (found on the overlap: without it
    two S atoms of MoS2 3 A apart showed up at 21 A; the bands along an in-plane path do not see it)"""
    with open(filename) as f:
        f.readline()
        n, nspin, ncell, nent = (int(x) for x in f.readline().split())
        lat = np.array([[float(x) for x in f.readline().split()] for _ in range(3)]) * BOHR_A
        cells = {}
        for _ in range(ncell):
            w = f.readline().split()
            cells[int(w[0])] = tuple(int(x) for x in w[1:4])
        d = np.loadtxt(f, ndmin=2)
    if len(d) != nent:
        raise SystemExit(f"{filename}: {len(d)} elements, the header says {nent}")
    out = {}

    def mats(R):
        if R not in out:
            out[R] = (np.zeros((nspin, n, n)), np.zeros((n, n)), np.zeros((3, n, n)))
        return out[R]

    ic, i, j = d[:, 0].astype(int), d[:, 1].astype(int) - 1, d[:, 2].astype(int) - 1
    Rcell = np.array([cells[c] for c in ic])
    if atom_of is not None:
        Rcell = Rcell + nshift[atom_of[i]] - nshift[atom_of[j]]
    keys = [tuple(r) for r in Rcell]
    groups = {}
    for idx, key in enumerate(keys):
        groups.setdefault(key, []).append(idx)
    for R, idxs in groups.items():
        R = tuple(int(x) for x in R)
        mR = tuple(-x for x in R)
        sel = np.array(idxs)
        a, b = i[sel], j[sel]
        H, S, P = mats(R)
        Hm, Sm, Pm = mats(mR)
        S[a, b] = d[sel, 3]
        Sm[b, a] = d[sel, 3]
        for sp in range(nspin):
            H[sp, a, b] = d[sel, 4 + sp]
            Hm[sp, b, a] = d[sel, 4 + sp]
        for c3 in range(3):
            P[c3, a, b] = d[sel, 4 + nspin + c3]
            Pm[c3, b, a] = -d[sel, 4 + nspin + c3]
    return n, nspin, lat, out


def realspace_tb(data, soc, sign=None):
    """{R: (H(R) eV, S(R))} on the WanTiBEXOS basis: SOC (2n, spin blocks up, down) with
    H_SOC = sigma . V, V_c(R) = -i Pi_c(R) (construct_soc_hamiltonian of FHI-aims); else NP/SP"""
    n, nspin, lat, mats = data
    out = {}
    ss = np.outer(sign, sign) if sign is not None else 1.0
    for R, (H, S, P) in sorted(mats.items(), key=lambda kv: (sum(map(abs, kv[0])), kv[0])):
        H, S, P = H * ss, S * ss, P * ss
        if soc:
            V = -1j * P                                    # (3, n, n)
            Hu = H[0]
            Hd = H[1] if nspin == 2 else H[0]
            HH = np.block([[Hu + V[2], V[0] - 1j * V[1]], [V[0] + 1j * V[1], Hd - V[2]]])
            SS = np.block([[S, np.zeros_like(S)], [np.zeros_like(S), S]])
        elif nspin == 2:
            z = np.zeros_like(S)
            HH = np.block([[H[0], z], [z, H[1]]]).astype(complex)
            SS = np.block([[S, z], [z, S]])
        else:
            HH, SS = H[0].astype(complex), S
        out[R] = (HH * HARTREE_EV, SS)
    return out


def tb_fermi_level(cells, nelec, kind, nk=12, periodic=(True, True, False)):
    """midgap or Fermi level (eV) of H(k), S(k) on an nk mesh along the periodic directions, filling
    nelec electrons: NP 2 per state, SP (two blocks) and SOC (spinors) 1 per state"""
    blocks = 2 if kind == "SP" else 1
    R = np.array(list(cells))
    H = np.array([v[0] for v in cells.values()])
    S = np.array([v[1] for v in cells.values()])
    nb = H.shape[1] // blocks
    grids = [np.arange(nk) / nk if p else [0.0] for p in periodic]
    ks = np.array(np.meshgrid(*grids, indexing="ij")).reshape(3, -1).T
    ev = []
    for k in ks:
        ph = np.exp(2j * np.pi * (R @ k))
        Hk, Sk = np.einsum("r,rij->ij", ph, H), np.einsum("r,rij->ij", ph, S)
        for b in range(blocks):
            sl = slice(b * nb, (b + 1) * nb)
            L = np.linalg.cholesky(Sk[sl, sl])
            ev.append(np.linalg.eigvalsh(np.linalg.solve(L, np.linalg.solve(L, Hk[sl, sl]).conj().T)))
    ev = np.sort(np.concatenate(ev))
    per_state = 2 if kind == "NP" else 1
    nocc = int(round(nelec * len(ks) / per_state))
    vbm, cbm = ev[nocc - 1], ev[nocc]
    if cbm - vbm > 1e-3:
        return 0.5 * (vbm + cbm), f"midgap of a k mesh (VBM {vbm:.4f}, CBM {cbm:.4f} eV)"
    return vbm, "Fermi level of a k mesh (T = 0)"


def write_tb_rowfast(path, kind, lat, cells):
    """the layout of siesta2wtb.py --format text: the row index runs fastest, as
    hamiltonian_nort_input_read of wtb.x reads it (it skips the i j columns)"""
    nb = next(iter(cells.values()))[0].shape[0]
    with open(path, "w") as f:
        f.write(f"{kind}\n{0.0:.12e}\n{0.0:.12e}\n")
        for v in lat:
            f.write(f"{v[0]:.12e}  {v[1]:.12e}  {v[2]:.12e}\n")
        f.write(f"{nb}\n{len(cells)}\n#rcell x   rcell y   rcell z   i   j   ReH   ImH   S\n")
        for R, (H, S) in cells.items():
            r = np.array(R) @ lat
            pre = f"{r[0]:.12e}   {r[1]:.12e}   {r[2]:.12e}   "
            for j in range(nb):
                for i in range(nb):
                    f.write(f"{pre}{i + 1}   {j + 1}   {H[i, j].real:.12e}   {H[i, j].imag:.12e}   {S[i, j]:.12e}\n")


def main_realspace(filename, directory, name, soc, efermi, nelec, rmatrix=False, formfactor=False,
                  mesh=None, ff_ecut=100.0, yes=False, fmt="text", orbitals=False):
    """aims2wtb.py --realspace: H(R), S(R) (and the SOC term) from realspace-hs-soc.out"""
    # the atom of each basis function (from control.in/geometry.in) and the wrap of FHI-aims
    radial = read_species_radial_l(os.path.join(directory, "control.in"))
    atoms = read_atoms_from_geometry(os.path.join(directory, "geometry.in"))
    atom_of = np.concatenate([[ia] * sum(2 * l + 1 for l in radial[sp]) for ia, (sp, _) in enumerate(atoms)]).astype(int)
    lat_g = np.array(read_lattice_vectors_from_geometry(os.path.join(directory, "geometry.in")))
    nshift = aims_wrap_shift([p for _, p in atoms], lat_g)
    data = read_realspace_hs_soc(os.path.join(directory, filename), atom_of, nshift)
    n, nspin = data[0], data[1]
    if len(atom_of) != n:
        raise SystemExit(f"control.in gives {len(atom_of)} basis functions, the file has {n}")
    kind = "SOC" if soc else ("NP" if nspin == 1 else "SP")
    # FHI-aims's real harmonics carry the Condon-Shortley phase: (-1)^m for m > 0 (px, dxz, fxz2,
    # fx(x2-3y2) come with the opposite sign; found on the overlap of MoS2). Flipping those functions
    # (a gauge change) makes the orbitals of the file the usual real harmonics named in basis_set-*
    ms = np.array([m for sp_, _ in atoms for l in sorted(set(radial[sp_]))
                   for _ in range(radial[sp_].count(l)) for m in range(-l, l + 1)])
    sign = aims_sign(ms)
    cells = realspace_tb(data, soc, sign)
    lat = data[2]
    if efermi is None:
        if nelec is None:
            txt = open(os.path.join(directory, "aims.out")).read() if os.path.exists(os.path.join(directory, "aims.out")) else ""
            m = re.findall(r"Formal number of electrons \(from input files\)\s*:\s*(\S+)", txt) or \
                re.findall(r"\|\s*Total number of electrons\s*:\s*(\S+)", txt)
            if not m:
                raise SystemExit("no electron count: give --nelec or --efermi (or keep aims.out next to the file)")
            nelec = float(m[-1])
        periodic = tuple(np.linalg.norm(v) < 15.0 for v in lat)       # long vectors: vacuum
        ef, why = tb_fermi_level(cells, nelec, kind, periodic=periodic)
    else:
        ef, why = efermi, "--efermi"
    cells = {R: (H - ef * S, S) for R, (H, S) in cells.items()}
    out = tb_name(f"{name}-{kind}.dat", fmt)
    if fmt == "binary":
        _layout = write_tb_binary(out, kind, lat, [(np.array(R) @ lat, H, S) for R, (H, S) in cells.items()])
    else:
        write_tb_rowfast(out, kind, lat, cells)
        _layout = "text"
    print(f"{filename}: {kind}, {n} orbitals{' x 2 spins' if kind != 'NP' else ''}, {len(cells)} R vectors; "
          f"E_F = {ef:.6f} eV ({why}); file holds H - E_F S")
    print(f"written: {out} (PARAMS_FILE, DFT= S; {_layout})")
    bname, why = write_basis_set(directory, n, kind)
    print(f"written: {bname}" if bname else f"WARNING: basis_set not written: {why}")
    if orbitals:
        if not bname:
            raise SystemExit("--orbitals needs the basis_set file")
        sites = aims_sites(directory, atoms, data[3][(0, 0, 0)][1])
        write_orbitals(f"{name}-{kind}_orb.npz", lat, kind, bname,
                       [(p, s_.rc, s_.values, s_.norb) for (_, p), s_ in zip(atoms, sites)])
    if rmatrix or formfactor:
        basis_quadrature(directory, atoms, data, sign, cells, kind, name, rmatrix, formfactor, mesh, ff_ecut, yes)


QUAD_H, QUAD_N = 0.5, 12          # bipolar quadrature: pieces of at most 0.5 A, 12 Gauss points each
                                   # (MoS2 light: X_ij(R) - X_ji(-R) = R S_ij(R) to 2e-7 A; 1 A, 10 points: 1e-4)


def basis_quadrature(directory, atoms, data, sign, cells, kind, name, rmatrix, formfactor, mesh, ff_ecut, yes):
    """--rmatrix / --formfactor of --realspace: the orbitals rebuilt from 'output basis' and
    basis-indices.out (aims_sites), integrated by the bipolar quadrature; checked against the S of FHI-aims"""
    n, nspin, lat, mats = data
    sites = aims_sites(directory, atoms, mats[(0, 0, 0)][1])
    xyz = np.array([p for _, p in atoms])
    ss = np.outer(sign, sign)
    X, Sq = position_matrix(xyz, lat, sites, list(cells), h=QUAD_H, n=QUAD_N)
    dS = max(np.abs(Sq[R] - mats[R][1] * ss).max() for R in cells)
    # FHI-aims integrates S on its own grid: |S_ii - 1| is its integration error (1e-4 with light grids)
    dself = np.abs(np.diag(mats[(0, 0, 0)][1]) - 1).max()
    print(f"basis of 'output basis': max |S(quadrature) - S(FHI-aims)| = {dS:.1e} "
          f"(the grid error of FHI-aims itself, max |S_ii - 1|, is {dself:.1e})")
    if dS > max(1e-5, 3 * dself):
        print("WARNING: the rebuilt orbitals do not reproduce the overlap of FHI-aims", file=sys.stderr)
    if rmatrix:
        tau = np.repeat(xyz, [s_.norb for s_ in sites], axis=0)
        dd = np.abs(np.einsum("iic->ic", X[(0, 0, 0)]) - tau).max()
        dt = 0.0
        for R in cells:
            mR = tuple(-x for x in R)
            if mR in X:
                Rc = np.array(R) @ lat
                dt = max(dt, np.abs(X[R] - np.transpose(X[mR], (1, 0, 2)) - Sq[R][:, :, None] * Rc).max())
        print(f"r checks: max |<i|r|i> - tau_i| = {dd:.1e} A; max |X_ij(R) - X_ji(-R) - R S_ij(R)| = {dt:.1e} A")
        out = f"{name}-{kind}_r.dat"
        write_rmatrix(out, {R: X[R] for R in cells}, 1 if kind == "NP" else 2, "output basis")
        print(f"written: {out} (BSE_CENTER_FILE)")
    if formfactor:
        periodic = [np.linalg.norm(v) < 15.0 for v in lat]
        npd = int(sum(periodic))
        if periodic != [d < npd for d in range(3)]:
            raise SystemExit("--formfactor: the vacuum (lattice vectors >= 15 A) must be along the last vectors")
        out = f"{name}-{kind}_ff.bin"
        _, dF = formfactor_file(out, xyz, lat, sites, cells, kind, tuple(mesh), ff_ecut, None, yes, npd,
                                h=QUAD_H, n=QUAD_N)
        print(f"written: {out} (BSE_FF_FILE; bipolar quadrature); max |F(R;0) - S(R)| = {dF:.1e}")


# ------------------------------------------------------------------ basis functions (--rmatrix, --formfactor)
# The orbitals of FHI-aims are u(r)/r Y_lm. With 'output basis' FHI-aims writes every radial function u(r)
# (bohr^-1/2) on its logarithmic grid r_i = r_min s^(i-1), one file <type>_<species>_<fn>_<n>_<l>.dat (and
# kin_<...>.dat, the kinetic term, which sets the cutoff). FHI-aims interpolates them by a natural cubic
# spline in the grid index (cubic_spline, val_spline at t = 1 + ln(r/r_min)/ln s), the last segment before
# the first strictly zero point bent into a parabola, and skips a function beyond its outer radius (the
# last grid point with |u| or |T u| above wave_threshold, 1e-6) (shrink_fixed_basis.f90). The column of
# each function (atom, type, n, l, m) comes from basis-indices.out ('output h_s_matrices'); two radial
# functions with the same (type, n, l) on one species are told apart by the on-site overlap of the run.
AIMS_TYPE = {"at": "atomic", "io": "ionic", "hy": "hydro", "co": "confined", "ga": "gaussian", "st": "sto"}


class AimsRadial:
    """one radial function u(r) of FHI-aims, interpolated as FHI-aims does"""

    def __init__(self, path, threshold=1e-6):
        r, u = np.loadtxt(path, comments="#", unpack=True)
        kin = np.loadtxt(os.path.join(os.path.dirname(path), "kin_" + os.path.basename(path)),
                         comments="#", unpack=True)[1]
        self.r_min, self.log_s = r[0], np.log(r[1] / r[0])
        n = len(u)
        outer = n
        while outer >= 1 and u[outer - 1] == 0.0:
            outer -= 1
        if outer < n:
            outer += 1
        # natural cubic spline in the grid index (cubic_spline of FHI-aims): derivatives D from
        # 2 1 / 1 4 1 / 1 2 against 3(f_{i+1} - f_{i-1})
        f = u[:outer]
        m = len(f)
        rhs = np.empty(m)
        rhs[0], rhs[-1] = 3 * (f[1] - f[0]), 3 * (f[-1] - f[-2])
        rhs[1:-1] = 3 * (f[2:] - f[:-2])
        diag = np.full(m, 4.0)
        diag[0] = diag[-1] = 2.0
        for i in range(1, m):                                  # Thomas algorithm
            w = 1.0 / diag[i - 1]
            diag[i] -= w
            rhs[i] -= w * rhs[i - 1]
        D = np.empty(m)
        D[-1] = rhs[-1] / diag[-1]
        for i in range(m - 2, -1, -1):
            D[i] = (rhs[i] - D[i + 1]) / diag[i]
        c = np.zeros((n, 4))
        c[:m - 1, 0] = f[:-1]
        c[:m - 1, 1] = D[:-1]
        c[:m - 1, 2] = 3 * (f[1:] - f[:-1]) - 2 * D[:-1] - D[1:]
        c[:m - 1, 3] = 2 * (f[:-1] - f[1:]) + D[:-1] + D[1:]
        c[m - 2, 1:] = (-2 * c[m - 2, 0], c[m - 2, 0], 0.0)      # parabola down to the zero point
        self.c, self.n = c, n
        big = np.nonzero((np.abs(u) > threshold) | (np.abs(kin) > threshold))[0]
        self.rc = r[big[-1]] if len(big) else r[0]             # outer radius, bohr

    def u(self, r):
        """u(r) (bohr^-1/2) at r (bohr), zero beyond the outer radius"""
        r = np.asarray(r, float)
        t = 1.0 + np.log(np.maximum(r, 1e-300) / self.r_min) / self.log_s
        i = np.clip(t.astype(int), 1, self.n - 1)
        x = t - i
        c = self.c[i - 1]
        v = c[..., 0] + x * (c[..., 1] + x * (c[..., 2] + x * c[..., 3]))
        return np.where(r <= self.rc, v, 0.0)

    def overlap(self, other):
        """int u_a u_b dr (on the logarithmic grid, Gauss points per grid interval)"""
        rc = min(self.rc, other.rc)
        tmax = 1.0 + np.log(rc / self.r_min) / self.log_s
        x, w = np.polynomial.legendre.leggauss(6)
        e = np.arange(1.0, np.ceil(tmax) + 1)
        t = (0.5 * (e[1:] - e[:-1])[:, None] * x + 0.5 * (e[1:] + e[:-1])[:, None]).ravel()
        wt = np.repeat(0.5 * (e[1:] - e[:-1]), len(x)) * np.tile(w, len(e) - 1)
        r = self.r_min * np.exp((t - 1) * self.log_s)
        return float(np.sum(wt * r * self.log_s * self.u(r) * other.u(r)))


class AimsSite:
    """the orbitals of one atom in the column order of the matrices (Angstrom units): R(r) = u(r)/r and the
    real harmonics of sisl (the sign flip of the Condon-Shortley phase is applied to H, S as well); rc the
    largest outer radius"""

    def __init__(self, funcs):
        self.funcs = funcs                                     # [(AimsRadial, l, [m, ...])]
        self.rc = max(rad.rc for rad, _, _ in funcs) * BOHR_A
        self.norb = sum(len(ms) for _, _, ms in funcs)

    def values(self, v):
        d = np.linalg.norm(v, axis=1)
        uvec = v / np.maximum(d, 1e-12)[:, None]
        db = np.maximum(d, 1e-12) / BOHR_A
        out = []
        for rad, l, ms in self.funcs:
            R = rad.u(db) / db / BOHR_A ** 1.5
            Y = ylm_real(l, uvec)
            out.append(R[None, :] * Y[[m + l for m in ms]])
        return np.concatenate(out)


def ylm_real(l, u):
    """real spherical harmonics m = -l..l in the convention of sisl (plain Cartesian signs) at the unit
    vectors u (n, 3): (2l+1, n)"""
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
    raise SystemExit(f"l = {l} functions are not supported by --rmatrix/--formfactor")


def read_wave_threshold(control):
    thr = 1e-6
    for raw in open(control):
        w = raw.split("#")[0].split()
        if len(w) > 1 and w[0].lower() == "wave_threshold":
            thr = float(w[1])
    return thr


def aims_sites(directory, atoms, S0):
    """AimsSite of every atom from the 'output basis' files and basis-indices.out in directory; S0 the
    on-site overlap S(R = 0) of the run (columns of FHI-aims, any sign) to tell apart radial functions
    with the same (type, n, l). Stops when a file is missing."""
    from itertools import permutations
    control = os.path.join(directory, "control.in")
    species = [l.split("#")[0].split()[1] for l in open(control) if l.split("#")[0].split()[:1] == ["species"]]
    idx = os.path.join(directory, "basis-indices.out")
    if not os.path.exists(idx):
        raise SystemExit(f"{idx} not found: run FHI-aims with 'output h_s_matrices' (and 'output basis') "
                         "for --rmatrix/--formfactor")
    cols = [l.split() for l in open(idx) if l.split() and l.split()[0].isdigit()]
    cols = [(c[1], int(c[2]) - 1, int(c[3]), int(c[4]), int(c[5])) for c in cols]   # type, atom, n, l, m
    thr = read_wave_threshold(control)
    radials = {}                                               # (species, type, n, l) -> [AimsRadial]
    for path in sorted(glob(os.path.join(directory, "[a-z][a-z]_*_*_*_?.dat"))):
        w = os.path.basename(path)[:-4].split("_")
        if len(w) != 5 or w[0] not in AIMS_TYPE:
            continue
        key = (species[int(w[1]) - 1], AIMS_TYPE[w[0]], int(w[3]), L_LETTER[w[4]])
        radials.setdefault(key, []).append((int(w[2]), path))
    if not radials:
        raise SystemExit(f"no radial functions in {directory}: run FHI-aims with 'output basis' for "
                         "--rmatrix/--formfactor")
    cache = {}

    def radial(path):
        if path not in cache:
            cache[path] = AimsRadial(path, thr)
        return cache[path]

    sites, col0 = [], 0
    for ia, (sp, _) in enumerate(atoms):
        groups = [(i, t, n_, l) for i, (t, at, n_, l, m) in enumerate(cols) if at == ia and m == -l]
        keys = []
        for _, t, n_, l in groups:
            if (t, n_, l) not in keys:
                keys.append((t, n_, l))
        chosen = {}                                            # first column -> AimsRadial
        for key in keys:
            first = [g[0] for g in groups if g[1:] == key]
            cand = sorted(radials.get((sp,) + key, []))
            if len(cand) != len(first):
                raise SystemExit(f"atom {ia + 1} ({sp}): {len(first)} functions {key} in basis-indices.out, "
                                 f"{len(cand)} radial files of 'output basis'")
            if len(cand) == 1:
                chosen[first[0]] = radial(cand[0][1])
        for key in keys:                                       # same (type, n, l): match by the on-site S
            first = [g[0] for g in groups if g[1:] == key]
            if len(first) == 1:
                continue
            l = key[2]
            fixed = [g[0] for g in groups if g[3] == l and g[0] in chosen]
            err = None
            for perm in permutations([radial(p) for _, p in sorted(radials[(sp,) + key])]):
                trial = dict(zip(first, perm))
                e = sum(abs(abs(trial[a].overlap(trial[b])) - abs(S0[a + l, b + l])) for a in first for b in first)
                e += sum(abs(abs(trial[a].overlap(chosen[b])) - abs(S0[a + l, b + l])) for a in first for b in fixed)
                if err is None or e < err:
                    err, best = e, trial
            chosen.update(best)
        funcs = [(chosen[g[0]], g[3]) for g in groups]
        sites.append(AimsSite([(rad, l, list(range(-l, l + 1))) for rad, l in funcs]))
        col0 += sites[-1].norb
    if col0 != len(cols):
        raise SystemExit(f"basis-indices.out has {len(cols)} functions, the atoms {col0}")
    return sites


def _gauss(lo, hi, h, n, cuts=()):
    """Gauss-Legendre on [lo, hi] in pieces split at the cuts (kinks of the integrand), graded near r = 0
    (0.0025, 0.005, 0.01, ... A: the core functions of the all-electron basis) and of at most h elsewhere"""
    e = np.concatenate([0.0025 * 2.0 ** np.arange(int(np.log2(h / 0.0025)) + 1),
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


def position_matrix(xyz, cell, sites, Rs, h=1.0, n=10):
    """X[R] = <i,0| r |j,R> (A, absolute) and the overlap of the same quadrature (atom pairs closer
    than the sum of their cutoffs)"""
    first = np.cumsum([0] + [s.norb for s in sites])
    no = int(first[-1])
    X, Sq = {}, {}
    for R in Rs:
        Xr, Sr = np.zeros((no, no, 3)), np.zeros((no, no))
        for a, A in enumerate(xyz):
            ia = slice(first[a], first[a + 1])
            for b, B0 in enumerate(xyz):
                ib = slice(first[b], first[b + 1])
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


def write_rmatrix(path, X, nspin, source):
    """seedname_r.dat layout (as siesta2wtb.py --rmatrix); r is spin diagonal"""
    no = next(iter(X.values())).shape[0]
    zero = np.zeros(3)
    with open(path, "w") as fh:
        fh.write(f"aims2wtb.py: <m,0|r|n,R> (Angstrom) of the basis of FHI-aims ({source})\n")
        fh.write(f"{nspin * no}\n{len(X)}\n")
        for (r1, r2, r3), Xr in X.items():
            for s_ in range(nspin):
                for n_ in range(no):
                    for s2 in range(nspin):
                        for m in range(no):
                            x = Xr[m, n_] if s2 == s_ else zero
                            fh.write("%5d%5d%5d%5d%5d" % (r1, r2, r3, s2 * no + m + 1, s_ * no + n_ + 1)
                                     + "".join("%16.10f%16.10f" % (v, 0.0) for v in x) + "\n")


# ------------------------------------------------------------------ form factors
# The Q sets, lattice vectors and the file writer are copied verbatim from wtb_formfactor.py (if they
# change there, change them here too); the integrals themselves are done by the bipolar quadrature
# (formfactor_file), not on a grid: the all-electron bases have core functions. F_mn(R; Q) = <m,0|
# exp(iQ.r) |n,R>, r from the origin of the lattice; Q: the BSE mesh (shortest images, as
# bse_q_images of WanTiBEXOS) and the G != 0 with hbar^2 G^2/2m <= --ff-ecut. File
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


def formfactor_file(path, xyz, cell, sites, cells, kind, mesh, ecut, spacing, yes, npd, h=1.0, n=10):
    """Writes <name>-<TYPE>_ff.bin (the same F on both spin blocks for SP) by the bipolar quadrature
    of position_matrix with the weight exp(iQ.r): the all-electron bases of FHI-aims have core
    functions (width ~0.01 A) that no real-space grid resolves, and the quadrature,
    graded at the nuclei, does (its overlap reproduces the one of FHI-aims). Q sets and file as above.
    Returns None and the largest |F(R; 0) - S(R)| over the R of both."""
    nspin = 1 if kind == "NP" else 2
    first = np.cumsum([0] + [s_.norb for s_ in sites])
    no = int(first[-1])
    tau = np.repeat(xyz, [s_.norb for s_ in sites], axis=0)
    rad = np.repeat([s_.rc for s_ in sites], [s_.norb for s_ in sites])
    R = lattice_vectors(cell, tau, rad, periodic=[d < npd for d in range(3)])
    Qd, Qe = direct_q(cell, mesh), exchange_g(cell, ecut)
    Qc = np.vstack([Qd, Qe])
    confirm_size(path, nspin * no, len(R), len(Qc), yes, len(Qd), len(Qe))
    Qcart = Qc @ recip(cell)                                   # 1/A
    writer = FFWriter(path, cell, np.vstack([tau] * nspin), R, Qc, len(Qd), mesh, ecut)
    for iR, Rv in enumerate(R):
        for a, A in enumerate(xyz):
            ia = np.arange(first[a], first[a + 1])
            for b, B0 in enumerate(xyz):
                ib = np.arange(first[b], first[b + 1])
                B = B0 + np.asarray(Rv) @ cell
                if np.linalg.norm(B - A) >= sites[a].rc + sites[b].rc:
                    continue
                pts, w = _quadrature(A, B, sites[a].rc, sites[b].rc, h, n)
                if not len(w):
                    continue
                fa = sites[a].values(pts - A) * w                 # (na, P)
                fb = sites[b].values(pts - B)                     # (nb, P)
                ph = np.exp(1j * pts @ Qcart.T)                   # (P, nQ)
                F = np.einsum("mp,np,pq->qnm", fa, fb, ph, optimize=True).astype(np.complex64)
                for s_ in range(nspin):
                    writer.F[:, iR, (ib + s_ * no)[:, None], (ia + s_ * no)[None, :]] = F
    writer.close()
    ff = read_ff(path)
    iq0 = int(np.argmin(np.abs(Qd).sum(axis=1)))
    dS = 0.0
    for iR, Rv in enumerate(R):
        c = cells.get(tuple(int(x) for x in Rv))
        if c is not None:
            dS = max(dS, float(np.abs(np.asarray(ff["F"][iq0, iR]).T[:no, :no] - c[1][:no, :no]).max()))
    return None, dS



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
    parser = argparse.ArgumentParser(
        description="FHI-aims -> WanTiBEXOS tight-binding input (DFT= \"S\"). Three modes (choose one): "
                    "--kpoints writes the k-point list for an FHI-aims run that prints H(k) and S(k); --wtb Fourier "
                    "transforms those H(k), S(k) to H(R), S(R) (fhi_tb.ham); --realspace reads H(R), S(R) and the "
                    "spin-orbit matrix written by the patched FHI-aims (patches/fhi-aims, output realspace_hs_soc) and "
                    "writes <name>-SOC.dat (or NP/SP). All modes write basis_set-* from control.in and geometry.in.",
        epilog="Examples:  python aims2wtb.py --kpoints --nk 9 9 1   |   python aims2wtb.py --wtb --nk 9 9 1 "
               "--directory run   |   python aims2wtb.py --realspace realspace-hs-soc.out --directory run")

    mode_group = parser.add_mutually_exclusive_group(required=True)
    mode_group.add_argument('--kpoints', action='store_true', help='mode: write the Monkhorst-Pack k-point list for the FHI-aims run (needs --nk)')
    mode_group.add_argument('--wtb', action='store_true', help='mode: Fourier transform the H(k), S(k) printed by FHI-aims to H(R), S(R) (needs --nk and --directory)')
    mode_group.add_argument('--realspace', metavar='FILE', nargs='?', const='realspace-hs-soc.out',
                            help='mode: read H(R), S(R) and the spin-orbit matrix written by the patched FHI-aims '
                                 '(output realspace_hs_soc; patches/fhi-aims) and write <name>-SOC.dat '
                                 '(or NP/SP with --no-soc) [FILE: realspace-hs-soc.out]')

    parser.add_argument('--nk', type=int, nargs=3, metavar=('N1', 'N2', 'N3'),
                        help='--kpoints/--wtb (required): Monkhorst-Pack k mesh of the run, e.g. --nk 9 9 1')
    parser.add_argument('--no-soc', action='store_true', help='--realspace: write the scalar-relativistic NP/SP file, without the spin-orbit term')
    parser.add_argument('--name', default='aims', help='--realspace: prefix of the tight-binding file [aims]')
    parser.add_argument('--efermi', type=float, default=None,
                        help='--realspace: energy zero in eV [midgap, or Fermi level, of a k mesh]')
    parser.add_argument('--nelec', type=float, default=None,
                        help='--realspace: number of electrons for the Fermi level [read from aims.out]')
    parser.add_argument('--rmatrix', action='store_true',
                        help="--realspace: also write <name>-<TYPE>_r.dat, <m,0|r|n,R> of the basis (needs 'output basis' and "
                             "'output h_s_matrices' in the run: the radial functions and basis-indices.out)")
    parser.add_argument('--formfactor', action='store_true',
                        help="--realspace: also write <name>-<TYPE>_ff.bin, the form factors <m,0|exp(iQ.r)|n,R> of the basis "
                             "for the BSE (same files as --rmatrix; needs --mesh)")
    parser.add_argument('--mesh', type=int, nargs=3, default=None, metavar=('NGX', 'NGY', 'NGZ'),
                        help='--formfactor: the k-point mesh of the BSE (required)')
    parser.add_argument('--ff-ecut', type=float, default=100.0,
                        help='--formfactor: exchange term up to hbar^2 G^2/2m <= this, eV [100]')
    parser.add_argument('--yes', action='store_true', help='--formfactor: write the file even when it exceeds 1 GB')
    parser.add_argument('--directory', type=str, default='.', help='--wtb/--realspace: folder with the FHI-aims outputs, control.in and geometry.in [.]')
    parser.add_argument('--shift', action='store_true', help='--kpoints/--wtb: use a shifted Monkhorst-Pack mesh [not shifted, Gamma-centred]')
    parser.add_argument('--method', choices=['vec', 'std'], default='vec',
                        help='--wtb: Fourier transform implementation, vec (vectorized, fast) or std (plain loops; same result) [vec]')
    parser.add_argument('--scissor', type=str, default="0.00000", help='--wtb: scissor operator in eV written in the header of fhi_tb.ham [0.00]')
    parser.add_argument('--force-hermitian',  action='store_true', help='--wtb: force H(R) to be Hermitian [off]. Warning: imposing this symmetry can give wrong results')
    parser.add_argument('--imag-threshold',type=float, help='--wtb: set to zero the imaginary parts smaller than this, e.g. 1e-10 [keep all]')
    parser.add_argument('--symmetrize',  action='store_true', help='--wtb: symmetrize the matrices between R and -R [off]')
    
    # ARGUMENT FOR POLARIZATION
    parser.add_argument('--polarization', choices=['np', 'sp'], default='np', help='--wtb: np (spin unpolarized) or sp (spin polarized: up and down blocks on the diagonal) [np]')

    parser.add_argument("--format", choices=("text", "binary"), default="text", help="--wtb/--realspace: " + FORMAT_HELP)
    parser.add_argument("--ff-only", action="store_true",
        help="write only the form factor file (implies --formfactor, needs --mesh): the other "
             "files in the output folder are not touched")
    parser.add_argument("--ff-img-tol", type=float, default=1.0e-3,
        help="--formfactor: relative tolerance on |q|^2 to treat periodic images of q as equivalent "
             "(they are all written) [1e-3]; raise it if wtb.x reports a q missing from the file")
    parser.add_argument("--orbitals", action="store_true", help=ORB_HELP)
    parser.add_argument("--orbitals-only", action="store_true", help=ORB_ONLY_HELP)
    args = parser.parse_args()
    if not args.ff_img_tol >= 0.0:
        parser.error("--ff-img-tol must be >= 0")
    globals()["TOL_IMG"] = args.ff_img_tol
    if args.orbitals_only:
        if args.ff_only:
            parser.error("choose --ff-only or --orbitals-only")
        args.orbitals, args.formfactor, args.rmatrix, args.format = True, False, False, "binary"
        args.directory = os.path.abspath(args.directory)
        os.chdir(ff_only_dir("."))
    if args.ff_only:
        if not args.realspace:
            parser.error("--ff-only works with --realspace")
        args.formfactor, args.rmatrix, args.format = True, False, "binary"
        args.directory = os.path.abspath(args.directory)
        os.chdir(ff_only_dir("."))
    if (args.kpoints or args.wtb) and args.nk is None:
        parser.error("--nk is required with --kpoints and --wtb")

    if (args.rmatrix or args.formfactor or args.orbitals) and not args.realspace:
        parser.error("--rmatrix, --formfactor and --orbitals work with --realspace")
    if args.formfactor and args.mesh is None:
        parser.error("--formfactor needs --mesh NGX NGY NGZ")
    if args.realspace:
        main_realspace(args.realspace, args.directory, args.name, not args.no_soc, args.efermi, args.nelec,
                       args.rmatrix, args.formfactor, args.mesh, args.ff_ecut, args.yes, args.format, args.orbitals)
    elif args.kpoints:
        main_generator_kpoints(args.nk,args.shift)

    elif args.wtb:
        # Set global variables if needed by subroutines
        global scisor
        scisor = args.scissor
        global shift
        shift = args.shift

        main_generator_hamiltonian(
            nk=args.nk,
            directory=args.directory,
            method=args.method,
            force_h=args.force_hermitian,
            imag_threshold=args.imag_threshold,
            simmetrization=args.symmetrize,
            polarization=args.polarization,
            fmt=args.format)

if __name__ == "__main__":
    main()
    ff_only_finish()
