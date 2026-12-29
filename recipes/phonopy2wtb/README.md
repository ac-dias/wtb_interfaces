# Recipe: phonopy → WanTiBEXOS (MoS₂ monolayer phonons)

This recipe writes the **dynamical matrix** of phonopy as a WanTiBEXOS tight-binding "Hamiltonian", so that
WanTiBEXOS treats the phonons as a tight-binding model: its eigenvalues are the squared frequencies **ω²**.
It covers three steps:

1. converting the phonopy outputs of a MoS₂ monolayer with `phonopy2wtb.py` (the phonopy calculation itself is
   already done: its outputs are in `phonopy/`);
2. computing the phonon bands with WanTiBEXOS (`wtb.x`);
3. comparing them with phonopy's own bands (`compare_bands.py`).

The whole recipe runs in about a minute. Validated: WanTiBEXOS reproduces phonopy within 1.0e-4 THz² in ω²
(max ω² = 193 THz²) and 1.6e-3 THz in ω, along Γ–M–K–Γ.

## Contents

| file | what it is |
|------|------------|
| `phonopy/phonopy_disp.yaml` | phonopy's structure file: primitive cell, 4×4×1 supercell, masses, displacements |
| `phonopy/FORCE_CONSTANTS` | force constants of the supercell (phonopy text format) |
| `phonopy/FORCE_SETS` | the forces of the displaced supercells (alternative to `FORCE_CONSTANTS`) |
| `out-interface/` | where the converter writes its outputs |
| `wtb/input.dat` | WanTiBEXOS input |
| `compare_bands.py` | overlays the WanTiBEXOS bands on phonopy's (figure) |
| `run_recipe.pbs` | runs all the steps below in one go (PBS) |

The converter is `phonopy2wtb.py`, in this folder (the same script as `../../source/phonopy2wtb.py` and the `phonopy2wtb` project).

## Requirements

- Python 3 with **phonopy** (tested with 2.20) and numpy; matplotlib for the figure.
- WanTiBEXOS (`wtb.x`).
- No DFT code: `phonopy2wtb.py` only needs the phonopy outputs.

## Quick run

```bash
qsub run_recipe.pbs
```

---

## Step by step

### Background: the dynamical matrix as a Hamiltonian

phonopy gives the force constants Φ between the atoms of a supercell. The dynamical matrix in real space is

    D_(i,a),(j,b)(R) = Φ_ab(atom i in cell 0, atom j in cell R) / sqrt(M_i M_j)

and its Fourier sum D(q) = Σ_R e^{iq·R} D(R) has the eigenvalues ω²(q). This is exactly how WanTiBEXOS builds
H(k) from H(R), so D(R) can be written in the orthogonal WanTiBEXOS format (`NP`, close to Wannier90's
`_hr.dat`), with a basis of 3 × N_atoms elements (atom × Cartesian direction): 9 for MoS₂.

### The phonopy outputs (`phonopy/`)

`phonopy2wtb.py` uses phonopy as a library and reads only:

- a structure file, `phonopy.yaml` or `phonopy_disp.yaml` (here `phonopy_disp.yaml`, written by
  `phonopy -d --dim 4 4 1`: primitive cell a = 3.166 Å, 4×4×1 supercell, masses);
- the force constants, either `FORCE_CONSTANTS` (`--fc`) or `FORCE_SETS` (`--fs`, phonopy then builds the force
  constants; `phonopy -f` writes it from the forces of the displaced supercells). Without `--fc`/`--fs` the
  script looks for `FORCE_CONSTANTS`, then `FORCE_SETS`, next to the yaml.

The `phonopy.yaml` of this calculation is malformed (phonopy 2.4.2 copied a commented line of the `.conf`), so
the recipe uses `phonopy_disp.yaml`.

### Step 1: convert

```bash
cd out-interface
python3 ../phonopy2wtb.py ../phonopy/phonopy_disp.yaml --fc ../phonopy/FORCE_CONSTANTS \
    -o tb_phonon.dat --basis-out basis_phonon.dat \
    --band '0 0 0  1/2 0 0  1/3 1/3 0  0 0 0' --band-points 100 \
    --kpath-out kpoints_phonon.dat --ref-out bands_phonopy_ref.dat --check
```

The script prints:

```
  atoms/basis    : 3 atoms -> 9 modes
  supercell      : [4, 4, 1]
  R vectors      : 27
  units          : omega^2 in THz^2 (conv. factor 244.4)
  hermiticity    : max|D(R)-D(-R)^T| = 4.036e-02 (enforced)
  check          : 300 q-points, max|dw2| = 4.832e-13 THz^2 (max w2 = 193) -> OK
```

- **`R vectors: 27`:** the cells of D(R). Images of the supercell at the same distance (phonopy's minimum-image
  multiplicity) are written as separate R vectors with weight 1/multiplicity, which reproduces phonopy's D(q)
  exactly.
- **`hermiticity`:** D(−R) = D(R)ᵀ is imposed by averaging (`--no-hermitize` to switch it off); the number is
  how far the raw force constants were from it.
- **`check`:** ω² of the written matrices against phonopy on 300 q points (along `--band`): ~1e-13 THz², the
  conversion is exact.

The files in `out-interface/`:

| file | what it is |
|------|------------|
| `tb_phonon.dat` | D(R) in the WanTiBEXOS `NP` format: Fermi level 0, scissor 0, lattice vectors (Å), 9 basis elements, 27 R vectors, `ffactor` = 1, then `R1 R2 R3 m n Re Im` |
| `basis_phonon.dat` | the basis in the order of the matrix: species, mass (amu), x y z (Å, `--basis-coords C`; `D` for fractional), displacement component x/y/z |
| `kpoints_phonon.dat` | the WanTiBEXOS k path written from `--band` (Γ–M–K–Γ, 100 points per segment) |
| `bands_phonopy_ref.dat` | phonopy's ω² along the same path, the reference |

Options: `-u thz2|ev2|mev2|cm2` (unit of ω², default THz²), `--symmetrize-fc` (let phonopy symmetrize the force
constants). The non-analytical (LO-TO) correction is not included.

### Step 2: bands with WanTiBEXOS

```bash
cp out-interface/tb_phonon.dat out-interface/kpoints_phonon.dat wtb/
cd wtb
wtb.x < input.dat
```

> **Note:** WanTiBEXOS versions with the mandatory `BASIS_SET=` keyword do not run this input: phonon models have
> no `basis_set` file and will be handled separately in WanTiBEXOS. Use an earlier `wtb.x` for this step.

`wtb/input.dat` reads `tb_phonon.dat` and `kpoints_phonon.dat`; the bands land in `wtb/out/bands.dat`. Two
points of the input are particular to phonons:

- the "Fermi level" of the file is 0 and ω² ≥ 0, so WanTiBEXOS cannot find the number of occupied bands by
  itself: `NOCPF= 3` sets it (the three acoustic branches);
- WanTiBEXOS writes the bands as E − max(band `NOCPF`): `wtb/out/bands.dat` is ω² shifted by the maximum of the
  third branch (`compare_bands.py` undoes it).

### Step 3: compare with phonopy

```bash
python3 compare_bands.py wtb/out/bands.dat out-interface/bands_phonopy_ref.dat --nocpf 3 --klabels 'G M K G' -o bands_compare.png
python3 compare_bands.py wtb/out/bands.dat out-interface/bands_phonopy_ref.dat --nocpf 3 --klabels 'G M K G' --omega -o bands_compare_omega.png
```

It prints the shift it removed and the largest difference, and draws WanTiBEXOS (dashed) over phonopy (grey):
in ω² (first command) or in ω = sqrt(ω²) (`--omega`). For this recipe:

```
max |w2_wtb - w2_phonopy| = 1.004e-04   (max w2 = 192.9672)
max |w_wtb - w_phonopy| = 1.624e-03   (max w = 13.8913)
```

The difference in ω² is the single precision of WanTiBEXOS; in ω it is larger near Γ, where the square root
amplifies it.

## Other systems

Run phonopy as usual (`phonopy -d --dim ...`, forces with any calculator, `phonopy -f` or the force constants),
then give `phonopy2wtb.py` the yaml and `FORCE_SETS`/`FORCE_CONSTANTS`; lengths in the units of the calculator
(e.g. bohr for QE) are converted to Å. For a 3D system set `SYSDIM= "3D"` in `wtb/input.dat`.

## Interface options

All the options of the converter, as printed by its `--help` (the converter is the `.py` file of this recipe; the defaults are in brackets).


| option | value | what it does |
|--------|-------|--------------|
| `yaml` (positional) | YAML | phonopy.yaml or phonopy_disp.yaml (structure, supercell, masses) |
| `--fc` | FILE | FORCE_CONSTANTS file (phonopy text format or force_constants.hdf5) |
| `--fs` | FILE | FORCE_SETS file (force constants are built by phonopy) |
| `-o`, `--output` | OUTPUT | output Hamiltonian file (default: tb_phonon.dat) |
| `-u`, `--units` | cm2\|ev2\|mev2\|thz2 | unit of omega^2 (default: thz2) |
| `--symmetrize-fc` | — | let phonopy symmetrize the force constants |
| `--basis-out` | BASIS_OUT | file describing the basis order of the matrix: species, mass, position, x/y/z component (default: basis_phonon.dat) |
| `--basis-coords` | C\|D | positions in the basis file: C = cartesian (Angstrom), D = direct/fractional (default: C) |
| `--no-hermitize` | — | do not enforce D(-R) = D(R)^T |
| `--band` | 'q1 q2 ...' | q-path nodes in reduced coordinates (fractions allowed); writes a WanTiBEXOS KPATH file and the phonopy reference omega^2 |
| `--band-points` | BAND_POINTS | points per segment for --band (default: 100) |
| `--kpath-out` | KPATH_OUT | WanTiBEXOS KPATH file written with --band (default: kpoints_phonon.dat) |
| `--ref-out` | REF_OUT | phonopy reference omega^2 written with --band (default: bands_phonopy_ref.dat) |
| `--check` | — | compare omega^2 from the written matrices with phonopy (along --band if given, else at random q-points) |
| `--version` | — | show the version and exit |
