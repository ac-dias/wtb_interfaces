<p align="center">
  <img src="docs/logo_grafeno.png" alt="wtb interfaces" width="460">
</p>

<p align="center">
  <b>From electronic-structure codes to WanTiBEXOS tight-binding models</b>
</p>

<p align="center">
  📖 <b>Documentation: <a href="https://ac-dias.github.io/wtb_interfaces/">ac-dias.github.io/wtb_interfaces</a></b>
  &nbsp;·&nbsp; <a href="docs/manual/wtb_interfaces_manual.pdf">PDF manual</a>
</p>

---

**wtb_interfaces** (WanTiBEXOS Interfaces) is a set of converters that turn the output of electronic-structure
codes (and of phonopy) into the tight-binding input files of [WanTiBEXOS](https://github.com/ac-dias/wantibexos):
the Hamiltonian H(R) and, for non-orthogonal bases, the overlap S(R) of every lattice vector R, a description
of the basis and, where the code allows it, the position matrix and the form factors used by the
Bethe-Salpeter (BSE) calculations of WanTiBEXOS.

Each converter is a single Python script in [`source/`](source/), runnable on its own (`--help` lists every
option). [`wtb_interfaces.py`](wtb_interfaces.py) is an interactive menu that asks for the parameters and calls
them. [`recipes/`](recipes/) has one worked example per interface, all on the MoS₂ monolayer. The documentation,
on the web at **<https://ac-dias.github.io/wtb_interfaces/>** and as a PDF manual,
[`docs/manual/wtb_interfaces_manual.pdf`](docs/manual/wtb_interfaces_manual.pdf), explains every interface and option,
the spin-orbit terms, the position matrix, the form factors, the recipes and the output files.

## Contents

- [What the converters write](#what-the-converters-write)
- [Interfaces at a glance](#interfaces-at-a-glance)
- [Interfaces in detail](#interfaces-in-detail)
- [Installation](#installation)
- [Usage](#usage)
- [Recipes and patches](#recipes-and-patches)
- [Conventions](#conventions)

## What the converters write

| file | WanTiBEXOS input | content |
|------|------------------|---------|
| tight-binding model | `PARAMS_FILE` | `DFT= S`: H(R) and S(R) of a non-orthogonal basis (text, or the binary `WTBTB001` layout with `PARAMS_FORMAT= "binary"`); `DFT= W`: H(R) of an orthogonal basis (WanTiBEXOS header + Wannier90 `hr.dat`) |
| `basis_set-<TYPE>` | `BASIS_SET` | one line per basis function: index, species, position, l, m, spin, orbital name (mandatory in every calculation) |
| position matrix `*_r.dat` | `BSE_CENTER_FILE` | ⟨i,0\|**r**\|j,R⟩ in the layout of Wannier90's `seedname_r.dat` |
| form factors `*_ff.bin` | `BSE_FF_FILE` | ⟨i,0\|e^{iQ·r}\|j,R⟩ for the Q vectors of the BSE (direct term on the BSE k mesh, exchange term up to a cutoff) |

`TYPE` is `NP` (spin unpolarized), `SP` (spin polarized: up and down blocks) or `SOC` (spinors: 2n × 2n, spin
up block then spin down, except the `DFT= W` models: Wannier90 ones keep Wannier90's order and those of
`lowdin2wtb.py` alternate up and down). All energies are in eV and all
lengths in Å; the energy zero written in the files is the Fermi level (midgap for insulators) unless stated.

**Text or binary.** Every `DFT= S` converter writes the model as text by default and, with `--format binary`, in the
binary `WTBTB001` layout (the same name with `.bin`: single precision, only the non-zero elements, much smaller and
read without parsing; `PARAMS_FORMAT= "binary"` in WanTiBEXOS, branch `mpi-dev`). `siesta2wtb.py` writes the binary
file by default. [`source/wtb_tbfile.py`](source/wtb_tbfile.py) converts between the two (`info`, `convert`). `DFT= W`
models (Wannier90, PAOFLOW-W) are text only: WanTiBEXOS has no binary layout for them.

## Interfaces at a glance

| interface | code | model | NP | SP | SOC | position matrix | form factors |
|-----------|------|:-----:|:--:|:--:|:---:|:---------------:|:------------:|
| [`aims2wtb.py`](source/aims2wtb.py) | FHI-aims | S | ✓ | ✓ | ✓ ¹ | ✓ ¹ | ✓ ¹ |
| [`crystal2wtb.py`](source/crystal2wtb.py) | CRYSTAL | S | ✓ | ✓ | ✓ ² | ✓ | ✓ |
| [`dftb2wtb.py`](source/dftb2wtb.py) | DFTB+ | S | ✓ | ✓ | ✓ ³ | ✓ ⁴ | ✓ ⁴ |
| [`siesta2wtb.py`](source/siesta2wtb.py) | SIESTA (via sisl) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`siesta2wtb-hsx.py`](source/siesta2wtb-hsx.py) | SIESTA 4 and 5 (HSX file, no sisl) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`honpas2wtb-hsx.py`](source/honpas2wtb-hsx.py) | HONPAS (HSX file, Gaussian-fitted basis) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`openmx2wtb.py`](source/openmx2wtb.py) | OpenMX | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`abacus2wtb.py`](source/abacus2wtb.py) | ABACUS (LCAO) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`cp2k2wtb.py`](source/cp2k2wtb.py) | CP2K (Quickstep) | S | ✓ | ✓ | — | ✓ | ✓ |
| [`gaussian2wtb.py`](source/gaussian2wtb.py) | Gaussian 16 (PBC) | S | ✓ | ✓ | — | ✓ | ✓ |
| [`pyscf2wtb.py`](source/pyscf2wtb.py) | PySCF (pyscf.pbc) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`gpaw2wtb.py`](source/gpaw2wtb.py) | GPAW (LCAO) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`turbomole2wtb.py`](source/turbomole2wtb.py) | Turbomole (riper) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`yaehmop2wtb.py`](source/yaehmop2wtb.py) | YAeHMOP (extended Hückel) | S | ✓ | ✓ | ✓ | ✓ | ✓ |
| [`paoflow2wtb.py`](source/paoflow2wtb.py) | Quantum ESPRESSO + PAOFLOW | W and S | ✓ | — | ✓ | centres | ✓ |
| [`wannier2wtb.py`](source/wannier2wtb.py) | Wannier90 | W | ✓ | ✓ | ✓ | Wannier90's own | ✓ ⁵ |
| [`phonopy2wtb.py`](source/phonopy2wtb.py) | phonopy | W (ω²) | phonons | — | — | — | — |

[`lowdin2wtb.py`](source/lowdin2wtb.py) is not tied to a code: it turns a `DFT= S` model of any of these interfaces into
an orthogonal `DFT= W` model ([below](#löwdin-orthogonalization--lowdin2wtbpy)).

¹ with the FHI-aims patch of this repository (`patches/fhi-aims`), `--realspace` route. ² post-SCF, spin-orbit part of the effective
core potentials, `crystal2wtb-soc.py` (proof of concept). ³ on-site SOC of DFTB+ from the `SpinOrbit` block.
⁴ exact with the basis functions of the Slater-Koster set; an approximate position matrix without them.
⁵ from the plots, real functions (NP, SP); spinors too with `--ff-unk` (`UNK` files and `seedname.chk`).

## Interfaces in detail

### FHI-aims — `aims2wtb.py`

- **Two routes.** FHI-aims as distributed writes H(k) and S(k) only at the k points you ask for. The interface
  writes a Monkhorst-Pack mesh as `output band` lines for `control.in` (`--kpoints`), FHI-aims prints H(k), S(k)
  on it (`output hamiltonian_matrix`, `output overlap_matrix`), and the interface does the inverse Fourier
  transform on the mesh (`--wtb`, NP/SP). With the patch of this repository (`output realspace_hs_soc`), FHI-aims
  writes H(R), S(R) and the spin-orbit operator of every cell in real space, and `--realspace` writes the model
  with SOC (or without, `--no-soc`).
- **Position matrix and form factors** (`--realspace --rmatrix`, `--formfactor --mesh ...`): add `output basis` and
  `output h_s_matrices` to `control.in`. The interface rebuilds the orbitals u(r)/r Y_lm from the radial functions
  FHI-aims writes (interpolated exactly as FHI-aims does), matches them to the columns through `basis-indices.out`,
  and integrates by bipolar quadrature (the all-electron core functions are too compact for a grid). The overlap
  of the rebuilt orbitals is printed against FHI-aims's; their difference is FHI-aims's own grid error (its
  max |S_ii − 1|, ~1e-4 with `light` grids, ~1e-6 with dense ones).
- **Handled conventions:** the cells refer to atoms wrapped into (−½, ½]; the real harmonics carry the
  Condon-Shortley phase (orbital signs are flipped so that the basis names are exact).
- **Limitations:** SOC needs the patched FHI-aims (see [`patches/fhi-aims/PATCH_README.md`](patches/fhi-aims/PATCH_README.md));
  the range of H(R) in the `--wtb` route is set by the k mesh; FHI-aims SOC is second-variational (compare with
  `calculate_all_eigenstates`); position matrix and form factors only in the `--realspace` route.
- **Validated:** MoS₂ with SOC, bands equal to FHI-aims' within 1.3e-6 eV; graphene (dense grid), overlap of the
  rebuilt orbitals and F(R; 0) equal to FHI-aims's S within 2.6e-6.

### CRYSTAL — `crystal2wtb.py`, `crystal2wtb-soc.py`

- Reads the Fock/Kohn-Sham and overlap matrices of every cell from the properties output (`PRINTOUT` with
  `FGRED`, `OVERLAP`; `BASISSET` for the basis table) and rebuilds the full matrices from the printed lower
  triangles of the cells R and −R.
- **SOC (`crystal2wtb-soc.py`):** CRYSTAL never prints the spin-orbit term. The script adds, post-SCF, the
  spin-orbit part of the effective core potentials (given with `INPSOC`), computed with PySCF from the same ECP
  parameters, to the scalar matrices.
- **Position matrix and form factors** (`--d12 RUN.d12 --rmatrix`, `--formfactor --mesh ...`; also in
  `crystal2wtb-soc.py`): the output prints the basis with 4 digits, so the basis set is read from the CRYSTAL input
  (user-defined shells), built with PySCF and matched to CRYSTAL's AOs on the printed overlap (order, normalization
  and sign of every AO); the integrals are analytic (PySCF). `--geometry SCF.out` takes the lattice and the atoms with
  12 digits from the output of the SCF run (the properties output prints the atoms with 3 decimals in bohr). For
  slabs and polymers only the periodic directions enter the form factors (CRYSTAL sets the others to 500 Å).
- **Limitations:** CRYSTAL prints 5 significant digits (bands accurate to ~1e-3 eV); the SOC route is a proof of
  concept (post-SCF, like CRYSTAL's `2NDVARIAT`, not the self-consistent two-component SCF) and needs PySCF;
  the position matrix and form factors need PySCF and the basis written in the `.d12`. G shells (CRYSTAL23) are
  supported: order m = 0, 1, −1, …, 4, −4, named `l4m<m>` in the basis file.
- **Validated:** MoS₂, SOC bands against CRYSTAL's `2NDVARIAT` within 1.8e-3 eV (spin splitting at K 0.1019 vs
  0.1020 eV); scalar bands within 5e-4 eV; basis of the `.d12` (f shells included) against the printed overlap
  within 1.0e-5 (its 5 decimals), and F(R; 0) likewise.

### DFTB+ — `dftb2wtb.py`

- Reads `hamreal*.dat` and `overreal.dat` (`WriteRealHS = Yes`); the half neighbour list of DFTB+ is completed
  and the cells are shifted to the positions of the geometry.
- **SOC (`--soc`):** DFTB+ cannot write the real-space Hamiltonian with SOC, but its SOC is on-site: the script
  reads the `SpinOrbit` block of `dftb_in.hsd` and adds ξ_l **L·S** exactly as DFTB+ does (`Dual = Yes`, the
  default, or `No`).
- **Position matrix and form factors:** the `.skf` files do not contain the basis functions. With them
  (`--wfc`: the radial grids sktwocnt used, or a waveplot `wfc.<set>.hsd`) both are exact; without them,
  `--rmatrix mulliken` gives the approximation (τ_i + τ_j + R)/2 S_ij(R).
- **Limitations:** the H written by `WriteRealHS` is the one of the first SCC iteration (rerun with
  `ReadInitialCharges` for the converged one); SOC on top of the scalar density (DFTB+'s own SOC run is
  self-consistent: differences ~0.01 eV); the exact position matrix and form factors need the basis functions
  of the set, which DFTB+ does not write.
- **Validated:** MoS₂ with SOC, bands equal to DFTB+'s within 5e-4 eV (non-SCC).

### SIESTA — `siesta2wtb.py`

- Reads the `.HSX` of the run (`SaveHS true`) through sisl, with the basis of the `*.ion.xml` files; all spin
  types (unpolarized, polarized, non-collinear, spin-orbit).
- Writes the model in the binary `WTBTB001` layout (default) or as text; position matrix and form factors from
  the numerical orbitals.
- **Limitations:** needs sisl (0.14 or newer) and the `*.ion.xml` files of the run next to the fdf (for
  `--rmatrix` and `--formfactor`).
- **Validated:** Sn₃O₄, position matrix and form factors against SIESTA's overlap.

### SIESTA without sisl — `siesta2wtb-hsx.py`

- Reads the `.HSX` file itself (numpy; scipy for the position matrix and form factors): the same H(R), S(R),
  `basis_set`, position matrix and form factors as `siesta2wtb.py`, for all spin types; the basis functions come from
  the `<label>.ion.xml` files of the run. SIESTA 5 (HSX versions 1, 2): the file is complete. SIESTA 4 (version 0): H, S in single precision, the
  cell and positions from the `.XV` file and E_F from the `.EIG` file (or `--efermi`).
- **Limitations:** Γ-only runs are refused; `--rmatrix`/`--formfactor` need the `*.ion.xml` files. With a fixed total spin SIESTA has one Fermi level per spin (see the manual).
- **Validated:** MoS₂ with SIESTA 5.4.2 and 4.1.5, NP, SP, non-collinear and SOC: matrices equal to `siesta2wtb.py`'s
  (1e-11 eV; 3e-6 eV for the single-precision SIESTA 4 file), bands equal to SIESTA's within 1e-4 eV; position matrix
  and form factors equal to `siesta2wtb.py`'s within 2e-10 Å and 7e-9 (SIESTA 5).

### HONPAS — `honpas2wtb-hsx.py`

`python honpas2wtb-hsx.py RUN.HSX --rmatrix --formfactor --mesh 45 45 1` reads the HSX, `.XV` and `.EIG` files of a
HONPAS run (SIESTA 4.1 formats). With `HFX.UseFittedNAOs` HONPAS builds H and S with Gaussian fits of the numerical
orbitals, so the position matrix and the form factors use the fits of the run's `nao2gto_fit.yml` (`--fit`), not
`*.ion.xml` files. The printed `max |S(quadrature) - S(SIESTA)|` should be about 1e-4.

### OpenMX — `openmx2wtb.py`

- Reads the `.scfout` (`HS.fileout on`, OpenMX 3.9/4.0), including the spin-orbit blocks of non-collinear runs.
- Position matrix from OpenMX's `OLPpo`; form factors from the radial functions of the `.pao` files.
- Orbital optimization (`orbitalOpt.Method`, bases such as `Mo7.0-s3>2p2>1`): the H is in the contracted orbitals.
  OpenMX keeps only an orthonormalized combination of them (`.oopt`, or the `.pao` files of `CntOrb.fileout on`),
  so for the form factors the interface fits the matrix that takes it back to the basis of the `.scfout` to OpenMX's
  overlap.
- **Limitations:** g shells are not supported for the basis file and the form factors.
- **Validated:** bands equal to OpenMX's within ~1e-8 eV (NP, SP and SOC); with orbital optimization, H and form
  factors equal to those of a rerun with the optimized orbitals as primitive basis (7e-5 eV, 1.5e-5).

### ABACUS — `abacus2wtb.py`

- Reads the sparse H(R), S(R) and r(R) of an LCAO run (`out_mat_hs2`, `out_mat_r`), including spinor runs.
- **Handled conventions:** the real harmonics of ABACUS are (−1)^m times the usual ones and, with SOC, the spin is
  the innermost index (reordered into spin blocks).
- **Validated:** GaAs NP/SOC and Fe SP, bands equal to ABACUS' within 8e-5 eV.

### CP2K — `cp2k2wtb.py`

- Reads the CSR files of every periodic image (`KS_CSR_WRITE`/`S_CSR_WRITE` with `REAL_SPACE T`, k-point runs).
- **Limitations:** **no SOC** — CP2K only has post-SCF SOC and never writes the Hamiltonian with it; the CSR
  files are written slowly when there are many images; the images refer to atoms wrapped into [−½, ½) (handled).
- **Validated:** MoS₂, bands equal to CP2K's within 2.4e-5 eV.

### Gaussian 16 — `gaussian2wtb.py`

- Reads the Fock matrix of every cell from the formatted checkpoint (`.fchk`) and the overlap from the log
  (`iop(3/33=4)`), or rebuilds the overlap exactly from the basis (`--overlap quadrature`, needs `5D 7F`). The
  form factors are computed by bipolar quadrature (all-electron core functions are too compact for a grid).
- **Limitations:** **no SOC** (Gaussian has no SOC in periodic DFT); the log is large; the overlap of the log has
  6 digits.
- **Validated:** h-BN, Γ eigenvalues equal to the orbital energies of the `.fchk` within 1.2e-6 eV.

### PySCF — `pyscf2wtb.py`

- From a converged k-point run (`KRKS`/`KUKS`/`KGKS`), in a script (`pyscf2wtb.export(mf, ...)`) or from a
  chkfile. SOC through two-component runs: X2C (`.x2c1e()`) or the spin-orbit part of the GTH pseudopotentials
  (`cell.pseudo = "gth-pbe-soc"`, `with_soc = True`). Position matrix and form factors are analytic.
- **Limitations:** needs a full Γ-centred mesh that covers the range of the basis (the aliasing is printed);
  the chkfile route does not keep `with_soc` (use the script route for SOC).

### GPAW — `gpaw2wtb.py`

- From an LCAO run (`.gpw` or in a script): H(k), S(k) on a Γ-centred mesh, Fourier transformed.
- **SOC (`--soc`):** GPAW's spin-orbit term of the PAW spheres is applied to the LCAO basis through the PAW
  projections and added to the scalar Hamiltonian.
- **Limitations:** SOC on spin-unpolarized runs, and needs all projections in one process (serial run or the
  script route); the position matrix and form factors are those of the pseudo basis functions (the PAW correction
  of the position matrix is optional, `--paw-correction`).
- **Validated:** Si bands within 4e-13 eV; MoS₂ SOC eigenvalues equal to GPAW's `soc_eigenstates` within 4e-5 eV.

### Turbomole — `turbomole2wtb.py`

- `riper` (Turbomole's periodic DFT) prints neither the Kohn-Sham nor the overlap matrix, but keeps the converged
  orbitals of all bands of every k point (`RIPER.BANDS`, `2C.RIPER.BANDS`). The converter rebuilds S(k) from the
  basis set of `control` (PySCF), checks C⁺SC = 1 and gets H(k) = S C ε C⁺ S (exact: C is square), then H(R) by a
  Fourier transform over the k mesh; S(R) is computed exactly in real space. NP (closed shells), SP (`$uhf`) and
  SOC (self-consistent two-component run, `$riper lghf on` + `$soghf`, with a spin-orbit ECP); 1D, 2D and 3D.
  Position matrix and form factors are analytic (PySCF).
- **Limitations:** a uniform k mesh (`$kpoints nkpoints`) that covers the range of the basis (the converter compares
  its eigenvalues with riper's at Γ, off the shifted mesh); the basis written in `control` (no `->` references);
  needs PySCF; shells up to f.
- **Validated:** MoS₂ (NP, SOC), h-BN, a ferromagnetic Li chain (SP, 1D) and diamond (3D): eigenvalues equal to
  riper's off the mesh within 1e-6–1e-4 eV; WanTiBEXOS bands equal to riper's band path within 1e-4–3e-3 eV (the
  Fourier interpolation of the mesh).

### YAeHMOP — `yaehmop2wtb.py`

- Reads H(k), S(k) dumped by YAeHMOP on a full Γ-centred mesh (`Dump Hamil`, `Dump Overlap`) and Fourier
  transforms them exactly; NP, SP and SOC runs; position matrix and form factors of the Slater orbitals.
- **YAeHMOP version:** the fork [ac-dias/yaehmop](https://github.com/ac-dias/yaehmop) (branch `master`, executable `yaehmop`), which adds
  spin-orbit coupling (`--soc`), spin-polarized runs with two parameter tables (`--parm-up`/`--parm-down`) and the
  dumps of H(k) and S(k) on a k list that the interface reads.
- **Limitations:** the mesh must resolve the overlap radius (N ≥ 2r + 1) and be written with ≥ 12 decimals.

### Quantum ESPRESSO + PAOFLOW — `paoflow2wtb.py`

- Runs PAOFLOW on a pw.x save directory (projection on pseudo-atomic orbitals, projectability filter, Löwdin
  orthogonalization) and writes the model both as `DFT= W` and as `DFT= S` (S = 1), plus the orbital centres as
  the position matrix and the form factors of the Löwdin orbitals.
- **SOC:** from a fully relativistic pw.x run (`noncolin`, `lspinorb`, FR pseudopotentials) the interface rotates
  PAOFLOW's |j, m_j⟩ spinors to real harmonics × spin (s, p, d, f) with the matrix of the spinors PAOFLOW builds,
  and writes `<seed>-SOC.dat` (with `basis_set-SOC-W`) and `tb-SOC.dat` (with `basis_set-SOC`). PAOFLOW's own `j_to_lm_hamiltonian` (3.0.0) is not
  used: its Clebsch–Gordan signs do not match those spinors, so its orbitals mix the spin between shells. Time
  reversal is imposed for non-magnetic runs (`--no-tr-sym` keeps PAOFLOW's model, which splits Kramers pairs by
  a few meV).
- **Non-orthogonal model (`--nonortho`):** PAOFLOW's model is in the Löwdin orbitals |w⟩ = |φ⟩S^{−½} of its
  pseudo-atomic orbitals; with `--nonortho` the `DFT= S` file holds it in the pseudo-atomic orbitals themselves,
  H_PAO(k) = S^½ H S^½, with their overlap S(R). Same bands on the k grid; the `DFT= W` file stays orthogonal.
- **Form factors (`--formfactor`):** of the orbitals of the tight-binding files: the Löwdin orbitals, or the
  pseudo-atomic orbitals with `--nonortho` (F(R;0) = S(R) of the file); for SOC, of the spinor orbitals (both
  components), 2n orbitals in the order of `tb-SOC.dat`.
- **Limitations:** no collinear spin polarization (nspin = 2); runs in the environment of PAOFLOW (its own MPI).

### Wannier90 — `wannier2wtb.py`

- Adds the WanTiBEXOS header to `seedname_hr.dat` (`DFT= W`) and writes the basis file from the projections;
  spinor models (`spinors = true`) are written as `SOC`. Wannier90's `seedname_r.dat` is the position matrix.
- **Layers (`--rmat-2d`):** with one k point along z, Wannier90 writes the z dipoles with the wrong sign when the layer is
  at the middle of the cell; `--rmat-2d` writes `seedname_r2d.dat`, corrected from `seedname.mmn` and `seedname.chk`.
- **Spin polarized (`--down`):** Wannier90 treats the two spin channels in two runs (`spin_component = 'up'`/`'down'`
  in pw2wannier90); `wannier2wtb.py seed_up --down seed_dn` writes one `SP` file with the two `hr.dat` (the layout
  `wtb.x` reads for `DFT= W`), `basis_set-SP`, the block-diagonal position matrix and, with `--formfactor`,
  `PREFIX-SP_ff.bin` (each channel's form factors on its own spin block; the `.win` of the down run needs
  `spin = down` so that Wannier90 plots it from `UNKnnnnn.2`). Use the same projections and `num_wann` in both runs
  (the interface warns otherwise). Step by step: the Wannier90 page of the documentation.
- **Form factors:** from the plotted (real) Wannier functions, or, with `--ff-unk`, from the `UNK` files and `seedname.chk`
  (VASP, pw2wannier90), spinors too. `--ff-save` keeps the functions in `seedname_wf.bin`, and `--ff-load` computes the
  form factors of any other BSE mesh from it, without the `UNK` files. Validated on BN (VASP) and, for spinors, on MoS2 and WS2 (VASP with SOC).
- **Limitations:** `use_ws_distance` corrections are not applied; the `UNK` files of VASP lack the PAW augmentation.

### phonopy — `phonopy2wtb.py`

- Writes the dynamical matrix D(R) as an orthogonal `NP` "Hamiltonian" whose eigenvalues are ω², from
  `phonopy.yaml`/`phonopy_disp.yaml` and `FORCE_CONSTANTS` or `FORCE_SETS` only.
- **Limitations:** the non-analytical (LO-TO) correction is not included; WanTiBEXOS needs `NOCPF` to be set,
  and its band output is shifted by the maximum of that branch.
- **Validated:** MoS₂ phonons, WanTiBEXOS reproduces phonopy within 1e-4 THz².

### Löwdin orthogonalization — `lowdin2wtb.py`

Reads a `DFT= S` model of any interface (text or binary; NP, SP or SOC) with its `basis_set`, and writes the same model
in the symmetrically orthogonalized basis, H⊥(k) = S(k)^(-1/2) H(k) S(k)^(-1/2), as `DFT= W`: no S(k) in the
WanTiBEXOS eigenproblem. The position matrix (`--rmatrix`) and the form factors (`--formfactor`) of the original basis
are transformed exactly; without `--rmatrix` only the orbital centres are written. It needs only numpy.

```bash
python3 source/lowdin2wtb.py tb-NP.dat --rmatrix tb-NP_r.dat --formfactor tb-NP_ff.bin   # mesh: that of the _ff.bin
python3 source/lowdin2wtb.py tb-NP.dat --mesh 12 12 1                                     # without form factors
```

The transformation is done on a k mesh, which has to cover the reach of the Löwdin orbitals: check the edge values the
script prints. A Fortran version with the same options is distributed with WanTiBEXOS (`utils/lowdin2wtb.F90`, branch
`dev`).

## Installation

### With `install.sh` (recommended)

```bash
git clone <this repository>
cd wtb_interfaces
./install.sh                    # or: ./install.sh -p /path/to/env   (./install.sh --help for all options)
```

It needs conda (Miniforge, Miniconda or Anaconda; mamba is used if found) and:

1. creates a conda environment (`wtb_interfaces`, from conda-forge) with every dependency: numpy, scipy, sisl,
   tabulate, phonopy, matplotlib, PySCF and GPAW (`--no-pyscf`, `--no-gpaw` to skip them; `--with-paoflow[=SRC]`
   adds PAOFLOW with mpi4py);
2. checks that GPAW finds its PAW setups (conda-forge's GPAW ships them);
3. installs the converters and the menu in `<env>/share/wtb_interfaces` with one command per converter
   (`aims2wtb`, `siesta2wtb`, ..., `wtb-interfaces` for the menu, `wtb-python` for the Python of the
   environment), usable from any folder, with or without activating the environment;
4. makes `pyscf2wtb` and `gpaw2wtb` importable in the environment (for `pyscf2wtb.export(mf, ...)`);
5. if Environment Modules (or Lmod) is installed, writes a modulefile, so that `module load wtb_interfaces`
   puts the commands in the PATH. The modulefile goes next to the other modules (the folder of `MODULEPATH` that
   holds them, or `--module-dir`), with `sudo` if that folder is not writable.

Then use any of

```bash
conda activate wtb_interfaces
module load wtb_interfaces
export PATH=<env>/share/wtb_interfaces/bin:$PATH
```

Run `./install.sh` again after updating the repository: on an existing environment it only reinstalls the
converters, the commands and the module (`--recreate` rebuilds the environment).

### Which converters need PySCF

PySCF ([pyscf.org](https://pyscf.org)) is a dependency of these converters only; the others do not import it.

| converter | what PySCF does there | when |
|-----------|----------------------|------|
| `pyscf2wtb.py` | it is the code being converted (runs inside the PySCF run, or reads its chkfile) | always |
| `turbomole2wtb.py` | overlap S(k), S(R) of the basis set (the H is rebuilt from it); position matrix and form factors | always |
| `crystal2wtb-soc.py` | spin-orbit integrals of the ECPs (`ECPso`); position matrix and form factors | always |
| `crystal2wtb.py` | position matrix and form factors from the basis of the `.d12` | only with `--rmatrix` / `--formfactor` |

`install.sh` installs PySCF unless `--no-pyscf` is given; in the menu, `WTB_PYSCF_PYTHON` chooses the Python that
runs these converters.

### By hand

```bash
pip install -r requirements.txt
```

The base requirements are Python ≥ 3.8 with numpy and scipy. Each interface then needs the Python packages of
its code: sisl (SIESTA, `siesta2wtb.py`; `siesta2wtb-hsx.py` needs only numpy), phonopy (phonopy), PySCF (`pyscf2wtb.py`, `turbomole2wtb.py`, `crystal2wtb-soc.py`, and
`crystal2wtb.py --rmatrix/--formfactor`; see above), GPAW (`gpaw2wtb.py`,
runs with GPAW's Python) and PAOFLOW with mpi4py (`paoflow2wtb.py`, runs in PAOFLOW's environment). See
[`requirements.txt`](requirements.txt).

### Regenerating only the form factors: `--ff-only`

The form factors are the only output that depends on the BSE k mesh. Every converter with `--formfactor` also has
`--ff-only`: run the same command with the new `--mesh` and `--ff-only`, and only the `*_ff.bin` is written (it
replaces the old one of the same name); H(R), S(R), `basis_set-*` and the position matrix are not touched. The model
is still read and converted, into a temporary folder that is deleted at the end. `lowdin2wtb.py` needs
`--formfactor FF_BIN` with it.

### Orbitals in real space: `--orbitals`

`plot_exciton.py real` of WanTiBEXOS needs the basis functions to draw an exciton. Every converter except phonopy writes
them: `<name>-<TYPE>_orb.npz` with `--orbitals` (`--orbitals-only`: just this file), `lowdin2wtb.py --orbitals
BASIS_orb.npz` for a Loewdin model, `<seed>_wf.bin` with `paoflow2wtb.py --orbitals` and `wannier2wtb.py --ff-save`. Then:

```bash
python3 plot_exciton.py real out/exciton.bin --orbitals siesta-NP_orb.npz --hole 0 0 10.6
```

Layout of the file: [`docs/outputs.md`](docs/outputs.md).

### Periodic images of q: `--ff-img-tol`

On the border of the Brillouin zone a q of the mesh has several images of the same length, and all of them are
written. `--ff-img-tol` (default `1e-3`, relative difference in |q|^2) sets when two lengths count as equal. A lattice
that is only approximately symmetric (a relaxed cell) can need it: raise it if `wtb.x` reports that a q of the BSE mesh
is missing from the file. A larger value only adds vectors to the file. `lowdin2wtb` keeps the vectors of its input.

## Usage

Every converter is a standalone script; `--help` explains every option:

```bash
python source/openmx2wtb.py mos2.scfout --rmatrix --formfactor --mesh 12 12 1
python source/dftb2wtb.py --spin np --ham-s1 hamreal1.dat --overlap overreal.dat --lat lattice.dat \
       --geo geo.gen --soc dftb_in.hsd
python source/wannier2wtb.py mos2 --efermi -1.2
```

or the interactive menu, which asks for the parameters and builds the command:

```bash
python wtb_interfaces.py
```

Run the menu with the Python that has the dependencies of the interface you use: the scripts run with the same
Python as the menu. If PySCF or GPAW live in another Python, point the menu to it with the environment variables
`WTB_PYSCF_PYTHON` and `WTB_GPAW_PYTHON` (e.g. `export WTB_GPAW_PYTHON=gpaw-python`).

## Recipes and patches

- [`recipes/`](recipes/): one recipe per interface on the MoS₂ monolayer (PBE with spin-orbit coupling wherever
  the code and the interface allow it): inputs of the code, the converter, WanTiBEXOS input and a README with
  every step and every option. See [`recipes/README.md`](recipes/README.md).
- [`patches/fhi-aims/`](patches/fhi-aims/): the FHI-aims patch that writes H(R), S(R) and the spin-orbit
  operator in real space.

## Conventions

- **Real spherical harmonics:** every basis file uses the (l, m) order of sisl/SIESTA, m = −l…l
  (p: y, z, x; d: xy, yz, z², xz, x²−y²; f: …), with the orbital name in the last column, and every orbital has the sign
  of its name (px ∝ +x). Codes with other orders or signs (ABACUS, FHI-aims, OpenMX, CRYSTAL, Turbomole, Quantum
  ESPRESSO, SIESTA, HONPAS) are converted or named accordingly.
- **Phases:** H(k) = Σ_R e^{ik·R} H(R), with H_ij(R) = ⟨i,0|H|j,R⟩ (lattice vectors only).
- **File order:** in the text `DFT= S` files the row index runs fastest, as WanTiBEXOS reads them.
