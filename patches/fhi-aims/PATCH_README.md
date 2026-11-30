# FHI-aims patch: `output realspace_hs_soc`

A patch for FHI-aims that writes, for **every lattice vector R**, the Kohn-Sham Hamiltonian H(R), the
overlap S(R) and the three components of the spin-orbit operator Π(R) to a text file
(`realspace-hs-soc.out`). This is what the interface `source/aims2wtb.py --realspace` reads to build the
WanTiBEXOS tight-binding model **with spin-orbit coupling**.

File: `fhi-aims-261002-realspace-hs-soc.patch` (made against FHI-aims **261002**).

## Why the patch

- FHI-aims computes the SOC in real space (`soc/integrate_soc_matrix.f90`: the `soc_matrix`, the three
  components of p × ∇V × p with the ZORA prefactors already included), but only uses it internally, in the
  second-variational step; it never writes it.
- The existing `output h_s_matrices`, for periodic systems, writes H and S **summed at Γ** (all cell phases
  set to 1 in `output_real_matrices_aij`), not cell by cell.

## What the patch changes (5 files)

| File | Change |
|---|---|
| `src/soc/output_realspace_hs_soc.f90` | new routine that writes `realspace-hs-soc.out` |
| `src/soc/CMakeLists.txt` | adds the new routine to the build |
| `src/runtime_choices.f90` | variable `out_realspace_hs_soc` |
| `src/read_control.f90` | reads `output realspace_hs_soc` from `control.in` (default: off) |
| `src/soc/calculate_second_variational_soc.f90` | calls the routine right after `integrate_soc_matrix` |

Nothing changes in the calculation: one extra file is written when the keyword is present.

## How to apply and compile

```bash
cp -r fhi-aims.261002 fhi-aims.261002-fork          # (optional) a copy of the source
cd fhi-aims.261002-fork
patch -p1 < /path/to/wtb_interfaces/patches/fhi-aims/fhi-aims-261002-realspace-hs-soc.patch
# check first:  patch -p1 --dry-run < ...
mkdir build && cd build
cmake -C ../initial_cache.cmake ..                    # the same initial_cache as the regular build
make -j 16
```

Use the same compilers, libraries (MPI, BLAS/LAPACK, ScaLAPACK, ...) and `initial_cache.cmake` options as your
regular FHI-aims build, so that the patched binary differs only by the new output. If the machine where you
compile has no `cmake`, a recent one can be installed with `pip install cmake`; CMake 4.x needs
`-DCMAKE_POLICY_VERSION_MINIMUM=3.5` (or the environment variable `CMAKE_POLICY_VERSION_MINIMUM=3.5`) for the
FHI-aims build files. Keep the patched executable apart from the regular one (e.g. under its own name or
folder): the patch changes no result, but only the patched binary understands `output realspace_hs_soc`.

## How to use

In `control.in` (SOC must be switched on, since the matrix is computed in the SOC routine):

```
include_spin_orbit    non_self_consistent
output realspace_hs_soc
output basis               # only for aims2wtb.py --rmatrix/--formfactor: the radial functions
output h_s_matrices        # only for aims2wtb.py --rmatrix/--formfactor: basis-indices.out
```

Restrictions: periodic systems only (packed `PM_index` format) and without `use_local_index` (the same
condition as `output h_s_matrices`); otherwise the routine prints a warning and writes nothing.

Then:

```bash
python3 aims2wtb.py --realspace realspace-hs-soc.out --directory .     # aims-SOC.dat + basis_set-SOC
python3 aims2wtb.py --realspace --no-soc --directory .                 # aims-NP.dat (or SP) without SOC
python3 aims2wtb.py --realspace --rmatrix --formfactor --mesh 12 12 1  # + aims-SOC_r.dat, aims-SOC_ff.bin
```

## Format of `realspace-hs-soc.out` (atomic units: Hartree, bohr)

```
# header line
n_basis n_spin n_cells n_entries
lattice_vector 1   (3 numbers, bohr)
lattice_vector 2
lattice_vector 3
n_cells lines:    i_cell  R1 R2 R3        (cell_index: R in units of the lattice vectors)
n_entries lines:  i_cell  i  j  S  H(spin 1) [H(spin 2)]  Pi_x  Pi_y  Pi_z
```

Each line is the element ⟨i,0|X|j,R⟩ with i ≤ j (the packed upper triangle of FHI-aims). The other
triangle: X_ji(−R) = X_ij(R) for H and S; Π_ji(−R) = −Π_ij(R) (Π is real and antisymmetric).

FHI-aims builds the SOC in the Bloch basis as (`construct_soc_hamiltonian.f90`)

```
V_c(k) = -i sum_R exp(i k.R) Pi_c(R),      H_SOC = sigma_x V_x + sigma_y V_y + sigma_z V_z
```

and the interface uses the same, in real space and in the full basis (spin up, then down):

```
H_uu = H + V_z,  H_dd = H - V_z,  H_ud = V_x - i V_y,  H_du = V_x + i V_y,   V_c(R) = -i Pi_c(R)
```

Two FHI-aims conventions handled by the interface (they do not change the bands, but they matter for the
orbital names and for any quantity built from the basis functions):

- the cells of the real-space matrices refer to the atoms wrapped into **(−½, ½]** in fractional
  coordinates: the block (a, b) of cell R is moved to R + n_a − n_b;
- FHI-aims' real spherical harmonics carry the **Condon-Shortley phase** ((−1)^m for m > 0: px, dxz, fxz2,
  fx(x²−3y²) with the opposite sign): the interface flips the sign of those orbitals in H, S and Π, so that
  `basis_set-*` gives their exact names.

Note: FHI-aims applies the SOC in second variation, projecting onto the scalar-relativistic states it
computed (`n_states`). The interface uses the full basis; to compare with FHI-aims' own SOC bands, use
`calculate_all_eigenstates` (n_states = n_basis).

## Validation

MoS₂ monolayer (PBE, `light`, k 9×9×1): the SOC bands of the interface's H(R) agree
with FHI-aims' `band100*.out` (with `calculate_all_eigenstates`) to 1.3e-6 eV; with `wtb.x`, the spin
splitting at K is 0.1460 eV (FHI-aims: 0.1459 eV). See also the recipe `recipes/aims2wtb-patch`.
