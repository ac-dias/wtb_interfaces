# Spin–orbit coupling computed by the tools { #sec-soc }

Most interfaces read the SOC Hamiltonian that the code itself built (SIESTA, OpenMX, ABACUS, PySCF, Wannier90, YAeHMOP, and Turbomole, whose self-consistent two-component Hamiltonian is rebuilt from the spinor orbitals). For three codes the SOC term is computed or assembled by the interface, and for FHI-aims it is exported by a patch. In all cases the result is a spinor model

$$
  H^{SOC}(\mathbf{R})=\begin{pmatrix} H^{\uparrow\uparrow}(\mathbf{R}) & H^{\uparrow\downarrow}(\mathbf{R})\\
  H^{\downarrow\uparrow}(\mathbf{R}) & H^{\downarrow\downarrow}(\mathbf{R})\end{pmatrix},\qquad
  S^{SOC}(\mathbf{R})=\begin{pmatrix} S(\mathbf{R}) & 0\\ 0 & S(\mathbf{R})\end{pmatrix},
$$

written as type `SOC` (spin-up block first). Unless stated, the SOC is added to a scalar Hamiltonian converged without it: it is a *post-SCF* (second-variational) treatment, in which the density does not feel the SOC. The interfaces apply it in the full basis (not only on a set of computed states).

## DFTB+: on-site $\xi\,\mathbf L\cdot\mathbf S$ { #sec-soc-dftb }

DFTB+ does not write the real-space $H$ of a SOC run (`WriteRealHS` aborts for four-component $H$), but its SOC is purely on-site. `--soc dftb_in.hsd` reads the `SpinOrbit` block (the constants $\xi_{l}$ of each shell of each species, Hartree unless `[eV]`; `Dual`, default Yes) and rebuilds the term of DFTB+’s `addOnsiteSpinOrbitHam`:

$$
  V=\sum_{\text{shells}}\frac{\xi_l}{2}
  \begin{pmatrix} L_z & L_- \\ L_+ & -L_z\end{pmatrix},
$$

with $\mathbf L$ in the real harmonics of DFTB+ (a copy of its `getLOperators`), block diagonal in the shells of each atom. With `Dual = Yes` (the Mulliken-like dual form of DFTB+) the term enters through the overlap,

$$
  H^{SOC}(\mathbf{R})=H(\mathbf{R})\otimes\mathbb 1_2+\tfrac12\big[V\,S(\mathbf{R})+S(\mathbf{R})\,V\big],
$$

and with `Dual = No` only the on-site block ($\mathbf{R}=0$, same atom) receives $V$. The scalar run is given with `--spin np` and the geometry with `--geo`. Differences from DFTB+’s own SOC run come only from self-consistency (its SOC SCC run includes the SOC in the charges): 0.011 eV in MoS$_2$.

## CRYSTAL: spin–orbit part of the effective core potentials { #sec-soc-crystal }

With relativistic ECPs (e.g. Stuttgart ECP28MDF for Mo) the spin–orbit coupling of the valence electrons is represented by the spin–orbit part of the ECP,

$$
  W_{SOC}=\sum_A\sum_{l}U^{SOC}_{lA}(r_A)\,P_{lA}\,(\mathbf L\cdot\mathbf S)\,P_{lA},\qquad
  U^{SOC}_{l}(r)=\sum_k C^{SOC}_{kl}\,r^{n_k}e^{-\alpha_k r^2},
$$

$P_{lA}$ the projector on angular momentum $l$ about atom $A$. CRYSTAL reads these coefficients (`INPSOC`, INTERNAL or STUTTGART convention) but never prints the resulting matrix. `crystal2wtb-soc.py`:

1.  rebuilds the basis and the ECPs of the `.d12` in PySCF and matches the basis to CRYSTAL’s (order of the shell components and normalization), checking $\max|S_\mathrm{PySCF}(\mathbf{R})-S_\mathrm{CRYSTAL}(\mathbf{R})|$ ($\sim4\times10^{-5}$, the printed digits);

2.  computes the SOC integrals of the ECPs with libcint (`ECPso`, the integrals PySCF’s GHF uses) on a k mesh with lattice sums of the ECP centres, $H_{SOC}(\mathbf{k})=\sum_c\frac{\sigma_c}{2}\,(-i\,\mathrm{ECPso}_c(\mathbf{k}))$;

3.  Fourier transforms to $\mathbf{R}$ (shortest image per atom pair; `--mesh`, default 12$\times$<!-- -->12$\times$<!-- -->1 for slabs and 8$\times$<!-- -->8$\times$<!-- -->8 otherwise) and adds it to the scalar Fock matrices ($H_\alpha\to\uparrow\uparrow$, $H_\beta\to\downarrow\downarrow$).

This is the analogue of CRYSTAL’s second-variational `2NDVARIAT`, not of the self-consistent two-component SCF. Validated against `2NDVARIAT` within the 5 printed digits.

## GPAW: PAW-sphere spin–orbit on the LCAO basis { #sec-soc-gpaw }

GPAW adds SOC after the SCF: inside the PAW sphere of each atom $a$ it builds, from the radial derivative of the potential and the partial waves, the matrices $H^a_{ii'}$ of $\boldsymbol\sigma\cdot\mathbf L$-type terms (`gpaw.spinorbit.soc`, `dVL_vii`), and applies them to its states through the PAW projections. `gpaw2wtb.py --soc` applies the same operator to the LCAO basis functions $\Phi_M$, through their projections $P^a_{Mi}(\mathbf{k})=\langle\tilde p^a_i|\Phi_M(\mathbf{k})\rangle$:

$$
  H_{SOC}(\mathbf{k})_{Ms,Ns'}=\sum_a\sum_{ii'}P^a_{Mi}(\mathbf{k})^*\,\big[H^a_{ss'}\big]_{ii'}\,P^a_{Ni'}(\mathbf{k}),\qquad
  H^a=\begin{pmatrix} V^a_z & V^a_x-iV^a_y\\ V^a_x+iV^a_y & -V^a_z\end{pmatrix},
$$

adds it to the scalar $H(\mathbf{k})$ and Fourier transforms both. For the time-reversed points of the mesh it uses $P(-\mathbf{k})=P(\mathbf{k})^*$ with the *same* $H^a$ (for spinors, time reversal is not complex conjugation of $H$). All projections must be in one process (serial run, or `export` in the script). Validated: eigenvalues on the mesh equal to GPAW’s `soc_eigenstates` within $4.2\times10^{-5}$ eV.

## FHI-aims: the patch `output realspace_hs_soc` (what it changes and how to apply it) { #sec-soc-aims }

FHI-aims computes the SOC matrix in real space (`integrate_soc_matrix.f90`): three real antisymmetric components $\Pi_c(\mathbf{R})$ of $\mathbf p\times\nabla V\times\mathbf p$ with the ZORA prefactors, in the packed format of its Hamiltonian, but uses it only internally. The patch writes it with $H$ and $S$; the format of `realspace-hs-soc.out` (Hartree, bohr) is

```text
# header line
n_basis n_spin n_cells n_entries
lattice vectors (3 lines, bohr)
n_cells lines:    i_cell  R1 R2 R3
n_entries lines:  i_cell  i  j  S  H(spin 1) [H(spin 2)]  Pi_x  Pi_y  Pi_z     (i <= j)
```

The interface completes $X_{ji}(-\mathbf{R})=X_{ij}(\mathbf{R})$ for $H$, $S$ and $\Pi_{ji}(-\mathbf{R})=-\Pi_{ij}(\mathbf{R})$ and builds, as FHI-aims’ `construct_soc_hamiltonian.f90`,

$$
  V_c(\mathbf{R})=-i\,\Pi_c(\mathbf{R}),\quad
  H^{\uparrow\uparrow}=H+V_z,\ H^{\downarrow\downarrow}=H-V_z,\
  H^{\uparrow\downarrow}=V_x-iV_y,\ H^{\downarrow\uparrow}=V_x+iV_y .
$$


#### Why a patch is needed.

FHI-aims as distributed has no way to give this information: the SOC matrix `soc_matrix` is used only in the second-variational step and never written, and the existing `output h_s_matrices`, for periodic systems, writes $H$ and $S$ *summed at* $\Gamma$ (all cell phases set to 1 in `output_real_matrices_aij`), not cell by cell. Without the patch only the $H(\mathbf{k})$ route of `aims2wtb.py` is possible, and it has no SOC.

#### What the patch changes.

The patch file, `patches/fhi-aims/``fhi-aims-261002-``realspace-hs-soc.patch`, is made against FHI-aims **261002** and touches five files:


| file | change |
|:---|:---|
| `src/soc/output_realspace_hs_soc.f90` | new routine that writes `realspace-hs-soc.out` |
| `src/soc/CMakeLists.txt` | adds the new routine to the build |
| `src/runtime_choices.f90` | new flag `out_realspace_hs_soc` |
| `src/read_control.f90` | reads `output realspace_hs_soc` from `control.in` (default: off) |
| `src/soc/calculate_second_variational_soc.f90` | calls the new routine right after `integrate_soc_matrix` |


**Nothing changes in the calculation**: the patched binary gives the same results as the original one and only writes one extra file when the keyword is present. The routine reads the matrices FHI-aims already has (the packed `PM_index` arrays `index_hamiltonian`, `column_index_hamiltonian`, `cell_index`) and writes the upper triangle $i\le j$ of every cell.

#### How to apply and compile.

```bash
cp -r fhi-aims.261002 fhi-aims.261002-fork    # optional: keep the original source
cd fhi-aims.261002-fork
P=/path/to/wtb_interfaces/patches/fhi-aims
P=$P/fhi-aims-261002-realspace-hs-soc.patch
patch -p1 --dry-run < $P                      # check first
patch -p1 < $P
mkdir build && cd build
cmake -C ../initial_cache.cmake ..            # as in your regular build
make -j 16
```

Use the same compilers, libraries (MPI, BLAS/LAPACK, ScaLAPACK, …) and `initial_cache.cmake` options as the regular FHI-aims build, so that the patched binary differs only by the new output. If the machine has no `cmake`, a recent one can be installed with `pip install cmake`; CMake 4.x needs `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` (or the environment variable of the same name) for the FHI-aims build files. Keep the patched executable apart from the regular one (its own name or folder): only it understands `output realspace_hs_soc`. For another FHI-aims version, apply with `--dry-run` first; rejected hunks must be merged by hand (the changes are small and local).

#### How to use.

In `control.in` (the matrix is computed in the SOC routine, so SOC must be on):

```text
relativistic            atomic_zora scalar
include_spin_orbit      non_self_consistent
calculate_all_eigenstates          # only to compare with FHI-aims' own SOC bands
output                  realspace_hs_soc
output                  basis           # only for --rmatrix/--formfactor: the radial functions
output                  h_s_matrices    # only for --rmatrix/--formfactor: basis-indices.out
```

then

```bash
python3 aims2wtb.py --realspace realspace-hs-soc.out --directory .   # aims-SOC.dat, basis_set-SOC
python3 aims2wtb.py --realspace --no-soc --directory .               # aims-NP.dat (or SP), no SOC
python3 aims2wtb.py --realspace --rmatrix --formfactor --mesh 12 12 1   # + aims-SOC_r.dat, _ff.bin
```

Restrictions: periodic systems only, and without `use_local_index` (the same condition as `output h_s_matrices`); otherwise the routine prints a warning and writes nothing. The full description is in `patches/fhi-aims/PATCH_README.md`; the recipe `recipes/aims2wtb-patch` uses it.
