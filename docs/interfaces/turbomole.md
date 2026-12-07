# Turbomole (riper) — `turbomole2wtb.py`

Turbomole’s periodic Kohn–Sham module `riper` (Gaussian basis, 1D, 2D and 3D periodicity, k points) prints neither the Kohn–Sham nor the overlap matrix. It keeps, however, the converged orbitals of **all** bands of every k point: `RIPER.BANDS` (closed shells, or both spins of a `$uhf` run) and `2C.RIPER.BANDS` (two-component run). The interface rebuilds the overlap from the basis set written in `control` and inverts the eigenvalue problem:

$$
  S(\mathbf{k})=\sum_{\mathbf R}e^{i\mathbf{k}\cdot\mathbf{R}}S(\mathbf R),\qquad
  C(\mathbf{k})^\dagger S(\mathbf{k})\,C(\mathbf{k})=1,\qquad
  H(\mathbf{k})=S(\mathbf{k})\,C(\mathbf{k})\,\varepsilon(\mathbf{k})\,C(\mathbf{k})^\dagger S(\mathbf{k}),
$$

exact because $C$ is square (all bands). $H(\mathbf{R})=\frac1N\sum_{\mathbf k}e^{-i\mathbf{k}\cdot\mathbf{R}}H(\mathbf{k})$ on the k mesh, with $\mathbf R$ the shortest image of each atom pair in the supercell of the mesh; $S(\mathbf R)$ is computed exactly in real space (PySCF). Usage: `python turbomole2wtb.py RUNDIR` (the folder of the run: `control`, `coord`, the band files, `riper_bands.txt`, `riper.out`).

**What is required.** On the command line only `RUNDIR` is required (all the options below are optional). The riper run must have:

| keyword / file | why |
|---|---|
| `$periodic 1\|2\|3` | periodic run (molecular runs are refused) |
| `$cell` or `$lattice` | the lattice (bohr, or `angs`) |
| `$kpoints` / `nkpoints N1 [N2 [N3]]` | a uniform mesh, dense enough for the range of the basis (custom k-point lists are not supported) |
| `$basis` | written in `control` or in the file of `$basis file=` (as `define` writes it), without `->` references; shells up to f |
| `$closed shells` | NP model |
| `$uhf` + `$alpha shells`/`$beta shells` | SP model |
| `$riper lghf on` + `$soghf` | SOC model (two-component run; `$uhf` occupations and an ECP with a spin–orbit part, `lsomax` in `$ecp`, for the SOC of the heavy atoms) |
| converged SCF | the converter uses the orbitals and energies of the last diagonalization |
| `control`, `coord` | geometry, lattice, k mesh, basis |
| `RIPER.BANDS`, `RIPER.BANDS.ENERGIES`, `riper_bands.txt` | orbitals, energies, k points (NP, SP) |
| `2C.RIPER.BANDS`, `2C.RIPER.BANDS.ENERGIES`, `2c_riper_bands.txt` | the same, two-component (SOC) |
| `riper.out` | the Fermi level (energy zero), unless `--efermi` is given |

Optional: `kptlines` in `$kpoints` makes riper write its bands along a path (`bands.xyz`, `bands2c.xyz`), the reference to compare with the WanTiBEXOS bands (2D: two components per point).

**Peculiarities.**

-   **The orthonormality check fixes the conventions.** $\max|C^\dagger SC-1|$ is printed (typically $10^{-6}$; a wrong convention gives $\sim1$, an ill-conditioned overlap up to $10^{-5}$–$10^{-4}$); it is what found the conventions below, which are not documented: Bloch sums $e^{+i\mathbf{k}\cdot\mathbf{T}}$ over the atoms at the positions of `coord`; functions atom by atom, shells in the order of the basis set; real spherical functions p: $x,y,z$; d: $z^2, xz, yz, xy, x^2-y^2$; f: $z^3, xz^2, yz^2, xyz, z(x^2-y^2), x(x^2-3y^2)$ and $-y(3x^2-y^2)$ (the last with the opposite sign: the interface changes the sign of that function in $H$, $S$, $\mathbf r$ and $F$, so the names of the `basis_set` are exact).

-   **Band files** (Fortran unformatted): record 1 holds $n_k$, $n_\mathrm{bf}$, $n_\mathrm{bf}n_\mathrm{bands}$ and the number of spins; then, per k point, the real and the imaginary part of $C$ ($n_\mathrm{bf}\times n_\mathrm{bands}\times n_\mathrm{spin}$, in the two-component file $n_\mathrm{bands}=2n_\mathrm{bf}$ and the spin is the last index, spin up first). The energies (Hartree) are in `*.ENERGIES` ($n_\mathrm{bands}\times n_k\times n_\mathrm{spin}$), the k points in `riper_bands.txt`.

-   **k mesh.** `riper` uses a Monkhorst–Pack mesh shifted by half a step for even $N$ (not $\Gamma$-centred, unlike what the manual says) and writes only the k points distinct under time reversal in NP/SP ($H(-\mathbf k)=H(\mathbf k)^*$), all of them in the two-component run; it adds $\Gamma$ for even meshes. On a shifted mesh $h(\mathbf R+N\mathbf a)=-h(\mathbf R)$, so $H(\mathbf R)$ is evaluated at the chosen image itself. The mesh must cover the range of the basis: the interface compares its eigenvalues with riper’s at $\Gamma$ (off the mesh) and warns above $10^{-2}$ eV.

-   **SOC** comes from riper’s self-consistent two-component SCF (`$riper lghf on`, `$soghf`) with a spin-orbit ECP (e.g. `ecp-28-dhf` for Mo, `lsomax` in `$ecp`): the interface reads it as it is (no post-SCF term).

-   **Lattice.** `$cell` or `$lattice` (bohr or `angs`); riper puts **a** along $x$ and **b** in the $xy$ plane. The non-periodic directions get a vacuum vector (extent of the atoms + 20 Å) in the files.

-   **Energy zero:** the Fermi level of `riper.out` (midgap for insulators), or `--efermi`.

-   **Needs PySCF** (the overlap is the starting point). The basis must be written in `control` (or in the file of `$basis file=`), without `->` references; shells up to f. Position matrix and form factors are analytic (PySCF, as for CRYSTAL).

**Validation** (Turbomole 7.8.1, PBE, pob-TZVP-rev2): MoS$_2$ NP and SOC (6×6), h-BN (12×12), a ferromagnetic Li chain (SP, 1D) and diamond (3D). $C^\dagger SC=1$ within $10^{-6}$; eigenvalues of the model equal to riper’s at $\Gamma$, off the mesh, within $10^{-6}$ (MoS$_2$) to $3\times10^{-4}$ eV (Li chain); WanTiBEXOS bands along a path equal to riper’s `bands.xyz`/`bands2c.xyz` within $8\times10^{-5}$ eV (h-BN, 12×12) to $3\times10^{-3}$ eV (MoS$_2$, 6×6: the Fourier interpolation of the coarse mesh).

## Options of `turbomole2wtb.py`

--8<-- "turbomole2wtb.md"
