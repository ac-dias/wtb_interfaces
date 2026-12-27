# The form factors { #sec-ff }

## What they are

The BSE kernel of WanTiBEXOS is built from pair densities of Bloch states, $\langle c\mathbf{k}|e^{i\mathbf{Q}\cdot\mathbf{r}}|c'\mathbf{k}'\rangle$ with $\mathbf{Q}=\mathbf{k}-\mathbf{k}'+\mathbf{G}$. For the Bloch states of a tight-binding model, $|c\mathbf{k}\rangle=\sum_m c_m(\mathbf{k})|\mathbf{k},m\rangle$, they are *exactly*

$$
  \langle c\mathbf{k}|e^{i\mathbf{Q}\cdot\mathbf{r}}|c'\mathbf{k}'\rangle=\sum_{mn}c_m(\mathbf{k})^*\,c'_n(\mathbf{k}')\sum_{\mathbf{R}}e^{i\mathbf{k}'\cdot\mathbf{R}}\,F_{mn}(\mathbf{R};\mathbf{Q}),
$$

with the **form factors** of the basis,

$$
  F_{mn}(\mathbf{R};\mathbf{Q})=\langle m,\mathbf 0|e^{i\mathbf{Q}\cdot\mathbf{r}}|n,\mathbf{R}\rangle=\int\phi_m(\mathbf{r})^*\,e^{i\mathbf{Q}\cdot\mathbf{r}}\,\phi_n(\mathbf{r}-\mathbf{R})\,d^3r,
$$

$\mathbf{r}$ measured from the origin of the lattice. Without them WanTiBEXOS uses the point-charge form $\sum_m c_m^*c'_m e^{i\mathbf{Q}\cdot\boldsymbol\tau_m}$, to which $F$ reduces for point charges at the centres: $F_{mn}(\mathbf{R};\mathbf{Q})\to\delta_{mn}\delta_{\mathbf{R}0}e^{i\mathbf{Q}\cdot\boldsymbol\tau_m}$. Two limits are used as checks: $F_{mn}(\mathbf{R};0)=S_{mn}(\mathbf{R})$, and $-i\nabla_{\mathbf{Q}}F$ at $\mathbf{Q}=0$ is the position matrix.

The file (`*_ff.bin`, read with `BSE_FF_FILE`) holds two sets of $\mathbf{Q}$:

-   **direct term**: every vector $\mathbf q=(i/N_1,j/N_2,l/N_3)$ of the BSE k mesh (`--mesh NGX NGY NGZ`, which must be the mesh of the BSE run), as its shortest images $\mathbf q-\mathbf{G}$ (all images of equal length when $\mathbf q$ is on the zone boundary, ties within $10^{-4}$, the choice of WanTiBEXOS);

-   **exchange term** (local fields): the reciprocal lattice vectors $\mathbf{G}\ne0$ with $\hbar^2G^2/2m\le$ `--ff-ecut` (eV, default 100).

Only the lattice vectors $\mathbf{R}$ for which some pair of orbitals is closer than the sum of their radii are kept. The size of the file is known before anything is computed; above 1 GB the scripts ask before going on (or stop when they cannot ask), unless `--yes` is given. The values are stored in single precision.

## Only the form factors: `--ff-only` { #sec-ff-only }

The form factors are the only output that depends on the BSE k mesh: $H(\mathbf R)$, $S(\mathbf R)$, `basis_set` and the position matrix are real-space quantities. A file written for a mesh also serves every mesh that divides it. For another (denser) mesh, repeat the command with the new `--mesh` and `--ff-only`: every converter with `--formfactor` accepts it and writes only the `*_ff.bin` (which replaces one of the same name); the other files of the output folder are not touched. The model is still read and converted, into a temporary folder that is deleted at the end; `--rmatrix` is skipped. `lowdin2wtb.py` needs `--formfactor FF_BIN` (the form factors it transforms).

```bash
python3 siesta2wtb-hsx.py RUN.HSX --formfactor --mesh 24 24 1 --ff-only
```

## Periodic images of q: `--ff-img-tol` { #sec-ff-img-tol }

On the border of the Brillouin zone a $\mathbf q$ of the mesh has several images of the same length, and all of them are written. `--ff-img-tol` (default $10^{-3}$, relative difference in $|\mathbf q|^2$) sets when two lengths count as equal. A cell that is only approximately symmetric (after a relaxation) can need it: raise it if `wtb.x` reports that a $\mathbf q$ of the BSE mesh is missing from the file. A larger value only adds vectors to the file. `lowdin2wtb` keeps the vectors of its input file.

## How they are obtained

Real-space grid

: (SIESTA, OpenMX, ABACUS, CP2K, GPAW, YAeHMOP, PAOFLOW, Wannier90, PySCF with `--ff-method grid`). The orbitals are tabulated on a grid aligned with the lattice vectors (spacing `--ff-spacing`), on which $e^{i\mathbf{Q}\cdot\mathbf{r}}$ separates in the crystal coordinates of $\mathbf{r}$ and $\mathbf{Q}$: the integral of each pair of orbital groups is three successive one-dimensional sums. Orbitals that vanish beyond their radius (numerical atomic orbitals, the Slater orbitals cut where $|R(r)|r<10^{-7}$, Gaussians cut at their tails) are integrated over the intersection of their spheres; orbitals with tails (PAOFLOW’s Löwdin orbitals on the supercell of the k mesh, the plotted Wannier functions) over the box around both spheres, so that the tail of each is kept where the other is large (`--ff-tail`, `--ff-radius`). Checked by $F(\mathbf{R};0)$ against $S$: $10^{-5}$ for the default spacings.

Bipolar quadrature with weight $e^{i\mathbf{Q}\cdot\mathbf{r}}$

: (Gaussian, FHI-aims, DFTB+). The quadrature of Sec. [The position matrix](rmatrix.md#sec-rmatrix) with the phase in the integrand. It is needed for all-electron bases (Gaussian’s, and the numeric orbitals of FHI-aims), whose core functions (exponents of thousands of bohr$^{-2}$, width $\sim0.01$ Å) no practical grid resolves (error 0.39 on a grid, $3\times10^{-8}$ with the quadrature).

Analytic Fourier transform

: (PySCF, default; CRYSTAL; Turbomole): the product of two Gaussians is a Gaussian, whose Fourier transform is analytic (`pyscf.gto.ft_ao`): exact and fast.

Not available

: phonopy.
