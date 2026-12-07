# The position matrix { #sec-rmatrix }

## Definition and use

For optical matrix elements and the BSE, WanTiBEXOS needs the matrix of the position operator between basis functions,

$$
  \mathbf X_{ij}(\mathbf{R})=\langle \phi_i,\mathbf 0|\,\mathbf{r}\,|\phi_j,\mathbf{R}\rangle
  =\int\phi_i(\mathbf{r})^*\,\mathbf{r}\,\phi_j(\mathbf{r}-\mathbf{R})\,d^3r ,
$$

in Å, with $\mathbf{r}$ in the absolute frame of the orbital positions of `basis_set-*`. The velocity operator of a tight-binding model has a part from $\nabla_{\mathbf{k}}H(\mathbf{k})$, which $H$, $S$ and the orbital positions give, and a part from the dipoles between orbitals, $\langle \phi_i|\mathbf{r}-\frac12(\boldsymbol\tau_i+\boldsymbol\tau_j)|\phi_j\rangle$ (e.g. s–p on the same atom), which only $\mathbf X$ gives. The file is written in the layout of Wannier90’s `seedname_r.dat` (Sec. [The position matrix `*_r.dat`](outputs.md#sec-out-r)) and read with `BSE_CENTER_FILE`. For a non-orthogonal basis it is the matrix of the basis functions, not of orthonormal Wannier functions; it is spin diagonal.

Two properties are used as checks:

-   $\mathbf{r}$ is not translation invariant: $\mathbf X_{ij}(\mathbf{R})-\mathbf X_{ji}(-\mathbf{R})^*=\mathbf{R}\,S_{ij}(\mathbf{R})$ (the naive $\mathbf X_{ij}(\mathbf{R})=\mathbf X_{ji}(-\mathbf{R})^*$ is wrong);

-   for an orbital of definite parity about its centre, $\langle \phi_i|\mathbf{r}|\phi_i\rangle=\boldsymbol\tau_i$.

Every interface that computes $\mathbf X$ also computes the overlap with the same method and prints its difference from the code’s $S$.

## How each interface obtains it

Bipolar quadrature

: (SIESTA, CP2K, Gaussian, YAeHMOP, GPAW, FHI-aims, DFTB+ with `--rmatrix wfc`). The basis functions are rebuilt from the radial functions of the code (SIESTA: `*.ion.xml`; CP2K and Gaussian: contracted Gaussians from the basis file or the `.fchk`; YAeHMOP: Slater orbitals; GPAW: `bf_j`; FHI-aims: the radial functions of `output basis`; DFTB+: the functions of the Slater–Koster set) times real harmonics. Each atom pair is integrated over the region where both orbitals can be non-zero: for two centres A, B in bipolar coordinates $(r_a,r_b,\varphi)$ about the A–B axis, volume element $r_ar_b/d\;dr_a\,dr_b\,d\varphi$; for one centre in spherical coordinates. The angular integrands are trigonometric polynomials of low degree, integrated exactly by uniform rules; $r_a$, $r_b$ use Gauss–Legendre on pieces split at every orbital cutoff, so each piece is smooth. Typical agreement of the overlap: $10^{-6}$ to $10^{-8}$.

From the code

: (OpenMX, ABACUS). OpenMX stores `OLPpo`, the integrals of $\mathbf{r}$ computed on its real-space grid with $\mathbf{r}$ measured from the atom of the bra, so $\mathbf X=\mathrm{OLPpo}+\boldsymbol\tau_A\,S$ (bohr $\to$ Å); the residual of the translation check is $2$–$7\times10^{-5}$ Å (grid precision, `scf.energycutoff`). ABACUS writes `data-rR-sparse.csr` (`out_mat_r 1`), converted to Å with the sign of the odd-$m$ orbitals.

Analytic

: (PySCF, CRYSTAL, Turbomole): the integrals `int1e_r` of the Gaussian basis between the cell and the cell shifted by $\mathbf{R}$ (CRYSTAL: the basis of the `.d12` built with PySCF; Turbomole: the basis of `control`).

Wannier90

: `seedname_r.dat` written by Wannier90 itself (`write_rmn`).

Orbital centres

: (PAOFLOW): the centres of the orbitals on the diagonal of $\mathbf{R}=0$ (the Löwdin orbitals are orthonormal; no inter-orbital dipoles).

Mulliken approximation

: (DFTB+ `--rmatrix mulliken`): $\mathbf X_{ij}(\mathbf{R})\approx\frac12(\boldsymbol\tau_i
      +\boldsymbol\tau_j+\mathbf{R})\,S_{ij}(\mathbf{R})$, with no extra file but without the on-site dipoles.

Not available

: phonopy.
