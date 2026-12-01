# phonopy — `phonopy2wtb.py`

`phonopy2wtb.py` writes the dynamical matrix of phonopy as an orthogonal “Hamiltonian”, so that WanTiBEXOS treats the phonons as a tight-binding model whose eigenvalues are $\omega^2$:

$$
  D_{(i\alpha),(j\beta)}(\mathbf{R})=\frac{\Phi_{\alpha\beta}(i\,\mathbf 0;\,j\,\mathbf{R})}{\sqrt{M_iM_j}},\qquad
  D(\mathbf q)=\sum_{\mathbf{R}}e^{i\mathbf q\cdot\mathbf{R}}D(\mathbf{R}),
$$

with a basis of $3N_\mathrm{atoms}$ elements (atom $\times$ Cartesian direction). It reads only a structure file (`phonopy.yaml` or `phonopy_disp.yaml`) and `FORCE_CONSTANTS` (`--fc`) or `FORCE_SETS` (`--fs`).

**Peculiarities.**

-   Images of the supercell at the same distance (phonopy’s minimum-image multiplicity) are written as separate $\mathbf{R}$ with weight $1/\text{multiplicity}$, which reproduces phonopy’s $D(\mathbf q)$ exactly.

-   $D(-\mathbf{R})=D(\mathbf{R})^T$ is imposed by averaging (`--no-hermitize` to switch it off).

-   The non-analytical (LO–TO) correction is not included.

-   In WanTiBEXOS set `NOCPF= 3` (the Fermi level is 0 and $\omega^2\ge0$, so it cannot count the “occupied” bands); its band output is $\omega^2$ minus the maximum of branch `NOCPF`.

-   No basis-set file in the $(l,m)$ format: `basis_phonon.dat` lists species, mass, position and Cartesian component.

**Validation.** MoS$_2$ (4$\times$<!-- -->4$\times$<!-- -->1): WanTiBEXOS reproduces phonopy within $10^{-4}$ THz$^2$ ($1.6\times10^{-3}$ THz in $\omega$).

## Options of `phonopy2wtb.py`

--8<-- "phonopy2wtb.md"
