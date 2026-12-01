# DFTB+ — `dftb2wtb.py`

DFTB+ writes the real-space Hamiltonian and overlap with `WriteRealHS = Yes`: `hamreal1.dat` (`hamreal2.dat` for the second spin) and `overreal.dat`, in atomic units; the lattice vectors are given in a small text file (`--lat`) and the geometry in the `.gen` file.

**Peculiarities.**

-   DFTB+ writes each pair of atoms once (half neighbour list): the interface completes $X_{ba}(-\mathbf{R})=X_{ab}(\mathbf{R})^T$.

-   The cells of DFTB+ refer to the atoms folded into the cell: the block $(a,b)$ of $\mathbf{R}$ is moved to $\mathbf{R}+\mathbf n_a-\mathbf n_b$ using the geometry.

-   Output in eV (the files of DFTB+ are in Hartree).

-   The $H$ written by `WriteRealHS` is the one of the *first* SCC iteration (input charges). For the converged $H$, rerun with `ReadInitialCharges = Yes` from the converged charges.

-   Basis: minimal, one shell per $l$ in increasing $l$ (`NORB` 1/4/9/16 in the header of `hamreal1.dat`); $m=-l..l$ in the sisl order; verified on the Ti–S overlap of TiS$_2$.

**SOC (`--soc dftb_in.hsd`).** DFTB+ refuses to write the real-space $H$ of a SOC run, but its SOC is on-site: the interface adds it to the scalar $H(\mathbf{R})$ (Sec. [DFTB+: on-site $\xi\,\mathbf L\cdot\mathbf S$](../soc.md#sec-soc-dftb)).

**Position matrix and form factors.** The `.skf` files do not contain the basis functions. `--rmatrix mulliken` gives the approximation $X_{ij}(\mathbf{R})=\frac12(\boldsymbol\tau_i+\boldsymbol\tau_j+\mathbf{R})
S_{ij}(\mathbf{R})$, which misses the on-site dipoles. `--rmatrix wfc` and `--formfactor` are exact with the basis functions of the set (`--wfc`: the radial grids of sktwocnt, or a waveplot `wfc.<set>.hsd`); their overlap is checked against DFTB+’s $S(\mathbf{R})$.

**Validation.** MoS$_2$ with SOC, non-SCC: bands equal to DFTB+’s `band.out` within $5\times10^{-4}$ eV (the 3 digits printed) for `Dual = Yes` and `No`; SCC: 0.011 eV from DFTB+’s self-consistent SOC (splitting at K 0.131 vs 0.130 eV).

## Options of `dftb2wtb.py`

--8<-- "dftb2wtb.md"
