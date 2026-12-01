# CP2K — `cp2k2wtb.py`

CP2K (Quickstep, Gaussian basis) writes the Kohn–Sham and overlap matrices of every periodic image as CSR files with `&KS_CSR_WRITE` and `&S_CSR_WRITE` with `REAL_SPACE T`, *only in k-point runs* (without `&KPOINTS` the matrix is summed over the images). The interface reads the log (cell, atoms, the basis of each species from `BASIS SET INFORMATION`, the table `KS CSR write| N periodic images`) and the CSR files next to it.

**Peculiarities.**

-   The images refer to the positions wrapped into $[-\frac12,\frac12)$ (CP2K’s `pbc`): the block $(a,b)$ of image $\mathbf{R}$ is moved to $\mathbf{R}+\mathbf n_a-\mathbf n_b$. The bands do not detect this (for real $H$, $\mathbf{R}\leftrightarrow-\mathbf{R}$ gives $H(\mathbf{k})^*$), the overlap check does.

-   Orbitals: atom, set, shell, $m=-l..l$ (CP2K’s `sgf_symbol`, already the sisl order).

-   Writing the CSR files is slow with many images (thousands of files): keep the vacuum moderate.

-   **No SOC**: CP2K has SOC only after the SCF (band structure, GW, TDDFPT) and writes only the eigenvalues, never the Hamiltonian.

-   `--rmatrix` and `--formfactor` use the basis file of the run (`BASIS_SET_FILE_NAME`, next to the log or in `$CP2K_DATA_DIR`) in full precision. The diffuse MOLOPT functions have tails up to $\sim10$ Å: the form factors take minutes.

**Validation.** MoS$_2$ (DZVP-MOLOPT-SR with f): bands against CP2K’s `&BAND_STRUCTURE` within $2.4\times10^{-5}$ eV; $S$ of the quadrature against CP2K’s within $10^{-8}$; $F(\mathbf{R};0)$ against $S$ $1.3\times10^{-5}$.

## Options of `cp2k2wtb.py`

--8<-- "cp2k2wtb.md"
