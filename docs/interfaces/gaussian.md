# Gaussian 16 (PBC) — `gaussian2wtb.py`

Gaussian’s periodic DFT keeps the Fock matrix of every cell in the checkpoint file. The interface reads

-   the formatted checkpoint (`formchk RUN.chk RUN.fchk`): Fock matrix of every cell in full precision (`Alpha/Beta Fock matrix`, one lower triangle per cell), the cell list (`Integer PBC data`) and the basis;

-   the log made with `iop(3/33=4)`, which prints `*** Overlap ***` of every cell and the table `PBC matrix indices` (6 significant digits).

**Peculiarities.**

-   Full matrices: $H(\mathbf{R})$ = triangle($\mathbf{R}$) + triangle($-\mathbf{R}$)$^T$ $-$ diag.

-   `--overlap quadrature` rebuilds $S(\mathbf{R})$ exactly from the basis of the `.fchk` (bipolar quadrature; checked against the log), which removes the error of the 6 printed digits; it needs spherical functions (`5D 7F`).

-   The orbital names come from the shell types of the `.fchk` (`pop=full` does not print them in PBC); Gaussian’s order d0 d+1 d-1 d+2 d-2 and p x y z is converted.

-   Gaussian does not give the Fermi level of a mesh: the interface fills a k mesh (`--fermi-mesh`) with the electrons of the run; for 1D/2D systems it adds `--vacuum` to the extent of the atoms to build the WanTiBEXOS cell.

-   The log is large (every cell’s overlap). **No SOC**: Gaussian has no SOC in periodic DFT.

-   Form factors by bipolar quadrature, not on a grid: all-electron core functions are too compact for a grid (Sec. [The form factors](../formfactors.md#sec-ff)).

**Validation.** h-BN (NP) and an H chain (SP): $\Gamma$ eigenvalues equal to the orbital energies of the `.fchk` within $3\times10^{-4}$ eV with the overlap of the log and $1.2\times10^{-6}$ eV with `--overlap quadrature`.

## Options of `gaussian2wtb.py`

--8<-- "gaussian2wtb.md"
