# ABACUS — `abacus2wtb.py`

ABACUS 3.x in LCAO mode writes sparse CSR matrices: `out_mat_hs2 1 12` gives `data-HR-sparse_SPIN*.csr` and `data-SR-sparse_SPIN*.csr` (Ry, 12 digits), `out_mat_r 1` gives `data-rR-sparse.csr` (bohr). The interface reads them from the folder of the run, together with `STRU` (exact cell and positions), `INPUT` and the `.orb` files (shells).

**Peculiarities.**

-   The images refer to the positions of `STRU` (no wrapping).

-   Harmonics $(-1)^m$ times the usual ones: the odd-$m$ orbitals change sign in $H$, $S$, $\mathbf{r}$ and the form factors (Sec. [Real spherical harmonics and orbital names](../conventions.md#sec-lm)).

-   SOC (`nspin 4`, `lspinorb 1`): ABACUS interleaves the spin of each orbital (spin is the innermost index); the interface reorders into spin blocks. The `data-rR` of a spinor run has dimension $2n$; its $\uparrow\uparrow$ block is used.

-   SOC needs fully relativistic pseudopotentials and orbitals made for them.

**Validation.** GaAs NP (with an As at $\frac34$), Fe bcc SP (with f), GaAs SOC: bands against `istate.info` within $8\times10^{-5}$ eV, names 1.000000, translation relation of $\mathbf{r}$ within $10^{-7}$ Å, $F(\mathbf{R};0)$ against $S$ within $2.4\times10^{-5}$.

## Options of `abacus2wtb.py`

--8<-- "abacus2wtb.md"
