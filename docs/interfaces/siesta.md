# SIESTA — `siesta2wtb.py`

SIESTA (numerical atomic orbitals) saves $H(\mathbf{R})$ and $S(\mathbf{R})$ of every cell in the `.HSX` file (`SaveHS true`). `siesta2wtb.py` reads it with **sisl** from the `.fdf` of the run.

**Peculiarities.**

-   All spin types: unpolarized (`NP`), polarized (`SP`), non-collinear and spin–orbit (`SOC`), read from the run.

-   The model is written by default in the binary layout `WTBTB001` (`tb-<type>.bin`, read with `PARAMS_FORMAT= "binary"`); `--format text` writes `tb-<type>.dat`. The binary file holds only the non-zero elements, in single precision (the precision of the HSX itself).

-   The geometry of the HSX has no radial functions; the interface takes the atoms of the `.fdf`, with the basis of the `*.ion.xml` files written by SIESTA next to the run. These files are required by `--rmatrix` and `--formfactor`.

-   The output files go to the current folder; the names use lowercase `sp`/`soc`.

-   The script also writes `system-info-<type>.txt` (what sisl read).

**Validation.** Sn$_3$O$_4$: binary model; overlap of the quadrature against SIESTA’s $S$; $F(\mathbf{R};0)$ against $S$.

## Options of `siesta2wtb.py`

--8<-- "siesta2wtb.md"
