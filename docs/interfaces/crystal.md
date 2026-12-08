# CRYSTAL — `crystal2wtb.py` and `crystal2wtb-soc.py`

CRYSTAL (Gaussian basis) prints the Fock/Kohn–Sham and overlap matrices of every cell in the output of the properties program (`PRINTOUT` with `FGRED` and `OVERLAP`; `BASISSET` prints the `LOCAL ATOMIC FUNCTIONS BASIS SET` table that gives the basis file).

**Peculiarities.**

-   CRYSTAL prints only the lower triangle $L(\mathbf{R})$ of each cell. The full matrices are $X(\mathbf{R})=L(\mathbf{R})+L(-\mathbf{R})^T-\mathrm{diag}$; cells printed without their partner $-\mathbf{R}$ are discarded with a warning.

-   5 significant digits are printed: bands accurate to $\sim10^{-3}$ eV.

-   SP: $\alpha$ and $\beta$ Fock matrices in blocks (`--type AUTO` detects them).

-   Shell orders S, SP, P and D verified on the overlap of h-BN; F (the documented order of CRYSTAL) verified, with the signs, by the overlap of the basis of the `.d12` on MoS$_2$. G shells (CRYSTAL23, `LAT = 5`): order $m=0,1,-1,2,-2,3,-3,4,-4$ (the rule of D and F), sign $+$, verified the same way with a g shell on Mo (each g AO matches one harmonic with correlation 1.000000); named `l4m<m>` in the basis file (the table of names stops at f). CRYSTAL neglects, by its integral tolerances (`TOLINTEG`), small overlaps such as the one of two diffuse g shells of neighbouring atoms ($3\times10^{-4}$ in the test): it prints 0 there, and the checks of the basis against the printed $S$ skip those elements (their largest exact value is printed apart).

-   CRYSTAL lists the shells only for the first atom of each basis set; the other atoms of that species inherit them.

-   Use the serial `properties`: the parallel `Pproperties` interleaves the printout of the matrices.

**SOC (`crystal2wtb-soc.py`).** CRYSTAL23 has a two-component SCF (`TWOCOMPON`) but never prints the SOC term. `crystal2wtb-soc.py` reads the scalar matrices of a one-component run plus the `.d12` input, whose ECPs carry a spin–orbit part (`INPSOC`), and adds the SOC of the ECPs computed with PySCF (Sec. [CRYSTAL: spin–orbit part of the effective core potentials](../soc.md#sec-soc-crystal)). It runs with a Python that has PySCF and prints the check of the basis (overlap of PySCF’s basis against CRYSTAL’s $S(\mathbf{R})$). The scalar run must be unrestricted (`SPIN`) and without symmetry (`SYMMREMO`) if it is to be compared with CRYSTAL’s own second-variational SOC (`TWOCOMPON SOC 2NDVARIAT`).

**Position matrix and form factors** (`--d12 RUN.d12 --rmatrix`, `--formfactor --mesh …`, in both scripts; `crystal2wtb-soc.py` takes the BSE mesh as `--ff-mesh`, since its `--mesh` is the mesh of the SOC transform). The output prints the exponents and coefficients with 4 digits only, so the basis set is read from the CRYSTAL input (user-defined shells, `ITYB = 0`; library basis sets are not supported), built as a PySCF basis without the ECPs, and matched to CRYSTAL’s AOs: the order inside each shell is that of the basis file, the scale of each AO comes from the diagonal of $S(\mathbf 0)$ and its sign from the off-diagonal elements (the signs of the leading eigenvector of $\sum_{\mathbf{R}}S^{\rm CRYSTAL}\circ S^{\rm PySCF}$), and $S$ of every printed cell is checked. The integrals are analytic: $\mathbf X$ with `int1e_r`, $F$ with `ft_aopair` (as `pyscf2wtb.py`); PySCF is imported only for these options. The properties output prints the lattice with 5 decimals and the atoms with 3 decimals in bohr; `--geometry` takes both with 12 digits from the output of the SCF run (on MoS$_2$ the overlap check goes from $3.6\times10^{-5}$ to $1.0\times10^{-5}$). For `SLAB` and `POLYMER` runs CRYSTAL sets the non-periodic lattice parameters to 500 Å: only the periodic directions enter the lattice vectors and the $\mathbf{G}$ of the form factors.

**Validation.** MoS$_2$: scalar bands within $5\times10^{-4}$ eV; SOC bands against CRYSTAL’s `2NDVARIAT` within $1.8\times10^{-3}$ eV (the 5 printed digits), splitting at K 0.1019 vs 0.1020 eV. Basis of the `.d12` (cc-pVDZ-PP with an f shell on Mo): overlap and $F(\mathbf{R};0)$ equal to CRYSTAL’s printed $S$ within $1.0\times10^{-5}$ (its 5 decimals); $\langle i|\mathbf{r}|i\rangle=\boldsymbol\tau_i$ within $5\times10^{-11}$ Å.

## Options of `crystal2wtb.py`

--8<-- "crystal2wtb.md"

## Options of `crystal2wtb-soc.py`

--8<-- "crystal2wtb-soc.md"
