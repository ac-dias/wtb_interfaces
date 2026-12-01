# GPAW (LCAO) — `gpaw2wtb.py`

In LCAO mode GPAW gives $H(\mathbf{k})$ (eV) and $S(\mathbf{k})$ in its atomic basis on the k points of the run. The interface reads a `.gpw` file (`gpaw-python gpaw2wtb.py run.gpw`) or is called in the script (`gpaw2wtb.export(calc, ...)`) and Fourier transforms them.

**Peculiarities.**

-   Run with `symmetry={"point_group": False}`: only time reversal is used, and the mesh is completed with $H(-\mathbf{k})=H(\mathbf{k})^*$. Use a $\Gamma$-centred mesh large enough for the range of the basis (the aliasing is printed).

-   Orbitals: atom; basis functions in the order of the basis file (dzp: s, p, s$'$, p$'$, d); $m=-l..l$ in the sisl convention.

-   GPAW’s overlap includes the PAW correction, $S=S_0+P^\dagger\Delta O P$. The position matrix and form factors are those of the pseudo basis functions (quadrature/grid of the radial functions `setup.basis.bf_j`), checked against $S_0$; `--paw-correction` adds the PAW correction to the position matrix.

-   SOC (`--soc`, spin-unpolarized runs): the PAW-sphere SOC of GPAW on the LCAO basis (Sec. [GPAW: PAW-sphere spin–orbit on the LCAO basis](../soc.md#sec-soc-gpaw)). It needs the projections of all k points in one process: run serially, or call `export` in the script.

**Validation.** Si (dzp): bands off the mesh equal to GPAW’s within $4\times10^{-13}$ eV. MoS$_2$ with SOC: eigenvalues on the mesh equal to GPAW’s `soc_eigenstates` within $4.2\times10^{-5}$ eV.

## Options of `gpaw2wtb.py`

--8<-- "gpaw2wtb.md"
