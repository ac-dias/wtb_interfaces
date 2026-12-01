# OpenMX — `openmx2wtb.py`

OpenMX 3.9/4.0 writes the binary `.scfout` with `HS.fileout on`: blocks atom $\times$ neighbour of $H$ and $S$ (Hartree), the position integrals `OLPpo`, and the input file appended at the end.

**Peculiarities.**

-   $H_{ij}(\mathbf{R})=\langle i,0|\hat H|j,\mathbf{R}\rangle$ with $\mathbf{R}$ = `atv_ijk[ncn]`. With SOC: $H_{\uparrow\uparrow}$ = Hks0 + i iHks0, $H_{\downarrow\downarrow}$ = Hks1 + i iHks1, $H_{\uparrow\downarrow}$ = Hks2 + i(Hks3 + iHks2), as in OpenMX’s `Band_DFT_NonCol.c`.

-   The file holds $H-\mu S$ with $\mu$ the chemical potential of the run.

-   The basis is read from the appended input (`Definition.of.Atomic.Species`, e.g. `Mo7.0-s2p1d1f1`); orbitals in the order of `Get_Orbitals.c` (atom; $l$; zetas; $m$ in OpenMX’s order). Orbital optimization (`Orbital.Opt`) and g shells are not supported for the basis file and the form factors.

-   SOC needs fully relativistic pseudopotentials (`*_PBE19.vps` of `DFT_DATA19`).

-   `--formfactor` reads the radial functions of the `.pao` files (`DATA.PATH` of the input, else `$OPENMX_DATA`, or `--pao-dir`); needs scipy.

**Validation.** Bands equal to OpenMX’s `.Band` within $\sim10^{-8}$ eV in NP, SP and SOC; names verified on the overlap including f; $F(\mathbf{R};0)$ against OpenMX’s `OLP` within $3\times10^{-5}$.

## Options of `openmx2wtb.py`

--8<-- "openmx2wtb.md"
