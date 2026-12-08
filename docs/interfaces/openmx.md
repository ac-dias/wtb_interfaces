# OpenMX — `openmx2wtb.py`

OpenMX 3.9/4.0 writes the binary `.scfout` with `HS.fileout on`: blocks atom $\times$ neighbour of $H$ and $S$ (Hartree), the position integrals `OLPpo`, and the input file appended at the end.

**Peculiarities.**

-   $H_{ij}(\mathbf{R})=\langle i,0|\hat H|j,\mathbf{R}\rangle$ with $\mathbf{R}$ = `atv_ijk[ncn]`. With SOC: $H_{\uparrow\uparrow}$ = Hks0 + i iHks0, $H_{\downarrow\downarrow}$ = Hks1 + i iHks1, $H_{\uparrow\downarrow}$ = Hks2 + i(Hks3 + iHks2), as in OpenMX’s `Band_DFT_NonCol.c`.

-   The file holds $H-\mu S$ with $\mu$ the chemical potential of the run.

-   The basis is read from the appended input (`Definition.of.Atomic.Species`, e.g. `Mo7.0-s2p1d1f1`); orbitals in the order of `Get_Orbitals.c` (atom; $l$; zetas; $m$ in OpenMX’s order). g shells are not supported for the basis file and the form factors.

-   Orbital optimization (`orbitalOpt.Method`, bases such as `Mo7.0-s3>2p2>1`, primitive>contracted): $H$ and $S$ are in the contracted orbitals $\phi_k=\sum_p C_{kp}\chi_p$ (same $l$ and $m$), named by the contracted counts. OpenMX deletes the files with $C$ at the end of the run and keeps only the coefficients $C'$ of an orthonormalized combination of the same orbitals (Gauss–Jordan and Gram–Schmidt per atom and $l$, `out_OrbOpt`): `<System.Name>.oopt` (5 digits) and, with `CntOrb.fileout on`, the `<Species>_<atom>.pao` files (15 digits; they do not carry `System.Name`, so they are used only when they agree with the `.oopt`). For `--formfactor` the interface builds the $C'$ orbitals and fits $C=TC'$ ($T$ per atom and $l$, the same for every $m$) to OpenMX’s overlap, $S(\mathbf{R})=T\,S'(\mathbf{R})\,T^{T}$: the on-site block gives $T=S_{\rm on}^{1/2}QM^{-1/2}$ up to an orthogonal $Q$, fixed by the overlaps with the neighbours (alternating orthogonal Procrustes); then $F\to TFT^{T}$. The residual is printed.

-   SOC needs fully relativistic pseudopotentials (`*_PBE19.vps` of `DFT_DATA19`).

-   `--formfactor` reads the radial functions of the `.pao` files (`DATA.PATH` of the input, else `$OPENMX_DATA`, or `--pao-dir`); needs scipy.

**Validation.** Bands equal to OpenMX’s `.Band` within $\sim10^{-8}$ eV in NP, SP and SOC; names verified on the overlap including f; $F(\mathbf{R};0)$ against OpenMX’s `OLP` within $3\times10^{-5}$. Orbital optimization (MoS$_2$, Mo `s3>2p2>1d3>2f1>1`, S `s3>2p3>2d2>1`, methods `Species` and `Atoms`, NP and SP): fit residual $3.8\times10^{-5}$ (the accuracy of OpenMX’s $S$); against a rerun with the optimized `.pao` as primitive basis, $H=TH'T^{T}$ within $7\times10^{-5}$ eV ($H$ is not used in the fit) and $F=TF'T^{T}$ within $1.5\times10^{-5}$.

## Options of `openmx2wtb.py`

--8<-- "openmx2wtb.md"
