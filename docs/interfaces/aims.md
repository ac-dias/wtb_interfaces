# FHI-aims — `aims2wtb.py`

FHI-aims (numeric atom-centred orbitals) has two routes, selected by the mode option.

**Without the patch (`--kpoints`, `--wtb`; NP and SP).** FHI-aims as distributed writes the Hamiltonian and the overlap only in reciprocal space, and only at the k points you ask for. The interface

1.  writes a Monkhorst–Pack mesh as `output band` lines for `control.in` (`--kpoints --nk N1 N2 N3 [--shift]`, file `k-points_for_FHI.dat`); even $N_i$ are raised to $N_i+1$ (the transform needs an odd mesh);

2.  FHI-aims writes `KS_hamiltonian_matrix.band_<i>.kpt_1.out` and `KS_overlap_matrix...` at each point (`output hamiltonian_matrix`, `output overlap_matrix`);

3.  `--wtb` with the same `--nk` and `--shift` Fourier transforms them and writes `fhi_tb.ham` and `basis_set-NP/SP`.

The range of $H(\mathbf{R})$ is the supercell of that mesh (Sec. [Phase convention and the Fourier transform](../conventions.md#sec-phase)). FHI-aims does not print the SOC term, so this route is scalar-relativistic.

**With the patch (`--realspace`; NP, SP, SOC).** FHI-aims computes the SOC matrix in real space but never writes it. The patch `patches/fhi-aims` adds the keyword `output realspace_hs_soc`, which writes $H(\mathbf{R})$, $S(\mathbf{R})$ and the three components $\Pi_c(\mathbf{R})$ of the SOC operator for every cell to `realspace-hs-soc.out` (Sec. [FHI-aims: the patch `output realspace_hs_soc` (what it changes and how to apply it)](../soc.md#sec-soc-aims)). No mesh and no transform are needed. The interface completes the other triangle ($H$, $S$ symmetric, $\Pi$ antisymmetric), applies the wrapping of the atoms into $(-\frac12,\frac12]$ and the Condon–Shortley signs, and writes `aims-SOC.dat` (or `aims-NP/SP.dat` with `--no-soc`). The energy zero is the midgap (or Fermi level) of a k mesh filled with the electrons of `aims.out`.

**Basis file.** Built from `control.in` (radial functions of each species: `valence`, `ionic`, `hydro`, `confined`, `sto`, `gaussian`; `for_aux` and `ion_occ` do not count) and `geometry.in`, in the order of FHI-aims: atom by atom; $l=0,1,2,\dots$; the radial functions of that $l$; $m=-l..l$. FHI-aims sorts the radial functions of one $l$ by their cutoff radius, so the file gives the right $l$ and $m$ but not which radial function each one is. If FHI-aims removed nearly dependent functions and the count does not match, the basis file is skipped with a warning.

**Peculiarities.** FHI-aims applies SOC in second variation on the computed states: to compare with its own SOC bands use `calculate_all_eigenstates`. The bands FHI-aims prints for periodic systems are shifted by a constant (its potential reference): align them at one k point.

**Position matrix and form factors (`--realspace` only).** With `--rmatrix` and `--formfactor --mesh …` the interface rebuilds the orbitals $u(r)/r\,Y_{lm}$ of the run. Two more keywords in `control.in` are needed: `output basis` (FHI-aims writes every radial function $u(r)$ on its logarithmic grid, `<type>_<species>_<fn>_<n>_<l>.dat`, and its kinetic term, `kin_<…>.dat`) and `output h_s_matrices` (`basis-indices.out`: type, atom, $n$, $l$, $m$ of every column). The radial functions are interpolated exactly as FHI-aims does (`shrink_fixed_basis.f90`): a natural cubic spline in the grid index $t=1+\ln(r/r_{\min})/\ln s$, the last segment before the first zero bent into a parabola, and zero beyond the outer radius (the last grid point where $|u|$ or $|T u|$ exceeds `wave_threshold`, $10^{-6}$). Each column is matched to its radial function by (species, type, $n$, $l$); two radial functions with the same key are told apart by the on-site overlap of the run. This identification is internal: the basis file still gives only the type of the orbital. The integrals use the bipolar quadrature (Sec. [The position matrix](../rmatrix.md#sec-rmatrix)), because the all-electron core functions are too compact for a grid. The script prints the overlap of the rebuilt orbitals against the $S$ of FHI-aims. FHI-aims integrates $S$ on its own grid, so their difference is FHI-aims’ grid error, which the script prints too (its $\max|S_{ii}-1|$: $\sim10^{-4}$ with `light` grids, $\sim10^{-6}$ with dense ones).

**Validation.** MoS$_2$: SOC and scalar bands of the real-space model equal to FHI-aims’ within $1.3\times10^{-6}$ eV; spin splitting at K 0.1460 eV (FHI-aims 0.1459 eV). Rebuilt orbitals: graphene with a dense grid (`radial_multiplier 4`, 974 angular points), overlap and $F(\mathbf{R};0)$ equal to FHI-aims’ $S$ within $2.6\times10^{-6}$ (its own $\max|S_{ii}-1|$); MoS$_2$ `light`, $\langle i|\mathbf{r}|i\rangle=\boldsymbol\tau_i$ within $2\times10^{-7}$ Å and the translation relation of $\mathbf X$ within $2\times10^{-7}$ Å.

## Options of `aims2wtb.py`

--8<-- "aims2wtb.md"
