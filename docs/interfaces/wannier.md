# Wannier90 — `wannier2wtb.py`

Wannier90 writes the Hamiltonian of the Wannier functions, `seedname_hr.dat`, in an orthogonal basis. `wannier2wtb.py` adds the WanTiBEXOS header (`DFT= W`) and writes `basis_set-<TYPE>` from the projections and centres of `seedname.wout`; `seedname_r.dat` (`write_rmn = .true.`) is Wannier90’s own position matrix, used as it is.

**Peculiarities.**

-   Spinor models (`spinors = true`): type `SOC`, read from `spinor_projections` of `seedname.nnkp` or `spinors` of `seedname.win` (`--type` forces it). Wannier90 alternates the spin per projection, and the basis file follows that order.

-   The `mr` of the Wannier90 projections is converted to the $(l,m)$ convention of Sec. [Real spherical harmonics and orbital names](../conventions.md#sec-lm).

-   Spin-polarized models (`--down`): Wannier90 treats the two spin channels in two separate runs (pw2wannier90 with `spin_component = 'up'` and `'down'`), one seedname each. `wannier2wtb.py seed_up --down seed_dn` writes `PREFIX-SP.dat` with the WanTiBEXOS header of type `SP` followed by the `hr.dat` of the up channel and then the one of the down channel, which is the layout `wtb.x` reads for `DFT= W` (each channel with its own `num_wann` and $\mathbf{R}$ vectors, joined in spin blocks); `basis_set-SP` (up functions, then down) and, with both `_r.dat` files, the block-diagonal `PREFIX-SP_r.dat`. `PREFIX` is the common part of the two seednames (`-o` to choose it). The two runs must share the lattice.

-   The `use_ws_distance` corrections are not applied.

-   `--formfactor` integrates the Wannier functions plotted by Wannier90 (`wannier_plot`, `xcrysden`, `wannier_plot_mode = crystal`, a supercell that holds every function); real Wannier functions only.

**Validation.** GaAs (spinless and spinor); SP: synthetic two-run model (different number of functions and $\mathbf{R}$ vectors per channel), bands of `wtb.x` equal to the two channels together.

## Options of `wannier2wtb.py`

--8<-- "wannier2wtb.md"
