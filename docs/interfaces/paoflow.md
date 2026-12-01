# Quantum ESPRESSO + PAOFLOW — `paoflow2wtb.py`

PAOFLOW projects the Kohn–Sham states of a pw.x run onto pseudo-atomic orbitals (PAO), keeps the well projected states (projectability $\ge$ `--pthr`), builds $H(\mathbf{k})$ on the full grid of the nscf run and Fourier transforms it. `paoflow2wtb.py` runs PAOFLOW on the save directory and writes the model in both forms WanTiBEXOS reads:

-   `<seed>-NP.dat`: orthogonal (Löwdin) basis, `DFT= W`;

-   `tb-NP.dat` with `basis_set-NP`: `DFT= S` with $S(\mathbf{R})=\delta_{\mathbf{R}0}\,\mathbb 1$;

plus `<seed>_r.dat` (the orbital centres on the diagonal of $\mathbf{R}=0$) and `<seed>-info.txt` (projectability and checks).

**Peculiarities.**

-   Run the nscf on the full grid (`nosym`, `noinv`) with enough empty bands for the projectability filter.

-   `--configuration`: `minimal` (the pseudo-wavefunctions of the UPF files), `standard` or `extended` (PAOFLOW’s BASIS library).

-   Runs in PAOFLOW’s environment (own MPI); `--npool` parallelizes over k.

-   Orbitals in QE’s numbering, named as in Sec. [Real spherical harmonics and orbital names](../conventions.md#sec-lm).

-   SOC: in progress (fully relativistic pw.x run, PAOFLOW’s `j_to_lm_hamiltonian`, spin blocks).

**Validation.** Si: $H(\mathbf{k})$ equal to PAOFLOW’s and bands equal to pw.x’s.

## Options of `paoflow2wtb.py`

--8<-- "paoflow2wtb.md"
