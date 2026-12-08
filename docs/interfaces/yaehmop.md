# YAeHMOP — `yaehmop2wtb.py`

**YAeHMOP version.** The interface uses the fork [`github.com/ac-dias/yaehmop`](https://github.com/ac-dias/yaehmop) (branch `master`, executable `yaehmop`), which adds to YAeHMOP the spin–orbit coupling (`--soc` with a file of constants $\lambda$ per shell), spin-polarized runs with two parameter tables (`--parm-up`, `--parm-down`) and the dumps of $H(\mathbf{k})$ and $S(\mathbf{k})$ on a list of k points used here.

YAeHMOP (extended Hückel, Slater orbitals) writes $H(\mathbf{k})$ and $S(\mathbf{k})$ (`Dump Hamil`, `Dump Overlap`: binary `RUN.bind.HAM` and `RUN.bind.OV`) on the points of its `K points` block. The interface is given the `.bind` input and finds the outputs next to it.

**Rules for the `K points` block.**

1.  A full $\Gamma$-centred mesh $k=(i/N_1,j/N_2,l/N_3)$, not reduced by symmetry, all weights 1.

2.  $N_i\ge 2r_i+1$, $r_i$ the overlap radius of the `Lattice` block (YAeHMOP stops its lattice sums there, so the transform is exact); with fewer points the script stops.

3.  12 or more decimals (YAeHMOP uses the numbers as written); with 6–8 decimals the result is good only to $\sim10^{-5}$ eV and a warning is printed.

**Peculiarities.**

-   NP, SP (`--parm-up`/`--parm-down` runs: `RUN_up.bind.*`, `RUN_down.bind.*`) and SOC (`yaehmop --soc`).

-   Energy zero: midgap of the mesh (YAeHMOP puts $E_F$ at the valence-band top); `Average Properties` and the electron count must be in the input.

-   Self-check: $H(\mathbf{k})$, $S(\mathbf{k})$ rebuilt on the mesh from $H(\mathbf{R})$, $S(\mathbf{R})$ (error $\sim10^{-13}$).

-   `--rmatrix` and `--formfactor` integrate the Slater orbitals; `--params` gives the exponents in full precision (the `.out` prints 4 decimals).

**Validation.** MoS$_2$ with SOC (recipe): gap 2.268106 eV (YAeHMOP 2.268108), splitting at K 165.0 meV. Same run with `--rmatrix --formfactor`: bands of the file equal to YAeHMOP's within the 6 decimals of the $k$ points of the `.band` file ($10^{-6}$ eV in the valence, $4\times10^{-4}$ eV in the steep bands above 100 eV); overlap of the quadrature against YAeHMOP's $S$ $3\times10^{-7}$; $F(\mathbf{R};0)$ against $S$ $10^{-5}$ (grid 0.1 Å).

## Options of `yaehmop2wtb.py`

--8<-- "yaehmop2wtb.md"
