# Conventions common to all interfaces { #sec-conventions }

## Units, energy zero and calculation types

All energies are written in eV and all lengths in Å. Unless an option says otherwise, the energy zero is the Fermi level of the run, or the middle of the gap for insulators: WanTiBEXOS counts the occupied bands from the Fermi level, so a zero placed at the valence-band maximum would make it see a metal. For a non-orthogonal basis the shift is applied as $H(\mathbf{R})-E_0\,S(\mathbf{R})$ (not $H-E_0$), and the Fermi level written in the header is then 0. Most interfaces accept `--efermi` to choose $E_0$.

The calculation `TYPE` (first line of the model file and suffix of the file names) is

NP

: spin unpolarized: $n\times n$ matrices;

SP

: spin polarized (collinear): $2n\times 2n$, spin-up block and spin-down block on the diagonal, zero off-diagonal blocks;

SOC

: spinors: $2n\times 2n$, all spin-up functions, then all spin-down functions, with the spin-flip blocks filled. Exception: Wannier90 models keep Wannier90’s order (the two spin components of each projection alternate).

## Phase convention and the Fourier transform { #sec-phase }

The Bloch sums are taken over lattice vectors only (the “tight-binding convention II”, no orbital positions in the phase):

$$
  H_{ij}(\mathbf{k})=\sum_{\mathbf{R}} e^{i\mathbf{k}\cdot\mathbf{R}}\,H_{ij}(\mathbf{R}),\qquad
  S_{ij}(\mathbf{k})=\sum_{\mathbf{R}} e^{i\mathbf{k}\cdot\mathbf{R}}\,S_{ij}(\mathbf{R}),\qquad
  H_{ij}(\mathbf{R})=\langle i,\mathbf 0|\hat H|j,\mathbf{R}\rangle,
$$

and the bands are the eigenvalues of the generalized problem $H(\mathbf{k})\,c=E\,S(\mathbf{k})\,c$. Hermiticity implies $H_{ji}(-\mathbf{R})=H_{ij}(\mathbf{R})^*$.

Two families of interfaces exist:

-   **Real-space readers** (CRYSTAL, DFTB+, SIESTA, OpenMX, ABACUS, CP2K, Gaussian, FHI-aims with the patch, Wannier90, phonopy): the code writes $H(\mathbf{R})$, $S(\mathbf{R})$ cell by cell, and the interface only reorders, completes and converts them. No approximation is introduced.

-   **Fourier-transform interfaces** (FHI-aims without the patch, PySCF, GPAW, Turbomole, YAeHMOP, PAOFLOW; Turbomole’s mesh is Monkhorst–Pack, shifted for even $N$, and its $H(\mathbf k)$ is rebuilt from the orbitals): the code gives $H(\mathbf{k})$, $S(\mathbf{k})$ on a full, $\Gamma$-centred mesh of $N=N_1N_2N_3$ points, and the interface computes

    $$
      H_{ij}(\mathbf{R})=\frac1N\sum_{\mathbf{k}} e^{-i\mathbf{k}\cdot\mathbf{R}}\,H_{ij}(\mathbf{k}).
    $$

    The result is exact only if the mesh resolves the range of the matrices: a mesh of $N_i$ points along $\mathbf b_i$ distinguishes $N_i$ cells along $\mathbf a_i$, so the mesh must cover all cells where $H$ and $S$ are non-zero (YAeHMOP: $N_i\ge 2r_i+1$ for the overlap radius $r_i$). For each pair of atoms the interfaces take $\mathbf{R}$ as the shortest image (Wigner–Seitz) in the supercell of the mesh. Where the exact $S(\mathbf{R})$ can be computed (PySCF, GPAW), the interfaces print the difference between the Fourier transformed and the exact overlap: this *aliasing* measures whether the mesh is dense enough. Time-reversal reduced meshes are completed with $H(-\mathbf{k})=H(\mathbf{k})^*$ (not valid for spinors; see GPAW).

**Code conventions handled by the interfaces.** Several codes refer the cell index of a matrix block to the atoms *wrapped* into a reference cell different from the positions they print (FHI-aims: $(-\frac12,\frac12]$ in fractional coordinates; CP2K: $[-\frac12,\frac12)$; DFTB+: the atoms folded into the cell). With integer shifts $\mathbf n_a$ of atom $a$, the block $(a,b)$ of the cell $\mathbf{R}$ is moved to $\mathbf{R}+\mathbf n_a-\mathbf n_b$. These shifts are gauge transformations: the bands do not see them, but the orbital positions, the position matrix and the form factors do. Each interface checks the result on the overlap (Sec. [Real spherical harmonics and orbital names](conventions.md#sec-lm)).

## Real spherical harmonics and orbital names { #sec-lm }

Every `basis_set-*` file uses the $(l,m)$ order of sisl/SIESTA, $m=-l,\dots,l$, and the orbitals of every file have the sign of their name (px $\propto+x$, dxz $\propto+xz$):


|  $l$  |   $m=-3$   | $m=-2$ | $m=-1$ | $m=0$ | $m=1$ |   $m=2$   |   $m=3$    |
|:-----:|:----------:|:------:|:------:|:-----:|:-----:|:---------:|:----------:|
| 0 (s) |            |        |        |   s   |       |           |            |
| 1 (p) |            |        |   py   |  pz   |  px   |           |            |
| 2 (d) |            |  dxy   |  dyz   |  dz2  |  dxz  |  dx2-y2   |            |
| 3 (f) | fy(3x2-y2) |  fxyz  |  fyz2  |  fz3  | fxz2  | fz(x2-y2) | fx(x2-3y2) |


The last column of `basis_set-*` is the name of the table (`l<l>m<m>` outside it). Codes with other orders or signs are converted:

-   **FHI-aims**: same order; the real harmonics carry the Condon–Shortley phase $(-1)^m$ for $m>0$ (px, dxz, fxz2, fx(x2-3y2) with the opposite sign). The interface flips the sign of those orbitals in $H$, $S$ and the SOC matrices.

-   **ABACUS**: order $m=0,1,-1,2,-2,\dots$ and harmonics $(-1)^m$ times the usual ones: the sign of the odd-$m$ orbitals is flipped (in $H$, $S$, $\mathbf{r}$ and the form factors); the order of ABACUS is kept and named.

-   **OpenMX**: its own order (p: px py pz; d: dz2 dx2-y2 dxy dxz dyz; f: fz3 fxz2 fyz2 fz(x2-y2) fxyz fx(x2-3y2) fy(3x2-y2)), all with positive Cartesian sign: kept and named.

-   **CRYSTAL**: S: s; SP: s px py pz; P: px py pz; D: dz2 dxz dyz dx2-y2 dxy; F: fz3 fxz2 fyz2 fz(x2-y2) fxyz fx(x2-3y2) fy(3x2-y2): kept and named.

-   **Quantum ESPRESSO/PAOFLOW**: $m=1..2l+1$ of QE (p: pz, $-$px, $-$py; d: dz2, $-$dxz, $-$dyz, dx2-y2, dxy): the interface takes the signs out of $H$, $S$ and the form factors.

-   **Wannier90**: $mr=1..2l+1$ (p: pz px py; d: dz2 dxz dyz dx2-y2 dxy), positive signs. The names are those of the projections and hold for `num_iter = 0`: the localization can mix the orbitals of a shell (MoS$_2$ with SOC: dz2, dx2-y2 and dxy of Mo after 300 iterations); the bands stay right, but orbital characters and $\langle\mathbf{L}\rangle$ lose their meaning.

-   **SIESTA, HONPAS**: same order; the real harmonics are $(-1)^m$ times those of the table ($-$px, $-$py, $-$dxz, $-$dyz, …): the interfaces take the sign out of $H$, $S$, $\mathbf{r}$ and the form factors.

-   **DFTB+, CP2K, GPAW, PySCF**: already the convention of the table (PySCF: p in the order x y z).

-   **Turbomole**: p: x y z; d: dz2 dxz dyz dxy dx2-y2; f: fz3 fxz2 fyz2 fxyz fz(x2-y2) fx(x2-3y2) and $-$fy(3x2-y2) (found by $C^\dagger SC=1$): the interface changes the sign of the last one, so the names are exact.

Where possible the names were verified on the overlap: for an s orbital on atom A and the functions of a shell on atom B, $\langle s_A|\phi^{B}_{lm}\rangle$ is proportional to the real harmonic $Y_{lm}$ evaluated along the bond direction, and the correlation over all pairs is 1.000000 in the tests.

## Order of the elements in the text files

In the text model files of `DFT= S` the row index $i$ runs fastest (for each $\mathbf{R}$: for $j$: for $i$), the order in which WanTiBEXOS reads them (it skips the $i$, $j$ columns). In the opposite order WanTiBEXOS would receive $H(\mathbf{R})^T$, harmless for real $H$ but equivalent to $H(\mathbf{k})^*$ with SOC.
