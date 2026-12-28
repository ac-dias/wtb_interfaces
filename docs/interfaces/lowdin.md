# Löwdin orthogonalization — `lowdin2wtb.py` { #sec-lowdin }

`lowdin2wtb.py` is not tied to an electronic-structure code. It reads the non-orthogonal model (`DFT= S`) written by any of the interfaces and writes the equivalent model in the symmetrically orthogonalized basis (`DFT= W`), so that WanTiBEXOS has no $S(\mathbf k)$ in the eigenproblem. It needs only numpy. In the menu it is entry 17.

## Usage

```bash
# with the position matrix and the form factors of the original basis (mesh: that of the _ff.bin)
python3 lowdin2wtb.py tb-NP.dat --rmatrix tb-NP_r.dat --formfactor tb-NP_ff.bin
# Hamiltonian only
python3 lowdin2wtb.py tb-NP.dat --mesh 12 12 1
```

Input: the tight-binding file (text or binary; NP, SP or SOC) and its `basis_set-<TYPE>` (searched next to it, or `--basis`). Output, in `--outdir` (default `lowdin/`):

| file | content |
|---|---|
| `lowdin-<TYPE>.dat` | $H^\perp(\mathbf R)$, `DFT= W` |
| `basis_set-<TYPE>` | the same orbitals and labels; in SOC the spin alternates (up, down of each orbital); SP is the two channels one after the other |
| `lowdin-<TYPE>_r.dat` | position matrix in the new basis; without `--rmatrix`, only the orbital centres (approximation) |
| `lowdin-<TYPE>_ff.bin` | form factors in the new basis, same $\mathbf q$ vectors (with `--formfactor`) |

## What it computes

$$
T(\mathbf k)=S(\mathbf k)^{-1/2},\qquad H^\perp(\mathbf k)=T(\mathbf k)\,H(\mathbf k)\,T(\mathbf k),
$$

$$
X^\perp(\mathbf k)=T X T-Y^\dagger S\,T,\qquad Y(\mathbf k)=\sum_{\mathbf R}\mathbf R\,T(\mathbf R)\,e^{i\mathbf k\cdot\mathbf R},
$$

$$
F^\perp(\mathbf k;\mathbf Q)=T(\mathbf k+\mathbf Q)^\dagger F(\mathbf k;\mathbf Q)\,T(\mathbf k),
$$

with $X_{ij}(\mathbf R)=\langle i,\mathbf 0|\mathbf r|j,\mathbf R\rangle$ and $F_{ij}(\mathbf R;\mathbf Q)=\langle i,\mathbf 0|e^{i\mathbf Q\cdot\mathbf r}|j,\mathbf R\rangle$. Each Löwdin orbital is the orthonormal function closest to the original one and transforms like it, so the basis keeps its size, order and labels. Each element goes to the minimal images in the supercell of the mesh, split equally among images of equal length.

## The k mesh

The results are exact at the k points of `--mesh`, and the mesh has to cover the reach of the Löwdin orbitals, which decay more slowly the closer $S(\mathbf k)$ is to singular. The script prints the smallest eigenvalue of $S(\mathbf k)$, the size of $T(\mathbf R)$ and $H^\perp(\mathbf R)$ at the edge of the supercell, and compares the bands off the mesh with $Hc=ESc$: raise the mesh when these are not small. With form factors, the mesh must be a multiple of the mesh of the `*_ff.bin`.

## Validation

- 1D model with the Löwdin orbitals built explicitly on a real-space grid, mesh 32: position matrix within $10^{-9}$ Å, form factors within $8\times10^{-8}$.
- MoS₂ monolayer, SIESTA DZP, mesh 12×12, NP and SOC: WanTiBEXOS bands of the `DFT= W` and `DFT= S` models agree within $1.7\times10^{-4}$ eV within ±5 eV of the valence band maximum ($3.8\times10^{-3}$ eV over all bands).
- BSE of the same system with SOC (44×44, 2 valence and 2 conduction bands, without form factors or position matrix): the BSE part ran 4.5 times faster, the exciton energies agree within 0.5 meV and the absorption amplitude differs by up to 9 % (the dipole from $\nabla_{\mathbf k}H$ alone depends on the basis).

## Fortran version

WanTiBEXOS distributes a Fortran version with the same options and files, `utils/lowdin2wtb.F90` (branch `dev`); the build commands are in its header.

## Options

--8<-- "lowdin2wtb.md"
