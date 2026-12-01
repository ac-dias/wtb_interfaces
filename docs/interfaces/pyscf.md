# PySCF — `pyscf2wtb.py`

PySCF’s periodic code (`pyscf.pbc`, Gaussian basis) gives the Kohn–Sham matrix of each k point through its Python API. The interface works in two ways:

```bash
# in the user's script, right after the SCF
import pyscf2wtb
pyscf2wtb.export(mf, outdir=".", name="pyscf", rmatrix=True, formfactor=(6, 6, 1))
```

or from the chkfile of a converged run (the Fock matrix is rebuilt once from the saved density, so the functional must be given):

```bash
pyscf-python pyscf2wtb.py run.chk --xc pbe --rmatrix
```

**Peculiarities.**

-   `KRKS`/`KRHF` $\to$ NP, `KUKS`/`KUHF` $\to$ SP, `KGKS`/`KGHF` $\to$ SOC (two-component: X2C with `.x2c1e()` and an all-electron basis, or the spin–orbit part of the GTH pseudopotentials, `cell.pseudo = "gth-pbe-soc"` and `mf.with_soc = True`).

-   The SCF must use a full $\Gamma$-centred mesh (`cell.make_kpts(mesh)`, no k symmetry); $H(\mathbf{R})$ is its Fourier transform. $S(\mathbf{R})$ is computed exactly, and the aliasing $\max|S_\mathrm{FT}-S|$ is printed (diffuse bases need dense meshes).

-   The chkfile route does not keep `with_soc`: use the script route for the GTH SOC.

-   Position matrix analytic (`int1e_r`); form factors by the analytic Fourier transform of the Gaussian pairs (`pyscf.gto.ft_ao`) or on a grid.

-   Cartesian bases (`cell.cart = True`) are not supported.

**Validation.** Si (NP), an H chain (SP) and an H chain with SOC (X2C).

## Options of `pyscf2wtb.py`

--8<-- "pyscf2wtb.md"
