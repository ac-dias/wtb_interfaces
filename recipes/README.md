# WanTiBEXOS interfaces: recipes

One recipe per interface, all on the same system: the MoS₂ monolayer (a = 3.16 Å, S at ±1.586 Å, 20 Å of
vacuum where the code needs it), with PBE + spin-orbit coupling wherever the code and the interface allow it,
and PBE without SOC (NP) otherwise. Each recipe has the inputs of the code, an example PBS job script,
`out-interface/` for the converted files, `wtb/` with the WanTiBEXOS input (bands along Γ–M–K–Γ) and a
README with the steps. Each recipe carries a copy of its converter (`<interface>.py`, the same as in `../source/`).

| recipe | code | calculation | how the model is obtained |
|--------|------|-------------|---------------------------|
| [`aims2wtb`](aims2wtb/) | FHI-aims (as distributed) | PBE (NP) | H(k), S(k) on the k points of `--kpoints`, inverse Fourier transform `--wtb` |
| [`aims2wtb-patch`](aims2wtb-patch/) | FHI-aims (patched fork) | PBE + SOC | H(R), S(R) and SOC in real space (`output realspace_hs_soc`), `--realspace` |
| [`crystal2wtb`](crystal2wtb/) | CRYSTAL23 | PBE + SOC | SOC of the ECPs added post-SCF by `crystal2wtb-soc.py` (PySCF) |
| [`dftb2wtb`](dftb2wtb/) | DFTB+ | SCC + SOC | on-site SOC from the `SpinOrbit` block (`--soc`) |
| [`openmx2wtb`](openmx2wtb/) | OpenMX | PBE + SOC | `HS.fileout on` |
| [`abacus2wtb`](abacus2wtb/) | ABACUS (LCAO) | PBE + SOC | `out_mat_hs2`, `out_mat_r` |
| [`pyscf2wtb`](pyscf2wtb/) | PySCF (pbc) | PBE + SOC | GTH SOC pseudopotentials, `KGKS` with `with_soc` |
| [`paoflow2wtb`](paoflow2wtb/) | Quantum ESPRESSO + PAOFLOW | PBE + SOC | fully relativistic pw.x, `j_to_lm_hamiltonian` |
| [`wannier2wtb`](wannier2wtb/) | Quantum ESPRESSO + Wannier90 | PBE + SOC | spinor Wannier functions |
| [`siesta2wtb`](siesta2wtb/) | SIESTA (sisl) | PBE + SOC | `SaveHS`: H(R), S(R) of the `.HSX` read with sisl |
| [`honpas2wtb`](honpas2wtb/) | HONPAS | HSE06 + SOC | H(R), S(R) of the `.HSX` (`SaveHS`), Gaussian-fitted basis; inputs only, not run yet |
| [`yaehmop2wtb`](yaehmop2wtb/) | YAeHMOP | extended Hückel + SOC | H(k), S(k) on a full mesh (`Dump Hamil/Overlap`), Fourier transform; validated |
| [`cp2k2wtb`](cp2k2wtb/) | CP2K | PBE (NP) | CP2K does not export the Hamiltonian with SOC |
| [`gaussian2wtb`](gaussian2wtb/) | Gaussian 16 (PBC) | PBE (NP) | no SOC in periodic DFT |
| [`gpaw2wtb`](gpaw2wtb/) | GPAW (LCAO) | PBE (NP) | H(k), S(k) of the LCAO run, Fourier transform |
| [`gpaw2wtb-soc`](gpaw2wtb-soc/) | GPAW (LCAO) | PBE + SOC | `--soc`: spin-orbit of the PAW spheres on the LCAO basis (projections), Fourier transform |
| [`turbomole2wtb`](turbomole2wtb/) | Turbomole (riper) | PBE + SOC | two-component riper run; H(k) = S C ε C⁺ S from the orbitals of all bands, Fourier transform; validated |
| [`phonopy2wtb`](phonopy2wtb/) | phonopy | phonons (ω²) | dynamical matrix D(R) from `phonopy_disp.yaml` + `FORCE_CONSTANTS`; validated (1e-4 THz²) |

The recipes added on 2026-11-28 contain the inputs only: they will be run and validated (expected outputs,
comparison with the bands of each code) later. `dftb2wtb` and `phonopy2wtb` are validated; the inputs of `dftb2wtb` are in
`dftb2wtb/dftb/`.
