Fully relativistic pslibrary 1.0.0 pseudopotentials (PBE, ultrasoft), downloaded from the UPF collection
of Quantum ESPRESSO (https://pseudopotentials.quantum-espresso.org/upf_files/):

| file | valence | note |
|------|---------|------|
| `Mo.rel-pbe-spn-rrkjus_psl.1.0.0.UPF` | 14 (4s 4p 4d 5s) | `relativistic="full"`, `has_so="true"` |
| `S.rel-pbe-n-rrkjus_psl.1.0.0.UPF` | 6 (3s 3p) | `relativistic="full"`, `has_so="true"` |

They are needed for `lspinorb = .true.` and carry the pseudo-atomic wavefunctions (`PP_PSWFC`), which PAOFLOW
(minimal basis) and the initial projections of Wannier90 use. MoS₂ has 26 valence electrons with them.
