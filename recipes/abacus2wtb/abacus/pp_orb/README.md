Pseudopotentials and numerical orbitals of the recipe (from the ABACUS orbital library,
https://github.com/abacusmodeling/ABACUS-orbitals, family `Dojo-NC-FR`):

| file | what it is | source path in the library |
|------|------------|----------------------------|
| `Mo.dojo-nc-fr.upf` | PseudoDojo norm-conserving, fully relativistic (needed for `lspinorb 1`), PBE, 14 valence electrons | `Dojo-NC-FR/Pseudopotential/Mo.upf` |
| `S.dojo-nc-fr.upf` | the same for S, 6 valence electrons | `Dojo-NC-FR/Pseudopotential/S.upf` |
| `Mo_gga_9au_100Ry_4s2p2d1f.orb` | DZP orbitals of Mo for these pseudopotentials (9 bohr, 100 Ry) | `Dojo-NC-FR/Orbitals_v2.0/Mo_DZP/` |
| `S_gga_8au_100Ry_2s2p1d.orb` | DZP orbitals of S (8 bohr, 100 Ry) | `Dojo-NC-FR/Orbitals_v2.0/S_DZP/` |

The orbitals were generated for these pseudopotentials (use pseudopotentials and orbitals of the same family).
`ecutwfc 100` in `../INPUT` matches the cutoff of the orbitals.
