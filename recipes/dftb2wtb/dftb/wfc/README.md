# Funções de onda da base (wfc) do MoS2

Estas são as funções de onda radiais confinadas usadas pelo `sktwocnt` para gerar os `.skf` desta pasta
(ajuste `SdM_full`, grade fina final). Foram copiadas de
`examples/MoS2/work_fit_nelder-mead_full_fit_SdM_full/fit/final/_build/mo-s/twocnt.p1vwaxfd/`.
São os mesmos arquivos usados nos pares Mo-Mo e S-S (conferido com `cmp`).

| Arquivo | Conteúdo |
|---|---|
| `Mo/Mo_5s.dat`, `Mo_5p.dat`, `Mo_4d.dat` | orbitais do Mo comprimidos (raios s 4,237, p 7,450, d 4,360 bohr; potência 7) |
| `S/S_3s.dat`, `S_3p.dat`, `S_3d.dat` | orbitais do S comprimidos (raios s 8,971, p 5,341, d 10,351 bohr; potência 5) |
| `*/density.dat` | densidade do átomo comprimido (Mo 31,587 bohr; S 5,552 bohr) |
| `*/potential.dat` | potenciais do mesmo átomo comprimido (núcleo, Hartree, XC) |
| `*/slateratom_wave.in`, `slateratom_density.in` | entradas do slateratom que geraram as funções de onda e a densidade |
| `sktwocnt_Mo-S.in` | entrada do sktwocnt (grade, quais arquivos usa e o l de cada um) |

## Formato

Formato do skprogs (`GridData`). A 1ª linha é o número de pontos da grade radial (1250). Cada linha seguinte tem
5 colunas: `r` (bohr), peso de integração da grade, `R(r)`, `dR/dr` e `d²R/dr²`. As unidades são atômicas.
Para orbitais confinados o slateratom grava só o canal sem spin; o arquivo é o `wave_XXl_up.dat` do átomo comprimido.

Leitura em Python:

```python
import numpy as np
d = np.loadtxt("Mo/Mo_4d.dat", skiprows=1)
r, w, R, dR, d2R = d.T
print((w * (r * R) ** 2).sum())   # norma, deve dar ~1
```
