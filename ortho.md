# Ortogonalização de Löwdin dos modelos `DFT= S` (proposta)

Proposta de uma ferramenta que lê qualquer modelo tight-binding não ortogonal escrito pelas interfaces
(`DFT= S`: H(R), S(R), `basis_set-*` e, quando existem, a matriz de posição `*_r.dat` e os fatores de forma
`*_ff.bin`) e escreve o modelo equivalente numa base **ortonormal** (`DFT= W`), com **H⊥(R), X⊥(R) e F⊥(R; Q)**
exatos na nova base.

Motivação: no WanTiBEXOS o modelo ortogonal é mais barato para o BSE. Sai o S(k) do problema de autovalores
(H c = E c em vez de H c = E S c) e das transformações dos elementos de matriz.

Resposta curta à pergunta "dá para ter a matriz r e os fatores de forma do novo H?": **sim, de forma exata**.
É preciso ter X(R) e F(R; Q) da base original, o que todas as interfaces com `--rmatrix`/`--formfactor` já
escrevem. Na nova base eles saem de fórmulas fechadas no espaço k (seções 4 e 5), a um custo pequeno: produtos
de matrizes n×n por ponto k e transformadas de Fourier, sem nenhuma nova integral no espaço real.

---

## 1. Convenções (as das interfaces)

- Orbitais da base: φ_{i,R}(r) = φ_i(r − R − τ_i), com i = 1..n (orbital da célula de referência) e R vetor de rede.
- Matrizes em espaço real: H_ij(R) = ⟨φ_{i,0}|Ĥ|φ_{j,R}⟩ e S_ij(R) = ⟨φ_{i,0}|φ_{j,R}⟩.
- Somas de Bloch **sem** τ na fase, a convenção do WanTiBEXOS:

  |φ_{i,k}⟩ = N^{-1/2} Σ_R e^{ik·R} |φ_{i,R}⟩,  H(k) = Σ_R e^{ik·R} H(R),  S(k) = Σ_R e^{ik·R} S(R).

  Com essa convenção as matrizes são periódicas em k: H(k + G) = H(k) e S(k + G) = S(k).
- Matriz de posição: X_ij(R) = ⟨φ_{i,0}| r |φ_{j,R}⟩, com r absoluto (no referencial do `basis_set`). Fatores
  de forma: F_ij(R; Q) = ⟨φ_{i,0}| e^{iQ·r} |φ_{j,R}⟩. Os dois nos layouts que as interfaces já escrevem.

## 2. A ortogonalização

Para cada k, a ortogonalização simétrica (de Löwdin) define

  T(k) = S(k)^{-1/2},  |w_{i,k}⟩ = Σ_j |φ_{j,k}⟩ T_ji(k).

Como S(k) é hermitiana e positiva definida, T(k) também é hermitiana. Calcula-se pela diagonalização
S(k) = U s U† ⇒ T(k) = U s^{-1/2} U†. Verificação: ⟨w_k|w_k⟩ = T† S T = 1.

O Hamiltoniano na nova base é

  **H⊥(k) = T(k) H(k) T(k)**,  H⊥(R) = (1/N) Σ_k e^{-ik·R} H⊥(k).

Na malha k, H⊥(k) e o problema generalizado têm os mesmos autovalores. Os autovetores se relacionam por
c_w(k) = S(k)^{1/2} c_φ(k).

### Os orbitais em espaço real

Escrevendo T(k) = Σ_R e^{ik·R} T(R), os orbitais ortonormais localizados ("de Wannier" da base de Löwdin) ficam

  |w_{i,0}⟩ = Σ_{R'} Σ_j |φ_{j,R'}⟩ T_ji(−R'),  |w_{i,R}⟩ = Σ_{R'} Σ_j |φ_{j,R'+R}⟩ T_ji(−R').

Cada w_i é uma combinação de todos os φ_j da rede, com pesos T(R) que decaem exponencialmente com |R|. O
decaimento é tanto mais lento quanto mais perto de zero estão os autovalores de S(k).

## 3. Como fica a base

- **Mesmo número de orbitais e mesma ordem.** Entre todas as bases ortonormais, a de Löwdin é a mais próxima da
  original (minimiza Σ_i ‖w_i − φ_i‖²). Cada w_i continua dominado pelo seu φ_i.
- **Mesmos rótulos (átomo, l, m, spin).** T(k) comuta com as operações de simetria do cristal, então w_i se
  transforma como φ_i. Um "pz do S" continua tendo o caráter de pz naquele sítio. O `basis_set-*` é reaproveitado
  como está.
- **Mistura.** w_i deixa de ser um harmônico puro: ganha contribuições de outras funções do mesmo átomo e dos
  vizinhos, com sinais alternados, que o tornam ortogonal a eles. Por simetria, só se misturam funções da mesma
  representação do sítio (no Mo do MoS₂, por exemplo, s com dz², ambas A₁′). O rótulo dominante continua certo.
- **Spin.** S não mistura spin (SP: um S para os dois canais; SOC: S ⊗ 1), então T também não, e os rótulos de
  spin ficam exatos. No SOC aplica-se T ⊗ 1.
- **Centros.** ⟨w_i|r|w_i⟩ = X⊥_ii(0) sai exato da seção 4. Ele fica sobre o átomo quando a simetria do sítio o
  fixa e desloca pouco nos outros casos.
- **Extensão.** w_i é mais estendido e oscilante que φ_i. Quanto mais a base original se sobrepõe (bases grandes,
  funções difusas, semicaroço), mais w_i se afasta de φ_i.

## 4. Matriz de posição na nova base: X⊥

Definição: X⊥_ij(R) = ⟨w_{i,0}| r |w_{j,R}⟩. Substituindo os w e usando a translação da base original,

  ⟨φ_{m,R1}| r |φ_{n,R2}⟩ = X_mn(R2 − R1) + R1 S_mn(R2 − R1)  (r não é invariante por translação),

obtém-se, em espaço real,

  X⊥(R) = Σ_{a,b} T(a)† [ X(R + a − b) − a S(R + a − b) ] T(b).

Aqui a e b percorrem o alcance de T, e o termo −a S vem da translação.

No espaço k a mesma expressão fica fechada. Com X(k) = Σ_R e^{ik·R} X(R) e Y(k) = Σ_a a T(a) e^{ik·a}
(= −i ∇_k T(k)),

  **X⊥(k) = T(k) X(k) T(k) − Y(k)† S(k) T(k)**,  X⊥(R) = (1/N) Σ_k e^{-ik·R} X⊥(k).

O segundo termo é a "conexão" da mudança de base dependente de k, o análogo da conexão de Berry. Sem ele os
centros e os dipolos saem errados. Na prática:

1. calcular T(k) na malha;
2. fazer a FFT inversa para obter T(R) (supercélula da malha);
3. calcular Y(k) pela FFT de R·T(R);
4. montar X⊥(k) e voltar para R.

Não precisa de derivada numérica em k.

Verificações automáticas:
- **hermiticidade de Wannier:** X⊥_ij(R) = X⊥_ji(−R)*, porque S⊥ = δ e o termo R S⊥ some;
- **centros:** X⊥_ii(0) no átomo nos sítios de simetria alta;
- **invariância:** os dipolos entre autoestados, ⟨ψ_n k|r|ψ_m k⟩, calculados nas duas bases, coincidem na malha.

## 5. Fatores de forma na nova base: F⊥

Definição: F⊥_ij(R; Q) = ⟨w_{i,0}| e^{iQ·r} |w_{j,R}⟩. Com a translação ⟨φ_{m,R1}|e^{iQ·r}|φ_{n,R2}⟩ =
e^{iQ·R1} F_mn(R2 − R1; Q),

  F⊥(R; Q) = Σ_{a,b} T(a)† e^{−iQ·a} F(R + a − b; Q) T(b),

e no espaço k, com F(k; Q) = Σ_R e^{ik·R} F(R; Q), a forma fica simples:

  **F⊥(k; Q) = T(k + Q)† F(k; Q) T(k)**,  F⊥(R; Q) = (1/N) Σ_k e^{-ik·R} F⊥(k; Q).

Como T é periódico em k (convenção sem τ), T(k + Q) só depende de Q módulo G:

- **termo de troca** (Q = G): T(k + G) = T(k), logo F⊥(k; G) = T(k) F(k; G) T(k);
- **termo direto** (Q = q − G, q da malha do BSE): T(k + q − G) = T(k + q). Se a malha do BSE estiver contida na
  malha da ortogonalização (por exemplo, a mesma malha), k + q cai na malha e o resultado é exato. Senão, T(k + q)
  pode ser interpolado de T(R), aproximado mas com erro controlado pelo decaimento de T.

Coerência entre r e F: a derivada de F⊥ em Q = 0 reproduz i X⊥ (seção 4), o que serve de checagem cruzada.

Verificações automáticas:
- **F⊥(R; 0) = δ_ij δ_{R,0}** (a base é ortonormal);
- **simetria:** F⊥_ij(R; Q) = e^{iQ·R} F⊥_ji(−R; −Q)*, a que o teste `check_ff_symmetry` já usa;
- **invariância:** os elementos de pares ⟨ψ_c k|e^{iQ·r}|ψ_v k'⟩ do BSE, calculados com (φ, F) e com (w, F⊥),
  coincidem na malha. Esta é a checagem definitiva: é exatamente o que o BSE usa.

**Custo:** para cada Q, N_k produtos de matrizes n×n e uma transformada de N_R matrizes. É desprezível perto do
cálculo de F(R; Q) original, que exige integrais em grade ou quadratura.

## 6. Cuidados numéricos

1. **Malha e aliasing.** T(R) tem alcance maior que H(R), e H⊥, X⊥ e F⊥ herdam esse alcance. Se a malha for
   pequena, as caudas dobram na supercélula e o modelo erra fora da malha. Diagnósticos:
   - comparar as bandas de H⊥ em k fora da malha com o problema generalizado original;
   - olhar o tamanho de |T(R)| e |H⊥(R)| na borda da supercélula.

   A ferramenta imprime os dois números e sugere uma malha maior quando necessário.
2. **Supercélula de Wigner–Seitz e degenerescências.** Os vetores R do modelo ortogonal são os da supercélula de
   Wigner–Seitz da malha (como o `hr.dat` do Wannier90, com os pesos `ndegen` nos pontos da borda). É preciso
   conferir como o `wtb.x` usa `ndegen` no `hr.dat` e no `_r.dat` e aplicar o mesmo peso em X⊥ e F⊥. Uma opção
   segura é distribuir o valor entre as imagens degeneradas.
3. **S mal condicionado.** Autovalores pequenos de S(k), típicos de bases difusas como a MOLOPT do CP2K e
   gaussianas com funções difusas, são amplificados por S^{-1/2}: as caudas ficam longas e o modelo, sensível. Não
   dá para descartar funções, porque a dimensão tem de bater com o `basis_set`. A ferramenta imprime min eig S(k)
   e avisa abaixo de um limiar.
4. **Precisão do S de entrada.** Interfaces com S impresso com poucos algarismos (CRYSTAL com 5, o S do log do
   Gaussian com 6) propagam esse erro para T. O efeito é pequeno, mas visível nas bandas altas.
5. **SOC.** O `wtb.x` supõe spin alternado no `DFT= W` (`spin_z_matrix`). Os modelos `DFT= S` estão em blocos
   ↑, ↓, então é preciso reordenar H⊥, X⊥, F⊥ e o `basis_set` (como já fazemos no `paoflow2wtb.py`).
6. **Formato.** O `DFT= W` não tem layout binário no WanTiBEXOS: H⊥ sai em texto (`hr.dat` com cabeçalho). O
   `_r.dat` segue o layout do Wannier90, e o `_ff.bin` o formato `WTBFF001` já usado.

## 7. O que a ferramenta faria (plano)

Script novo em `source/`, por exemplo `lowdin2wtb.py`:

- **Entrada:** `tb-<TYPE>.dat` ou `.bin` (`DFT= S`, NP/SP/SOC; leitura pelo `wtb_tbfile.read_tb`), `basis_set-*`
  e, opcionalmente, `*_r.dat` e `*_ff.bin`. Opções: `--mesh N1 N2 N3` (de preferência múltipla da malha do BSE)
  e as tolerâncias dos avisos.
- **Saída:** `<nome>-<TYPE>.dat` (`DFT= W`), `basis_set-<TYPE>` (mesmos rótulos; no SOC com spin alternado),
  `<nome>-<TYPE>_r.dat` com X⊥ exato (sem `_r.dat` de entrada: só os centros, a aproximação que o
  `paoflow2wtb.py` usa) e `<nome>-<TYPE>_ff.bin` com F⊥ (só se houver `_ff.bin` de entrada).
- **Etapas e validação:**
  1. H⊥ em NP/SP/SOC: bandas fora da malha × problema generalizado, em SIESTA, OpenMX e CP2K (base difusa);
  2. X⊥: hermiticidade de Wannier, centros e dipolos entre autoestados iguais nas duas bases;
  3. F⊥: F⊥(R; 0) = δ, simetria, elementos de pares iguais nas duas bases; teste com o `wtb.x` (BSE do MoS₂ nas
     duas bases, os espectros têm de coincidir).
- **Esforço:** etapa 1 em torno de uma sessão; etapas 2 e 3, mais uma sessão (as fórmulas são fechadas; o
  trabalho está nas convenções do `_r.dat`/`_ff.bin`, nas degenerescências de Wigner–Seitz e na validação).

## 8. Conclusão

A ortogonalização de Löwdin dá um modelo ortogonal com os mesmos rótulos de orbitais, exatamente equivalente ao
original na malha k. A matriz de posição e os fatores de forma do novo H são obtidos **exatamente**, sem novas
integrais, a partir dos da base original:

  X⊥(k) = T X(k) T − Y† S T  e  F⊥(k; Q) = T(k + Q)† F(k; Q) T(k),  com T = S^{-1/2}.

Isso vale para todas as interfaces que já escrevem `_r.dat` e `_ff.bin`. O único parâmetro de controle é a malha
k da ortogonalização. Ela deve cobrir o alcance dos orbitais de Löwdin e, de preferência, conter a malha do BSE.
