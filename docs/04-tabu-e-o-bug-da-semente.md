# 04 — Tabu search, e o bug que eu mesmo introduzi

**Data:** 2026-12-14 · Medido neste host.

---

## O que mudou em relação ao `docs/03`

Duas coisas, e a segunda é mais importante que a primeira.

**1. Performance.** O `greedy_add` antigo era O(N·|solução|) em Python escalar
— 18 milhões de operações para n=17. Reescrevi com máscara `free` e borboleta
de bits (`bit_count(words ^ v)`), O(N) vetorizado por palavra adicionada.
`A2(17,6)` do zero subiu de **139 → 155**.

**2. Bug meu na semente.** Achei que o QR de comprimento 17 tinha dimensão 8.
Tem **9**. O idempotente `e_Q` tem |Q|=8 (par), logo `e_Q(1)=0` em GF(2), e
`(x-1)` aparece no mdc — meu código pegou um **subcódigo** de 256 palavras
onde o QR verdadeiro tem 512.

Corrigi sem fatorar polinômios: varri os 131 072 vetores procurando `w` tal
que `span(C,w)` preserve dmin. Resultado, verificado por pares independentes:

```
subcodigo obtido    : 256 palavras, dmin=6   (dimensao 8, ERRADO)
QR correto [17,9,5] : 512 palavras, dmin=5
estendido [18,9,6]  : 512 palavras, dmin=6   -> bate com A2(18,6) >= 512
```

## O experimento com a semente correta

```
semente [18,9,6]: 512 palavras, dmin=6
publicado A2(18,6) >= 512

  semente=1: VALID 512  dmin=6
  semente=2: VALID 512  dmin=6
  semente=3: VALID 512  dmin=6

MELHOR: 512 -> empata 512 (nenhuma folga acima da estrutura QR)
```

O tabu parte da solução de 512, destrói 8%, repara 45 s × 3 sementes, e
**nenhuma vez** acha 513. Não é falta de tempo: no exp04, partindo de 256, ele
subiu para 512 — ele sabe crescer. Aqui ele não cresce porque **não há para
onde crescer** nessa semente.

## O que isso estabelece, e o que não estabelece

**Estabelece:** o tabu search é competente o suficiente para reconstruir
estrutura (256 → 512 em 40 s no exp04). Quando não melhora, é porque o ótimo
local está na estrutura algébrica, não porque o buscador seja cego.

**Não estabelece:** que A2(18,6) = 512. O publicado é `≥ 512, ≤ 673`. Existe
folga de 161 entre o que se sabe construir e o que se sabe ser possível. Meu
tabu não achou nada nessa folga — mas 45 s × 3 sementes partindo de uma
vizinhança não é evidência de que a folga seja vazia. É evidência de que
*esta* busca, *deste* ponto de partida, não a encontra.

## A lição que se repetiu pela quarta vez

| # | Experimento | Onde eu achei o gargalo | Onde estava |
|---|---|---|---|
| 1 | H34 (XY/BKT) | ajuste do expoente | amostragem bimodal |
| 2 | exp01 (grafos) | qualidade da evolução | teto do certificado (LP) |
| 3 | códigos lineares | dureza da busca | região da tabela (0 buracos) |
| 4 | semente QR | potência do tabu | **a semente estava truncada** |

Quatro vezes. E nas quatro, o remédio foi o mesmo: **medir o componente que
eu tinha tomado como dado**. No caso 4, eu tratei "o código QR" como uma
coisa só, quando ele é dois: o subcódigo que meu idempotente produz e o
código que a teoria diz. A diferença era 256 vs 512 palavras e eu quase
concluí "o tabu empata com o publicado" quando o tabu estava reconstruindo o
que minha semente deveria ter trazido.

**Regra derivada (R18): antes de concluir que um buscador não melhora, verificar
que o ponto de partida é o que você pensa que é.** Um controle com dimensão
errada produz uma conclusão falsa com aparência de neutralidade — "empatou" é
o veredito mais fácil de aceitar e o mais fácil de estar errado.

## Estado do projeto

| Componente | Estado |
|---|---|
| Verificador de α (grafo) | validado (120 grafos vs força bruta) |
| Verificador θ (racional) | validado (fecha C4, rejeita 5 mentiras) |
| Certificado dual de cliques | teto medido: gap estrutural |
| Verificador de códigos | validado (Hamming [7,4,3] = 16 exato) |
| Busca não-linear | 155 vs 260 publicado — longe |
| Tabu com semente certa | 512 = limite da estrutura QR, sem folga |
| QR [17,9,5] / [18,9,6] | construído e verificado |

## Próximo passo com chance real

A folga `A2(18,6) ∈ [512, 673]` é o único buraco pequeno e verificável que
sobrou. Atacá-lo exige: (a) partida de múltiplas construções distintas, não
só QR (BCH, lexicódigos, produto); (b) busca em *lexicographic order*
(Östergård), que enumera vizinhanças de forma canônica e não repete; (c) SAT
para provar inexistência em n menor, onde CaDiCaL é viável.

Nenhuma dessas três é difícil. Todas exigem mais do que 45 segundos de busca
local a partir de um único ponto.

---

Código: `evolve_lab/tabu.py`, `qr_fix.py`, `exp04.py`, `/tmp/exp05.py`.
Resultados: `results/exp04_tabu.json`, `exp05.json`, `qr17_fixed.json`.
